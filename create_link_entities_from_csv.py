#!/usr/bin/env python3
"""
create_link_entities_from_csv.py

Reads a CSV with columns including:
- link
- a name column: sample_id or gsm
- a folder column: synid (or a --folder-synid override)

Creates Synapse external-link File entities in parallel and writes a results CSV.
"""

from __future__ import annotations

import argparse
import csv
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from threading import Lock
from typing import Dict, List, Optional, Set, Tuple

import synapseclient
from synapseclient import File

ZERO_WIDTH = "\u200b\u200c\u200d\ufeff"


def clean_cell(x) -> str:
    if x is None:
        return ""
    s = str(x)
    for ch in ZERO_WIDTH:
        s = s.replace(ch, "")
    s = s.replace("\xa0", " ")
    return s.strip()


def read_rows(path: str, folder_synid_override: Optional[str] = None) -> List[dict]:
    rows: List[dict] = []
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise ValueError("CSV appears to have no header row.")
        field_map = {h.strip().lower(): h for h in reader.fieldnames if h}
        name_col = field_map.get("name")
        sample_id_col = field_map.get("sample_id") or field_map.get("gsm")
        link_col = field_map.get("link")
        synid_col = field_map.get("synid")
        if not (name_col or sample_id_col):
            raise ValueError(f"Missing required column 'name' or 'sample_id'. Found headers: {reader.fieldnames}")
        if not link_col:
            raise ValueError(f"Missing required column 'link'. Found headers: {reader.fieldnames}")
        if not folder_synid_override and not synid_col:
            raise ValueError(f"Missing required column 'synid'. Found headers: {reader.fieldnames}")

        _extra_cols = [
            "md5", "file_size", "species", "sex", "run_type", "assay", "platform",
            "read_count", "base_count", "experiment_accession", "ena_sample_accession",
        ]
        for line_no, row in enumerate(reader, start=2):
            # name = SRR-based filename (entity name); sample_id = GSM # (tracking key)
            name = clean_cell(row.get(name_col or "", "")) if name_col else ""
            sample_id = clean_cell(row.get(sample_id_col or "", "")) if sample_id_col else ""
            if not name:
                name = sample_id  # backward compat: no name column
            link = clean_cell(row.get(link_col))
            synid = clean_cell(folder_synid_override or row.get(synid_col or "", ""))
            source_type = clean_cell(row.get(field_map.get("source_type", ""), ""))
            source_value = clean_cell(row.get(field_map.get("source_value", ""), ""))
            run_accession = clean_cell(row.get(field_map.get("run_accession", ""), ""))
            if not any([name, link, synid]):
                continue
            if not name:
                raise ValueError(f"Missing name/sample_id on line {line_no}")
            if not link:
                raise ValueError(f"Missing link on line {line_no} (name={name!r})")
            if not synid:
                raise ValueError(f"Missing synid on line {line_no} (name={name!r})")
            entry: dict = {
                "name": name,
                "sample_id": sample_id or name,
                "link": link,
                "synid": synid,
                "source_type": source_type,
                "source_value": source_value,
                "run_accession": run_accession,
            }
            for col in _extra_cols:
                entry[col] = clean_cell(row.get(field_map.get(col, ""), ""))
            rows.append(entry)
    return rows


def _build_file_annotations(row: dict) -> dict:
    annotations: dict = {
        "fileFormat": "fastq",
        "resourceType": "experimentalData",
        "dataSubtype": "raw",
    }
    for csv_key, synapse_key in (
        ("sample_id", "sample_id"),
        ("md5", "md5"),
        ("file_size", "fileSize"),
        ("species", "species"),
        ("sex", "sex"),
        ("run_type", "runType"),
        ("assay", "assay"),
        ("platform", "platform"),
        ("read_count", "readCount"),
        ("base_count", "baseCount"),
        ("experiment_accession", "experimentAccession"),
        ("ena_sample_accession", "enaSampleAccession"),
    ):
        value = row.get(csv_key, "")
        if value:
            annotations[synapse_key] = value
    return annotations


def list_child_name_to_id(syn: synapseclient.Synapse, parent_id: str) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    for child in syn.getChildren(parent_id):
        nm = child.get("name")
        cid = child.get("id")
        if nm and cid:
            mapping[nm] = cid
    return mapping


def write_results(path: str, rows: List[dict]) -> None:
    fieldnames = [
        "sample_id", "source_type", "source_value", "run_accession", "link",
        "md5", "file_size", "species", "sex", "run_type", "assay", "platform",
        "read_count", "base_count", "experiment_accession", "ena_sample_accession",
        "synid", "created_synid", "status",
    ]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for row in rows:
            w.writerow(row)


def write_ids(path: str, ids: List[str]) -> None:
    with open(path, "w", encoding="utf-8") as f:
        for synid in ids:
            f.write(f"{synid}\n")


def main() -> int:
    ap = argparse.ArgumentParser(description="Create Synapse external-link File entities from a CSV.")
    ap.add_argument("--input", required=True, help="Input CSV path")
    ap.add_argument("--folder-synid", help="Override destination folder for all rows")
    ap.add_argument("--output-csv", default="created_link_entities.csv", help="Results CSV path")
    ap.add_argument("--output-ids", default="created_entity_ids.txt", help="Output text file of created Synapse IDs")
    ap.add_argument("--workers", type=int, default=8, help="Parallel workers for entity creation")
    ap.add_argument("--dry-run", action="store_true", help="Print actions without storing entities")
    ap.add_argument("--skip-existing", action="store_true", help="Skip if an entity with the same name already exists")
    args = ap.parse_args()

    try:
        rows = read_rows(args.input, folder_synid_override=args.folder_synid)
    except Exception as e:
        print(f"Error reading CSV: {e}", file=sys.stderr)
        return 2

    if not rows:
        print("No rows found in input.", file=sys.stderr)
        return 2

    syn = synapseclient.Synapse(skip_checks=True)
    syn.login()

    existing_by_parent: Dict[str, Dict[str, str]] = {}
    existing_lock = Lock()

    def get_existing(parent: str) -> Dict[str, str]:
        with existing_lock:
            if parent not in existing_by_parent:
                existing_by_parent[parent] = list_child_name_to_id(syn, parent)
            return existing_by_parent[parent]

    def create_one(row: dict) -> dict:
        name = row.get("name") or row["sample_id"]
        url = row["link"]
        parent = row["synid"]
        result = dict(row)
        if args.skip_existing:
            existing = get_existing(parent)
            if name in existing:
                result.update({"created_synid": existing[name], "status": "skipped_existing"})
                return result
        if args.dry_run:
            result.update({"created_synid": "", "status": "dry_run"})
            return result
        ent = File(path=url, name=name, parent=parent, synapseStore=False)
        ent.annotations = _build_file_annotations(row)
        stored = syn.store(ent)
        result.update({"created_synid": stored.id, "status": "created"})
        if args.skip_existing:
            with existing_lock:
                existing_by_parent.setdefault(parent, {})[name] = stored.id
        return result

    results: List[dict] = []
    failed = 0
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        fut_map = {ex.submit(create_one, row): row for row in rows}
        for fut in as_completed(fut_map):
            row = fut_map[fut]
            try:
                results.append(fut.result())
            except Exception as e:
                failed += 1
                results.append({
                    **row,
                    "created_synid": "",
                    "status": f"failed: {e}",
                })

    results.sort(key=lambda r: (r["sample_id"], r["link"]))
    write_results(args.output_csv, results)
    created_ids = [r["created_synid"] for r in results if r.get("status") == "created" and r.get("created_synid")]
    write_ids(args.output_ids, created_ids)

    created = sum(1 for r in results if r["status"] == "created")
    skipped = sum(1 for r in results if r["status"] == "skipped_existing")
    dry_run = sum(1 for r in results if r["status"] == "dry_run")
    print(f"Done. Created: {created}, Skipped: {skipped}, Dry-run: {dry_run}, Failed: {failed}, Total: {len(rows)}")
    print(f"Results CSV: {args.output_csv}")
    print(f"Created IDs: {args.output_ids}")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
