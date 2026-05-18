#!/usr/bin/env python3
"""
End-to-end GEO -> Synapse workflow.

Features:
- extract GEO metadata for a study accession
- auto-detect a GSM, run accession, experiment accession, or FASTQ URL column
- build download links from GEO/ENA or pass through direct FASTQ URLs
- create Synapse external-link entities in parallel
- add newly created entities to a Synapse dataset
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import List, Sequence

import pandas as pd
import synapseclient
from synapseclient.models import Dataset, EntityRef

from create_download_links_from_csv import build_rows, read_source_rows
from extract_geo_metadata import extract_geo_metadata
from create_link_entities_from_csv import read_rows as read_link_rows, list_child_name_to_id
from synapseclient import File


def combine_metadata_frames(metadata_frames: Sequence[pd.DataFrame]) -> pd.DataFrame:
    prepared: List[pd.DataFrame] = []
    for idx, frame in enumerate(metadata_frames, start=1):
        df = frame.copy()
        df.insert(0, "geo_part", idx)
        prepared.append(df)
    if not prepared:
        return pd.DataFrame()
    return pd.concat(prepared, ignore_index=True, sort=False)


def write_source_csv(path: Path, rows: Sequence[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["sample_id", "source_type", "source_value"])
        w.writeheader()
        w.writerows(rows)


def write_download_links_csv(path: Path, rows: Sequence[dict], folder_synid: str) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["sample_id", "source_type", "source_value", "run_accession", "link", "synid"])
        w.writeheader()
        for row in rows:
            w.writerow({**row, "synid": folder_synid})


def create_link_entities_parallel(syn: synapseclient.Synapse, download_csv: str, folder_synid: str, workers: int, skip_existing: bool) -> List[dict]:
    from concurrent.futures import ThreadPoolExecutor, as_completed
    from threading import Lock

    rows = read_link_rows(download_csv, folder_synid_override=folder_synid)
    existing_by_parent = {}
    lock = Lock()

    def get_existing(parent: str):
        with lock:
            if parent not in existing_by_parent:
                existing_by_parent[parent] = list_child_name_to_id(syn, parent) if skip_existing else {}
            return existing_by_parent[parent]

    def create_one(row: dict) -> dict:
        result = dict(row)
        name = row["sample_id"]
        link = row["link"]
        parent = row["synid"]
        existing = get_existing(parent)
        if skip_existing and name in existing:
            result.update({"created_synid": existing[name], "status": "skipped_existing"})
            return result
        ent = File(path=link, name=name, parent=parent, synapseStore=False)
        stored = syn.store(ent)
        result.update({"created_synid": stored.id, "status": "created"})
        with lock:
            existing_by_parent.setdefault(parent, {})[name] = stored.id
        return result

    results: List[dict] = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        fut_map = {ex.submit(create_one, row): row for row in rows}
        for fut in as_completed(fut_map):
            row = fut_map[fut]
            try:
                results.append(fut.result())
            except Exception as e:
                results.append({**row, "created_synid": "", "status": f"failed: {e}"})
    results.sort(key=lambda r: (r["sample_id"], r["link"]))
    return results


def write_created_entities_csv(path: Path, rows: Sequence[dict]) -> None:
    fieldnames = ["sample_id", "source_type", "source_value", "run_accession", "link", "synid", "created_synid", "status"]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)


def write_id_list(path: Path, ids: Sequence[str]) -> None:
    with open(path, "w", encoding="utf-8") as f:
        for entity_id in ids:
            f.write(f"{entity_id}\n")


def add_new_entities_to_dataset(syn: synapseclient.Synapse, dataset_synid: str, created_rows: Sequence[dict]) -> List[str]:
    created_ids = []
    seen = set()
    for row in created_rows:
        entity_id = row.get("created_synid", "")
        if row.get("status") == "created" and entity_id and entity_id not in seen:
            seen.add(entity_id)
            created_ids.append(entity_id)
    if not created_ids:
        return []

    dataset = Dataset(id=dataset_synid).get()
    for entity_id in created_ids:
        ent = syn.get(entity_id, downloadFile=False)
        version = getattr(ent, "versionNumber", None)
        if version is None:
            raise ValueError(f"Could not determine versionNumber for {entity_id}")
        dataset.add_item(EntityRef(id=entity_id, version=version))
    dataset.store()
    return created_ids


def main() -> int:
    ap = argparse.ArgumentParser(description="Run GEO -> Synapse link-entity -> dataset workflow.")
    ap.add_argument("--geo-accession", required=True, help="GEO accession, typically a GSE accession")
    ap.add_argument("--folder-synid", required=True, help="Synapse folder synId for new link entities")
    ap.add_argument("--dataset-synid", required=True, help="Synapse dataset synId to receive newly created entities")
    ap.add_argument("--outdir", default=".", help="Directory for all output files")
    ap.add_argument("--timeout", type=int, default=30, help="HTTP timeout in seconds per request")
    ap.add_argument("--workers", type=int, default=12, help="Concurrent workers for link lookup and entity creation")
    ap.add_argument("--skip-existing", action="store_true", help="Skip creating an entity if the name already exists")
    args = ap.parse_args()

    geo_accession = str(args.geo_accession).strip().upper()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    metadata_csv = outdir / f"{geo_accession}_metadata_combined.csv"
    source_csv = outdir / f"{geo_accession}_sample_sources.csv"
    download_csv = outdir / f"{geo_accession}_download_links.csv"
    created_csv = outdir / f"{geo_accession}_created_link_entities.csv"
    created_ids_txt = outdir / f"{geo_accession}_created_entity_ids.txt"
    errors_txt = outdir / f"{geo_accession}_download_errors.txt"

    try:
        metadata_frames = extract_geo_metadata(geo_accession)
        metadata_df = combine_metadata_frames(metadata_frames)
        if metadata_df.empty:
            raise ValueError(f"No metadata returned for {geo_accession}")
        metadata_df.to_csv(metadata_csv, index=False)

        source_rows = read_source_rows(str(metadata_csv))
        if not source_rows:
            raise ValueError("No GSM/run/experiment/FASTQ source values were found in the GEO metadata.")
        write_source_csv(source_csv, source_rows)

        download_rows, download_errors = build_rows(source_rows, workers=args.workers, timeout=args.timeout)
        if not download_rows:
            raise ValueError("No download links could be built from the detected metadata columns.")
        write_download_links_csv(download_csv, download_rows, args.folder_synid)

        if download_errors:
            with open(errors_txt, "w", encoding="utf-8") as f:
                for sample_id, err in download_errors:
                    f.write(f"{sample_id}\t{err}\n")

        syn = synapseclient.Synapse(skip_checks=True)
        syn.login()

        created_rows = create_link_entities_parallel(
            syn=syn,
            download_csv=str(download_csv),
            folder_synid=args.folder_synid,
            workers=max(1, min(args.workers, 16)),
            skip_existing=args.skip_existing,
        )
        write_created_entities_csv(created_csv, created_rows)

        added_ids = add_new_entities_to_dataset(syn, args.dataset_synid, created_rows)
        write_id_list(created_ids_txt, added_ids)

    except Exception as e:
        print(f"Workflow failed: {e}", file=sys.stderr)
        return 1

    created_count = sum(1 for row in created_rows if row["status"] == "created")
    skipped_count = sum(1 for row in created_rows if row["status"] == "skipped_existing")
    failed_count = sum(1 for row in created_rows if str(row["status"]).startswith("failed:"))

    print(f"Workflow completed for {geo_accession}")
    print(f"Metadata CSV: {metadata_csv}")
    print(f"Detected sources CSV: {source_csv}")
    print(f"Download-link CSV: {download_csv}")
    print(f"Created-entities CSV: {created_csv}")
    print(f"Created entity IDs: {created_ids_txt}")
    if download_errors:
        print(f"Download-link lookup errors: {errors_txt}")
    print(f"Created link entities: {created_count}")
    print(f"Skipped existing link entities: {skipped_count}")
    print(f"Failed link entities: {failed_count}")
    print(f"Added new entities to dataset: {len(added_ids)}")
    return 0 if failed_count == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
