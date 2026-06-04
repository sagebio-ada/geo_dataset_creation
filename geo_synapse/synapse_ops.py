from __future__ import annotations

import csv
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from threading import Lock
from typing import Any, Dict, List, Optional, Sequence, Set

import synapseclient
from synapseclient import File
from synapseclient.models import Dataset, EntityRef

from geo_synapse.ena import clean_cell, ZERO_WIDTH

_DOWNLOAD_CSV_FIELDS = [
    "sample_id", "name", "source_type", "source_value", "run_accession", "link",
    "md5", "file_size", "species", "sex", "run_type", "assay", "platform",
    "read_count", "base_count", "experiment_accession", "ena_sample_accession",
    "synid",
]

# All user-managed PortalDataset fields. Excludes datePublished and
# croissant_file_s3_object which are managed by Synapse/the Croissant DAG.
_PORTAL_DATASET_FIELDS: List[str] = [
    "accessType", "ageGroup", "alternateName", "citation", "conditionsOfAccess",
    "contributor", "countryOfOrigin", "creator", "dataType", "dataUseModifiers",
    "description", "diseaseFocus", "doi", "externalRepositoryUri", "funder",
    "includedInDataCatalog", "individualCount", "keywords", "license",
    "manifestation", "measurementTechnique", "series", "species", "specimenCount",
    "studyId", "subject", "title", "visualizeDataOn", "yearProcessed",
]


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


def write_source_csv(path: Path, rows: Sequence[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["sample_id", "source_type", "source_value"])
        w.writeheader()
        w.writerows(rows)


def write_download_links_csv(path: Path, rows: Sequence[dict], folder_synid: str) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=_DOWNLOAD_CSV_FIELDS)
        w.writeheader()
        for row in rows:
            w.writerow({**row, "synid": folder_synid})


def write_created_entities_csv(path: Path, rows: Sequence[dict]) -> None:
    fieldnames = [
        "sample_id", "source_type", "source_value", "run_accession", "link",
        "md5", "file_size", "species", "sex", "run_type", "assay", "platform",
        "read_count", "base_count", "experiment_accession", "ena_sample_accession",
        "synid", "created_synid", "status",
    ]
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def write_id_list(path: Path, ids: Sequence[str]) -> None:
    with open(path, "w", encoding="utf-8") as f:
        for entity_id in ids:
            f.write(f"{entity_id}\n")


def list_child_name_to_id(syn: synapseclient.Synapse, parent_id: str) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    for child in syn.getChildren(parent_id):
        nm = child.get("name")
        cid = child.get("id")
        if nm and cid:
            mapping[nm] = cid
    return mapping


def read_link_rows(path: str, folder_synid_override: Optional[str] = None) -> List[dict]:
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
            raise ValueError(f"Missing column 'name' or 'sample_id'. Headers: {reader.fieldnames}")
        if not link_col:
            raise ValueError(f"Missing column 'link'. Headers: {reader.fieldnames}")
        if not folder_synid_override and not synid_col:
            raise ValueError(f"Missing column 'synid'. Headers: {reader.fieldnames}")

        _extra_cols = [
            "md5", "file_size", "species", "sex", "run_type", "assay", "platform",
            "read_count", "base_count", "experiment_accession", "ena_sample_accession",
        ]
        for line_no, row in enumerate(reader, start=2):
            name = clean_cell(row.get(name_col or "", "")) if name_col else ""
            sample_id = clean_cell(row.get(sample_id_col or "", "")) if sample_id_col else ""
            if not name:
                name = sample_id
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


def create_link_entities_parallel(
    syn: synapseclient.Synapse,
    download_csv: str,
    folder_synid: str,
    workers: int,
    skip_existing: bool,
) -> List[dict]:
    rows = read_link_rows(download_csv, folder_synid_override=folder_synid)
    existing_by_parent: Dict[str, Dict[str, str]] = {}
    lock = Lock()

    def get_existing(parent: str) -> Dict[str, str]:
        with lock:
            if parent not in existing_by_parent:
                existing_by_parent[parent] = list_child_name_to_id(syn, parent) if skip_existing else {}
            return existing_by_parent[parent]

    def create_one(row: dict) -> dict:
        result = dict(row)
        name = row.get("name") or row["sample_id"]
        link = row["link"]
        parent = row["synid"]
        existing = get_existing(parent)
        if skip_existing and name in existing:
            result.update({"created_synid": existing[name], "status": "skipped_existing"})
            return result
        ent = File(path=link, name=name, parent=parent, synapseStore=False)
        ent.annotations = _build_file_annotations(row)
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


def replace_dataset_items_and_delete_old(
    syn: synapseclient.Synapse, dataset_synid: str
) -> List[str]:
    """Clear all items from a dataset, returning old entity IDs after deleting them."""
    dataset = Dataset(id=dataset_synid).get(synapse_client=syn)
    old_ids = [item.id for item in (dataset.items or []) if item.id]
    dataset.items = []
    dataset.store(synapse_client=syn)
    for entity_id in old_ids:
        try:
            syn.delete(entity_id)
        except Exception as e:
            print(f"Warning: could not delete {entity_id}: {e}", file=sys.stderr)
    return old_ids


def add_new_entities_to_dataset(
    syn: synapseclient.Synapse,
    dataset_synid: str,
    created_rows: Sequence[dict],
) -> List[str]:
    created_ids: List[str] = []
    seen: Set[str] = set()
    for row in created_rows:
        entity_id = row.get("created_synid", "")
        if row.get("status") == "created" and entity_id and entity_id not in seen:
            seen.add(entity_id)
            created_ids.append(entity_id)
    if not created_ids:
        return []

    dataset = Dataset(id=dataset_synid).get(synapse_client=syn)
    for entity_id in created_ids:
        ent = syn.get(entity_id, downloadFile=False)
        version = getattr(ent, "versionNumber", None)
        if version is None:
            raise ValueError(f"Could not determine versionNumber for {entity_id}")
        dataset.add_item(EntityRef(id=entity_id, version=version))
    dataset.store(synapse_client=syn)
    return created_ids


def derive_synapse_annotations(
    syn: synapseclient.Synapse,
    dataset_synid: str,
    series_meta: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Derive PortalDataset fields that can be read directly from Synapse."""
    annotations: Dict[str, Any] = {}

    ent = syn.get(dataset_synid, downloadFile=False)
    current = ent
    while getattr(current, "concreteType", "").split(".")[-1] != "Project":
        parent = syn.get(current.parentId, downloadFile=False)
        if parent.id == current.id:
            break
        current = parent
    if getattr(current, "concreteType", "").split(".")[-1] == "Project":
        annotations["studyId"] = [current.id]

    if series_meta is not None and "is_public" in series_meta:
        annotations["accessType"] = ["Open Access" if series_meta["is_public"] else "Controlled Access"]
    else:
        try:
            anon_perms = syn.getPermissions(dataset_synid, None)
            annotations["accessType"] = ["Open Access" if anon_perms else "Controlled Access"]
        except Exception:
            pass

    return annotations


def apply_dataset_annotations(
    syn: synapseclient.Synapse,
    dataset_synid: str,
    annotations: Dict[str, Any],
) -> None:
    """Merge annotations into an existing Synapse dataset and store.

    Any PortalDataset field not already present is initialised to '' so
    every field is always visible in Synapse for curators to complete.
    """
    dataset = Dataset(id=dataset_synid).get(synapse_client=syn)
    merged = dict(dataset.annotations or {})
    merged.update(annotations)
    for field in _PORTAL_DATASET_FIELDS:
        if field not in merged:
            merged[field] = ""
    dataset.annotations = merged
    dataset.store(synapse_client=syn)


def make_entities_public(
    syn: synapseclient.Synapse, dataset_synid: str, folder_synid: str
) -> int:
    """Grant anonymous READ+DOWNLOAD to the dataset and all link entities in the folder."""
    PUBLIC = 273948
    ids = [dataset_synid] + [c["id"] for c in syn.getChildren(folder_synid)]

    def _grant(eid: str) -> None:
        syn.setPermissions(eid, principalId=PUBLIC, accessType=["READ", "DOWNLOAD"])

    failures = 0
    with ThreadPoolExecutor(max_workers=16) as ex:
        futs = {ex.submit(_grant, eid): eid for eid in ids}
        for fut in as_completed(futs):
            try:
                fut.result()
            except Exception as e:
                print(f"Warning: could not make {futs[fut]} public: {e}", file=sys.stderr)
                failures += 1
    return len(ids) - failures
