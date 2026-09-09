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
    "md5", "file_size", "fileFormat", "dataSubtype",
    "species", "sex", "run_type", "assay", "platform",
    "read_count", "base_count", "experiment_accession", "ena_sample_accession",
    "biosample_accession", "tissue", "cell_line", "cell_type", "cell_subtype",
    "disease", "treatment", "age", "developmental_stage", "biomaterial_provider",
    "genotype", "strain", "source_name", "passage_number",
    "library_selection", "library_source", "sample_title",
    "tumor_type", "organ",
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
    if row.get("source_type") == "geo_ftp":
        annotations: dict = {"resourceType": "experimentalData"}
        fmt = str(row.get("fileFormat", "")).strip()
        subtype = str(row.get("dataSubtype", "")).strip()
        if fmt:
            annotations["fileFormat"] = fmt
        if subtype:
            annotations["dataSubtype"] = subtype
        for csv_key, synapse_key in (
            ("sample_id", "sample_id"),
            ("sample_id", "individualID"),
            ("biosample_accession", "biosampleAccession"),
            ("biosample_accession", "specimenID"),
            ("species", "species"),
            ("assay", "assay"),
            ("platform", "platform"),
            ("tissue", "tissue"),
            ("cell_line", "cellLine"),
            ("cell_type", "cellType"),
            ("cell_subtype", "cellSubtype"),
            ("disease", "diagnosis"),
            ("sex", "sex"),
            ("age", "age"),
            ("genotype", "genotype"),
            ("treatment", "treatment"),
            ("developmental_stage", "developmentalStage"),
            ("passage_number", "passageNumber"),
        ):
            value = row.get(csv_key, "")
            if value:
                annotations[synapse_key] = value
        for csv_key, synapse_key in (
            ("tumor_type", "tumorType"),
            ("organ", "organ"),
        ):
            value = row.get(csv_key, "")
            if value:
                annotations[synapse_key] = [v.strip() for v in value.split(";") if v.strip()]
        return annotations

    annotations = {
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
        ("biosample_accession", "biosampleAccession"),
        ("biosample_accession", "specimenID"),
        ("sample_id", "individualID"),
        ("tissue", "tissue"),
        ("cell_line", "cellLine"),
        ("cell_type", "cellType"),
        ("cell_subtype", "cellSubtype"),
        ("disease", "diagnosis"),
        ("treatment", "treatment"),
        ("age", "age"),
        ("developmental_stage", "developmentalStage"),
        ("genotype", "genotype"),
        ("strain", "strain"),
        ("passage_number", "passageNumber"),
        ("source_name", "sampleDescription"),  # BioSample fallback; overridden below if sample_title present
        ("library_selection", "libraryPreparationMethod"),
        ("library_source", "librarySource"),
        ("sample_title", "sampleDescription"),  # ENA value takes priority over source_name
    ):
        value = row.get(csv_key, "")
        if value:
            annotations[synapse_key] = value

    # Semicolon-delimited fields from MC2 curator table — store as lists
    for csv_key, synapse_key in (
        ("tumor_type", "tumorType"),
        ("organ", "organ"),
    ):
        value = row.get(csv_key, "")
        if value:
            annotations[synapse_key] = [v.strip() for v in value.split(";") if v.strip()]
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

        _handled = {"name", "sample_id", "link", "synid", "source_type", "source_value", "run_accession"}
        _extra_cols = [f for f in _DOWNLOAD_CSV_FIELDS if f not in _handled]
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
            eid = existing[name]
            ent = syn.get(eid, downloadFile=False)
            merged = dict(ent.annotations or {})
            merged.update(_build_file_annotations(row))
            ent.annotations = merged
            syn.store(ent)
            result.update({"created_synid": eid, "status": "updated_existing"})
            return result
        ent = File(path=link, name=name, parent=parent, synapseStore=False)
        # Set contentMd5 on the ExternalFileHandle so the Croissant DAG can read
        # the actual checksum instead of falling back to "unknown_md5".
        md5 = str(row.get("md5", "")).strip()
        if md5:
            ent["md5"] = md5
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
    _ADDABLE = {"created", "updated_existing", "skipped_existing"}
    candidate_ids: List[str] = []
    seen: Set[str] = set()
    for row in created_rows:
        entity_id = row.get("created_synid", "")
        if row.get("status") in _ADDABLE and entity_id and entity_id not in seen:
            seen.add(entity_id)
            candidate_ids.append(entity_id)
    if not candidate_ids:
        return []

    dataset = Dataset(id=dataset_synid).get(synapse_client=syn)
    # Avoid duplicate-entity errors when re-running: skip entities already present.
    existing_ids: Set[str] = {
        item.id
        for item in (dataset.items or [])
        if getattr(item, "id", None)
    }
    added_ids: List[str] = []
    for entity_id in candidate_ids:
        if entity_id in existing_ids:
            continue
        ent = syn.get(entity_id, downloadFile=False)
        version = getattr(ent, "versionNumber", None)
        if version is None:
            raise ValueError(f"Could not determine versionNumber for {entity_id}")
        dataset.add_item(EntityRef(id=entity_id, version=version))
        added_ids.append(entity_id)
    if added_ids:
        dataset.store(synapse_client=syn)
    return added_ids


def find_project(syn: synapseclient.Synapse, entity_id: str) -> Any:
    """Walk up the Synapse hierarchy and return the Project entity.

    Uses the REST API directly so that it works for all entity types
    including Dataset (which the older syn.get() cannot read).
    """
    current_id = entity_id
    for _ in range(20):
        entity = syn.restGET(f"/entity/{current_id}")
        concrete_type = entity.get("concreteType", "")
        if concrete_type.split(".")[-1] == "Project":
            class _Project:
                pass
            p = _Project()
            p.id = entity["id"]
            p.name = entity.get("name", "")
            p.concreteType = concrete_type
            return p
        parent_id = entity.get("parentId")
        if not parent_id or parent_id == current_id:
            break
        current_id = parent_id
    # Fallback: return whatever we landed on
    class _Entity:
        pass
    e = _Entity()
    e.id = current_id
    e.name = entity.get("name", "")
    e.concreteType = entity.get("concreteType", "")
    return e


def find_or_create_folder(
    syn: synapseclient.Synapse, name: str, parent_id: str
) -> str:
    """Return synID of a folder named *name* under *parent_id*, creating it if absent.

    Matching is case-insensitive so that existing "datasets" folders are found
    even when the caller passes "Datasets" (and vice versa).
    """
    import synapseclient as _sc
    name_lower = name.lower()
    for child in syn.getChildren(parent_id, includeTypes=["folder"]):
        if child["name"].lower() == name_lower:
            return child["id"]
    return syn.store(_sc.Folder(name=name, parent=parent_id)).id


def _latest_stable_version(syn: synapseclient.Synapse, dataset_synid: str) -> int:
    """Return the latest stable snapshot version number for a Dataset.

    Synapse always keeps a live draft at versionNumber N while stable
    snapshots are 1 … N-1.  When there are no stable snapshots yet the
    draft IS version 1 and is the only version available.
    """
    ds_ent = syn.restGET(f"/entity/{dataset_synid}")
    draft_ver = int(ds_ent.get("versionNumber", 1))
    # draft_ver > 1 means at least one stable snapshot exists
    return draft_ver - 1 if draft_ver > 1 else 1


def add_to_dataset_collection(
    syn: synapseclient.Synapse,
    collection_synid: str,
    dataset_synid: str,
) -> None:
    """Add or update a Dataset entity in a DatasetCollection via REST.

    Always points the collection item to the latest stable snapshot so the
    Croissant DAG (and other consumers) read the most recent stable version.

    Uses the REST API directly because synapseclient's DatasetCollection.add_item
    does not populate the required versionNumber field, causing a 400 from the
    server ("Each dataset collection item must have a non-null version number").
    """
    import json as _json

    version = _latest_stable_version(syn, dataset_synid)

    coll = syn.restGET(f"/entity/{collection_synid}")
    items = coll.get("items", [])

    # Update version if already present, otherwise append
    for it in items:
        if it.get("entityId") == dataset_synid:
            if it.get("versionNumber") == version:
                return  # already correct
            it["versionNumber"] = version
            coll["items"] = items
            syn.restPUT(f"/entity/{collection_synid}", body=_json.dumps(coll))
            return

    items.append({"entityId": dataset_synid, "versionNumber": version})
    coll["items"] = items
    syn.restPUT(f"/entity/{collection_synid}", body=_json.dumps(coll))


def create_synapse_dataset(
    syn: synapseclient.Synapse, name: str, parent_id: str
) -> str:
    """Create a new empty Synapse Dataset entity and return its synID."""
    ds = Dataset(name=name, parent_id=parent_id)
    ds.store(synapse_client=syn)
    return ds.id


def derive_synapse_annotations(
    syn: synapseclient.Synapse,
    dataset_synid: str,
    series_meta: Optional[Dict[str, Any]] = None,
    folder_synid: Optional[str] = None,
    study_synid: Optional[str] = None,
) -> Dict[str, Any]:
    """Derive PortalDataset fields that can be read directly from Synapse.

    study_synid: if provided, used directly as studyId (the originating PI
    project). Pass this when datasets are hosted in a central public project
    rather than the PI's own project, so the annotation still links back to
    the correct study.
    """
    annotations: Dict[str, Any] = {}

    if study_synid:
        annotations["studyId"] = [study_synid]
    else:
        # Preserve an already-set studyId rather than inferring from the
        # dataset's container — datasets now live in the central public project
        # (syn76986881) so walking up the tree gives the wrong project.
        try:
            raw = syn.restGET(f"/entity/{dataset_synid}/annotations2")
            existing = raw.get("annotations", {}).get("studyId", {}).get("value", [])
            if existing:
                annotations["studyId"] = [str(existing[0])]
        except Exception:
            pass

    if series_meta is not None and "is_public" in series_meta:
        annotations["accessType"] = ["Open Access" if series_meta["is_public"] else "Controlled Access"]
    else:
        try:
            anon_perms = syn.getPermissions(dataset_synid, None)
            annotations["accessType"] = ["Open Access" if anon_perms else "Controlled Access"]
        except Exception:
            pass

    if folder_synid:
        try:
            # Inspect first child to determine whether files are hosted in
            # Synapse (FileEntity) or externally linked (Link/ExternalLink).
            first = next(iter(syn.getChildren(folder_synid, includeTypes=["file", "link"])), None)
            if first is not None:
                is_file = "FileEntity" in first.get("type", "") or first.get("type", "").endswith(".FileEntity")
                annotations["downloadType"] = "Synapse Hosted" if is_file else "Synapse Indexed"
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

    Uses the /annotations2 REST endpoint directly because Dataset.store()
    in synapseclient 4.x incorrectly references data_file_handle_id.
    """
    import json as _json

    raw = syn.restGET(f'/entity/{dataset_synid}/annotations2')
    existing: Dict[str, Any] = {}
    for key, val in raw.get('annotations', {}).items():
        values = val.get('value', [])
        existing[key] = values[0] if len(values) == 1 else values

    merged = {**existing, **annotations}
    for field in _PORTAL_DATASET_FIELDS:
        if field not in merged:
            merged[field] = ""

    # Build annotations2 payload: each value must be a typed list
    ann2: Dict[str, Any] = {}
    for key, val in merged.items():
        if isinstance(val, list):
            values = [str(v) for v in val]
        elif isinstance(val, bool):
            values = [str(val).lower()]
        elif isinstance(val, int):
            values = [str(val)]
        else:
            values = [str(val)]
        ann2[key] = {'type': 'STRING', 'value': values}

    payload = {'id': dataset_synid, 'etag': raw['etag'], 'annotations': ann2}
    syn.restPUT(f'/entity/{dataset_synid}/annotations2', _json.dumps(payload))


def make_entities_public(
    syn: synapseclient.Synapse, dataset_synid: str, folder_synid: str
) -> int:
    """Set public access on the dataset and all link entities in the folder.

    Synapse's REST API restricts both PUBLIC (273948) and AUTHENTICATED_USERS (273949)
    to READ only. DOWNLOAD for all registered users must be enabled via the Synapse
    web UI sharing dialog ("Anyone on Synapse: Can Download").
    - PUBLIC (273948):              READ → "Anyone on the web: Can view"
    - AUTHENTICATED_USERS (273949): READ → registered users can view
    """
    PUBLIC = 273948
    AUTHENTICATED_USERS = 273949
    ids = [dataset_synid] + [c["id"] for c in syn.getChildren(folder_synid)]

    def _grant(eid: str) -> None:
        syn.setPermissions(eid, principalId=PUBLIC, accessType=["READ"])
        syn.setPermissions(eid, principalId=AUTHENTICATED_USERS, accessType=["READ"])

    failures = 0
    with ThreadPoolExecutor(max_workers=16) as ex:
        futs = {ex.submit(_grant, eid): eid for eid in ids}
        for fut in as_completed(futs):
            try:
                fut.result()
            except Exception as e:
                print(f"Warning: could not set public access on {futs[fut]}: {e}", file=sys.stderr)
                failures += 1
    return len(ids) - failures
