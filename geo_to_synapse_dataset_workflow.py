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
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import anthropic
import pandas as pd
import requests
import synapseclient
import yaml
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


_DOWNLOAD_CSV_FIELDS = [
    "sample_id", "name", "source_type", "source_value", "run_accession", "link",
    "md5", "file_size", "species", "sex", "run_type", "assay", "platform",
    "read_count", "base_count", "experiment_accession", "ena_sample_accession",
    "synid",
]


def write_download_links_csv(path: Path, rows: Sequence[dict], folder_synid: str) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=_DOWNLOAD_CSV_FIELDS)
        w.writeheader()
        for row in rows:
            w.writerow({**row, "synid": folder_synid})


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


_PORTAL_SCHEMA_ENUMS: Dict[str, List[str]] = {
    "diseaseFocus": [
        "22q-related schwannomatosis", "LZTR1-related schwannomatosis", "Multiple",
        "NF2-related schwannomatosis", "Neurofibromatosis type 1",
        "SMARCB1-related schwannomatosis", "Schwannomatosis-NEC", "Schwannomatosis-NOS",
    ],
    "manifestation": [
        "Atypical Neurofibroma",
        "Atypical Neurofibromatous Neoplasm with Uncertain Biologic Potential (ANNUBP)",
        "Behavioral", "Breast Cancer", "Cognition", "Cutaneous Neurofibroma", "Glioma",
        "High-Grade Glioma", "Juvenile Myelomonocytic Leukemia (JMML)", "Low-Grade Glioma",
        "Malignant Peripheral Nerve Sheath Tumor (MPNST)", "Melanoma", "Memory",
        "Meningioma", "Pain", "Plexiform Neurofibroma", "Quality of Life", "Schwannoma",
        "Spinal Meningioma (SMN)", "Vision Loss",
    ],
    "dataUseModifiers": [
        "Clinical Care Use", "Collaboration Required", "Disease Specific Research",
        "Ethics Approval Required", "General Research Use", "Genetic Studies Only",
        "Geographical Restriction", "Health or Medical or Biomedical Research",
        "Institution Specific Restriction", "No General Methods Research", "No Restriction",
        "Non-Commercial Use Only", "Not-for-Profit Non-Commercial Use Only",
        "Not-for-Profit Organisation Use Only", "Population Origins or Ancestry Research Only",
        "Population Origins or Ancestry Research Prohibited", "Project Specific Restriction",
        "Publication Moratorium", "Publication Required", "Research Specific Restrictions",
        "Return to Database or Resource", "Time Limit on Use", "User Specific Restriction",
    ],
    "funder": ["CTF", "GFF", "Independent", "NIH-NCI", "NTAP", "Other"],
    "ageGroup": ["Infant", "Child", "Adolescent", "Adult"],
    "license": [
        "CC-0", "CC0 1.0", "CC-BY", "CC-BY 4.0", "CC BY-NC", "CC BY-NC 4.0",
        "CC BY-NC-ND", "CC BY-NC-ND 4.0", "CC BY-SA", "CC BY-SA 4.0",
        "Public Domain", "UNKNOWN",
    ],
    "series": ["NF-OSI Processed Data", "None"],
}


def fill_metadata_with_ai(
    series_meta: Dict[str, Any],
    existing_annotations: Dict[str, Any],
) -> Dict[str, Any]:
    """Use Claude to suggest values for empty PortalDataset fields."""
    empty_fields = {
        k for k, v in existing_annotations.items()
        if v == "" or v == [""] or v == [] or v is None
    }
    if not empty_fields:
        return {}

    context_parts = []
    if series_meta.get("title"):
        context_parts.append(f"Title: {series_meta['title']}")
    if series_meta.get("summary"):
        context_parts.append(f"Abstract: {series_meta['summary']}")
    if series_meta.get("citations"):
        context_parts.append(f"Citation: {series_meta['citations'][0]}")
    if existing_annotations.get("species"):
        context_parts.append(f"Species: {existing_annotations['species']}")
    if existing_annotations.get("measurementTechnique"):
        context_parts.append(f"Assay: {existing_annotations['measurementTechnique']}")
    if existing_annotations.get("dataType"):
        context_parts.append(f"Data type: {existing_annotations['dataType']}")

    field_instructions: List[str] = []
    for field in sorted(empty_fields):
        if field in _PORTAL_SCHEMA_ENUMS:
            opts = _PORTAL_SCHEMA_ENUMS[field]
            field_instructions.append(
                f'- "{field}": select one or more from {json.dumps(opts)}, or null if not applicable'
            )
        elif field in ("keywords",):
            field_instructions.append(
                f'- "{field}": suggest 3–5 short descriptive terms as a JSON array, or null'
            )
        elif field in ("conditionsOfAccess",):
            field_instructions.append(
                f'- "{field}": describe any data access conditions as a short string, or null'
            )
        elif field in ("doi", "alternateName", "contributor",
                       "countryOfOrigin", "subject", "visualizeDataOn",
                       "individualCount", "includedInDataCatalog"):
            field_instructions.append(
                f'- "{field}": suggest an appropriate value or null if unknown'
            )

    if not field_instructions:
        return {}

    prompt = f"""You are a biomedical data curator for the NF Data Portal (neurofibromatosis research).
Given the following study information, suggest values for each metadata field listed below.
Return ONLY a valid JSON object — no explanation, no markdown fences.
Use null for fields you cannot confidently fill.
For array fields, return a JSON array; for scalar fields, return a string.

Study context:
{chr(10).join(context_parts)}

Fields to fill:
{chr(10).join(field_instructions)}"""

    try:
        client = anthropic.Anthropic()
        message = client.messages.create(
            model="claude-sonnet-4-6",
            max_tokens=1024,
            messages=[{"role": "user", "content": prompt}],
        )
        raw = message.content[0].text.strip()
        # Strip markdown fences if model adds them
        if raw.startswith("```"):
            raw = raw.split("\n", 1)[1].rsplit("```", 1)[0].strip()
        suggestions = json.loads(raw)
    except Exception as e:
        print(f"Warning: AI metadata fill failed: {e}", file=sys.stderr)
        return {}

    result: Dict[str, Any] = {}
    for field, value in suggestions.items():
        if value is None or value == "" or value == []:
            continue
        if field in _PORTAL_SCHEMA_ENUMS:
            allowed = set(_PORTAL_SCHEMA_ENUMS[field])
            values = value if isinstance(value, list) else [value]
            valid = [v for v in values if v in allowed]
            if valid:
                result[field] = valid
        else:
            result[field] = value if isinstance(value, list) else [value]
    return result


def make_entities_public(
    syn: synapseclient.Synapse, dataset_synid: str, folder_synid: str
) -> int:
    """Grant anonymous READ+DOWNLOAD to the dataset and all link entities in the folder."""
    from concurrent.futures import ThreadPoolExecutor, as_completed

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


def derive_synapse_annotations(
    syn: synapseclient.Synapse,
    dataset_synid: str,
    series_meta: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Derive PortalDataset fields that can be read directly from Synapse."""
    annotations: Dict[str, Any] = {}

    ent = syn.get(dataset_synid, downloadFile=False)

    # studyId: walk up the entity hierarchy to the parent Project
    current = ent
    while getattr(current, "concreteType", "").split(".")[-1] != "Project":
        parent = syn.get(current.parentId, downloadFile=False)
        if parent.id == current.id:
            break
        current = parent
    if getattr(current, "concreteType", "").split(".")[-1] == "Project":
        annotations["studyId"] = [current.id]

    # accessType: use GEO series status if available, else check Synapse permissions
    if series_meta is not None and "is_public" in series_meta:
        annotations["accessType"] = ["Open Access" if series_meta["is_public"] else "Controlled Access"]
    else:
        try:
            anon_perms = syn.getPermissions(dataset_synid, None)
            annotations["accessType"] = ["Open Access" if anon_perms else "Controlled Access"]
        except Exception:
            pass

    return annotations


def replace_dataset_items_and_delete_old(
    syn: synapseclient.Synapse, dataset_synid: str
) -> List[str]:
    """Clear all items from a dataset, returning the old entity IDs for deletion."""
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

    dataset = Dataset(id=dataset_synid).get(synapse_client=syn)
    for entity_id in created_ids:
        ent = syn.get(entity_id, downloadFile=False)
        version = getattr(ent, "versionNumber", None)
        if version is None:
            raise ValueError(f"Could not determine versionNumber for {entity_id}")
        dataset.add_item(EntityRef(id=entity_id, version=version))
    dataset.store(synapse_client=syn)
    return created_ids


_ASSAY_TO_DATA_TYPE: Dict[str, str] = {
    "RNA-seq": "gene expression",
    "ATAC-seq": "chromatin activity",
    "ChIP-seq": "chromatin activity",
    "miRNA-seq": "gene expression",
    "lncRNA-seq": "gene expression",
    "bisulfite sequencing": "chromatin activity",
    "whole genome sequencing": "genomic variants",
    "whole exome sequencing": "genomic variants",
    "HI-C": "chromatin activity",
    "single-cell RNA-seq": "gene expression",
    "single-nucleus RNA-seq": "gene expression",
    "ISO-seq": "gene expression",
    "NOMe-seq": "chromatin activity",
    "CUT&RUN": "chromatin activity",
    "next generation targeted sequencing": "genomic variants",
}


def _parse_geo_contributor(raw: str) -> str:
    """Parse GEO SOFT contributor string 'LastName,,FirstName' → 'FirstName LastName'."""
    parts = [p.strip() for p in raw.split(",")]
    last = parts[0] if parts else ""
    first = parts[-1] if len(parts) > 1 else ""
    return f"{first} {last}".strip() if first else last


def _fetch_pubmed_citation(pmid: str, timeout: int = 30) -> str:
    """Return a short formatted citation string for a PubMed ID."""
    try:
        r = requests.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
            params={"db": "pubmed", "id": pmid, "retmode": "json"},
            timeout=timeout,
        )
        r.raise_for_status()
        doc = r.json().get("result", {}).get(pmid, {})
        authors = doc.get("authors", [])
        first_author = authors[0].get("name", "") if authors else ""
        et_al = " et al." if len(authors) > 1 else ""
        title = doc.get("title", "").rstrip(".")
        source = doc.get("source", "")
        pubdate = doc.get("pubdate", "")
        year = pubdate.split()[0] if pubdate else ""
        volume = doc.get("volume", "")
        issue = doc.get("issue", "")
        pages = doc.get("pages", "")
        loc = f"{volume}({issue}):{pages}".strip("()")
        eloc = next(
            (e.get("value", "") for e in doc.get("articleids", []) if e.get("idtype") == "doi"),
            "",
        )
        doi_str = f" doi: {eloc}" if eloc else ""
        return f"{first_author}{et_al} ({year}). {title}. {source}. {loc}.{doi_str}".strip()
    except Exception:
        return ""


def fetch_geo_series_metadata(geo_accession: str, timeout: int = 30) -> Dict[str, Any]:
    """Return series-level metadata from GEO SOFT + NCBI eutils + PubMed."""
    result: Dict[str, Any] = {}

    # 1. GEO SOFT — contributors and pubmed IDs
    try:
        soft = requests.get(
            "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",
            params={"acc": geo_accession, "targ": "self", "form": "text", "view": "full"},
            timeout=timeout,
        )
        soft.raise_for_status()
        contributors, pubmed_ids = [], []
        for line in soft.text.splitlines():
            if line.startswith("!Series_contributor = "):
                name = _parse_geo_contributor(line.split(" = ", 1)[1].strip())
                if name:
                    contributors.append(name)
            elif line.startswith("!Series_pubmed_id = "):
                pmid = line.split(" = ", 1)[1].strip()
                if pmid:
                    pubmed_ids.append(pmid)
            elif line.startswith("!Series_status = "):
                status = line.split(" = ", 1)[1].strip().lower()
                result["is_public"] = status.startswith("public")
        if contributors:
            result["contributors"] = contributors
        if pubmed_ids:
            result["pubmed_ids"] = pubmed_ids
    except Exception:
        pass

    # 2. NCBI GDS esummary — title, summary, nsamples, authors
    try:
        search = requests.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "gds", "term": f"{geo_accession}[accn]", "retmode": "json"},
            timeout=timeout,
        )
        search.raise_for_status()
        gds_ids = search.json().get("esearchresult", {}).get("idlist", [])
        if gds_ids:
            gds_summary = requests.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "gds", "id": gds_ids[0], "retmode": "json"},
                timeout=timeout,
            )
            gds_summary.raise_for_status()
            doc = gds_summary.json().get("result", {}).get(gds_ids[0], {})
            result["title"] = doc.get("title", "")
            result["summary"] = doc.get("summary", "")
            result["nsamples"] = doc.get("n_samples") or doc.get("nsamples") or 0
            authors = [
                a.get("name", "").strip()
                for a in doc.get("authors", [])
                if a.get("name", "").strip()
            ]
            if authors:
                result["authors"] = authors
    except Exception:
        pass

    # 3. PubMed — formatted citations
    for pmid in result.get("pubmed_ids", []):
        citation = _fetch_pubmed_citation(pmid, timeout=timeout)
        if citation:
            result.setdefault("citations", []).append(citation)

    return result


def auto_extract_portal_annotations(
    geo_accession: str,
    metadata_df: pd.DataFrame,
    series_meta: Dict[str, Any],
    download_rows: Optional[Sequence[dict]] = None,
) -> Dict[str, Any]:
    """Derive PortalDataset annotations from GEO sample metadata and series info."""
    annotations: Dict[str, Any] = {}

    # Try geofetch organism column first; fall back to ENA species from download rows.
    if "organism" in metadata_df.columns:
        orgs = sorted({
            str(v).strip()
            for v in metadata_df["organism"].dropna()
            if str(v).strip()
        })
        if orgs:
            annotations["species"] = orgs
    if "species" not in annotations and download_rows:
        orgs = sorted({
            str(r.get("species", "")).strip()
            for r in download_rows
            if str(r.get("species", "")).strip()
        })
        if orgs:
            annotations["species"] = orgs

    lib_col = next(
        (c for c in metadata_df.columns if "library_strategy" in c.lower()), None
    )
    if lib_col:
        techniques = sorted({
            str(v).strip()
            for v in metadata_df[lib_col].dropna()
            if str(v).strip()
        })
        if techniques:
            annotations["measurementTechnique"] = techniques

    date_col = next(
        (c for c in metadata_df.columns if "submission_date" in c.lower()), None
    )
    if date_col:
        dates = metadata_df[date_col].dropna()
        if not dates.empty:
            try:
                annotations["yearProcessed"] = int(pd.to_datetime(dates.iloc[0]).year)
            except Exception:
                pass

    if series_meta.get("title"):
        annotations["title"] = [series_meta["title"]]
    if series_meta.get("summary"):
        summary = series_meta["summary"]
        annotations["description"] = summary[:497] + "..." if len(summary) > 500 else summary

    # creator: prefer GEO SOFT contributors; fall back to eutils authors
    creators = series_meta.get("contributors") or series_meta.get("authors") or []
    if creators:
        annotations["creator"] = creators

    if series_meta.get("citations"):
        annotations["citation"] = series_meta["citations"][0]

    nsamples = series_meta.get("nsamples")
    if nsamples:
        annotations["specimenCount"] = int(nsamples)

    # dataType: map from ENA assay values; fall back to geofetch library_strategy column
    assays: set = set()
    if download_rows:
        assays = {str(r.get("assay", "")).strip() for r in download_rows if r.get("assay")}
    if not assays:
        lib_col = next(
            (c for c in metadata_df.columns if c.lower() == "library_strategy"), None
        )
        if lib_col:
            from create_download_links_from_csv import map_assay
            assays = {
                map_assay(str(v).strip())
                for v in metadata_df[lib_col].dropna()
                if str(v).strip()
            }
            assays.discard("")
    data_types = sorted({_ASSAY_TO_DATA_TYPE[a] for a in assays if a in _ASSAY_TO_DATA_TYPE})
    if data_types:
        annotations["dataType"] = data_types

    annotations["externalRepositoryUri"] = [f"geo:{geo_accession}"]

    return annotations


_INTEGER_FIELDS = frozenset({"individualCount", "specimenCount", "yearProcessed"})


def load_metadata_config(config_path: str) -> Dict[str, Any]:
    """Load JSON or YAML PortalDataset annotation overrides from a file."""
    path = Path(config_path)
    with open(path, encoding="utf-8") as f:
        if path.suffix.lower() in (".yaml", ".yml"):
            data = yaml.safe_load(f) or {}
        else:
            data = json.load(f)
    normalized: Dict[str, Any] = {}
    for key, value in data.items():
        if key.startswith("_"):
            continue
        if key == "description":
            normalized[key] = str(value)
        elif key in _INTEGER_FIELDS:
            try:
                normalized[key] = int(str(value).split("[")[0].strip().strip('"').strip("'"))
            except (ValueError, TypeError):
                pass
        elif isinstance(value, list):
            normalized[key] = value
        else:
            normalized[key] = [value]
    return normalized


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


def apply_dataset_annotations(
    syn: synapseclient.Synapse,
    dataset_synid: str,
    annotations: Dict[str, Any],
) -> None:
    """Merge annotations into an existing Synapse dataset and store.

    Any PortalDataset field not already present on the entity (and not
    supplied in `annotations`) is initialised to '' so every field is
    always visible in Synapse for curators to complete.
    """
    dataset = Dataset(id=dataset_synid).get(synapse_client=syn)
    merged = dict(dataset.annotations or {})
    merged.update(annotations)
    for field in _PORTAL_DATASET_FIELDS:
        if field not in merged:
            merged[field] = ""
    dataset.annotations = merged
    dataset.store(synapse_client=syn)


def main() -> int:
    ap = argparse.ArgumentParser(description="Run GEO -> Synapse link-entity -> dataset workflow.")
    ap.add_argument("--geo-accession", required=True, help="GEO accession, typically a GSE accession")
    ap.add_argument("--folder-synid", required=True, help="Synapse folder synId for new link entities")
    ap.add_argument("--dataset-synid", required=True, help="Synapse dataset synId to receive newly created entities")
    ap.add_argument("--outdir", default=".", help="Directory for all output files")
    ap.add_argument("--timeout", type=int, default=30, help="HTTP timeout in seconds per request")
    ap.add_argument("--workers", type=int, default=12, help="Concurrent workers for link lookup and entity creation")
    ap.add_argument("--skip-existing", action="store_true", help="Skip creating an entity if the name already exists")
    ap.add_argument("--replace", action="store_true", help="Remove and delete all current dataset items before adding new ones")
    ap.add_argument("--dry-run", action="store_true", help="Resolve links and write CSVs but make no changes in Synapse")
    ap.add_argument("--nadia", action="store_true", help="Use Claude AI to suggest values for empty PortalDataset fields")
    ap.add_argument("--metadata-config", default=None, help="Path to JSON or YAML file with PortalDataset annotation overrides")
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

        if args.dry_run:
            created_rows = [
                {**row, "created_synid": "", "status": "dry_run"}
                for row in read_link_rows(str(download_csv), folder_synid_override=args.folder_synid)
            ]
            write_created_entities_csv(created_csv, created_rows)
            added_ids = []
            deleted_ids = []
            series_meta = fetch_geo_series_metadata(geo_accession, timeout=args.timeout)
            annotations = auto_extract_portal_annotations(geo_accession, metadata_df, series_meta, download_rows)
            if args.metadata_config:
                annotations.update(load_metadata_config(args.metadata_config))
        else:
            syn = synapseclient.Synapse(skip_checks=True)
            syn.login()

            if args.replace:
                deleted_ids = replace_dataset_items_and_delete_old(syn, args.dataset_synid)
                deleted_ids_txt = outdir / f"{geo_accession}_deleted_entity_ids.txt"
                write_id_list(deleted_ids_txt, deleted_ids)
            else:
                deleted_ids = []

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

            series_meta = fetch_geo_series_metadata(geo_accession, timeout=args.timeout)
            annotations = auto_extract_portal_annotations(geo_accession, metadata_df, series_meta, download_rows)
            annotations.update(derive_synapse_annotations(syn, args.dataset_synid, series_meta))
            if series_meta.get("is_public"):
                made_public = make_entities_public(syn, args.dataset_synid, args.folder_synid)
                print(f"Made {made_public} entities public (GEO series is public)")
            if args.nadia:
                # Merge what we have so far so AI knows what's already set
                current = dict(Dataset(id=args.dataset_synid).get(synapse_client=syn).annotations or {})
                current.update(annotations)
                ai_suggestions = fill_metadata_with_ai(series_meta, current)
                annotations.update(ai_suggestions)
            if args.metadata_config:
                annotations.update(load_metadata_config(args.metadata_config))
            apply_dataset_annotations(syn, args.dataset_synid, annotations)

    except Exception as e:
        print(f"Workflow failed: {e}", file=sys.stderr)
        return 1

    created_count = sum(1 for row in created_rows if row["status"] == "created")
    dry_run_count = sum(1 for row in created_rows if row["status"] == "dry_run")
    skipped_count = sum(1 for row in created_rows if row["status"] == "skipped_existing")
    failed_count = sum(1 for row in created_rows if str(row["status"]).startswith("failed:"))

    mode = "DRY RUN" if args.dry_run else "completed"
    print(f"Workflow {mode} for {geo_accession}")
    print(f"Metadata CSV: {metadata_csv}")
    print(f"Detected sources CSV: {source_csv}")
    print(f"Download-link CSV: {download_csv}")
    print(f"Created-entities CSV: {created_csv}")
    print(f"Created entity IDs: {created_ids_txt}")
    if download_errors:
        print(f"Download-link lookup errors: {errors_txt}")
    if args.dry_run:
        print(f"Would-create link entities: {dry_run_count}")
    else:
        print(f"Created link entities: {created_count}")
    print(f"Skipped existing link entities: {skipped_count}")
    print(f"Failed link entities: {failed_count}")
    if args.replace and deleted_ids:
        print(f"Removed and deleted old entities: {len(deleted_ids)}")
    print(f"Added new entities to dataset: {len(added_ids)}")
    if annotations:
        print(f"Dataset annotations applied: {sorted(annotations)}")
    return 0 if failed_count == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
