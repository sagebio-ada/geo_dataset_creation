from __future__ import annotations

import re
import tempfile
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd
import synapseclient

# Patterns ordered from most to least specific
_GEO_ACC = re.compile(r'[?&]acc=(GSE\d+)', re.IGNORECASE)
_SRP_ACC = re.compile(r'[?&]acc=(SRP\d+|ERP\d+|DRP\d+)', re.IGNORECASE)
_SRP_TERM = re.compile(r'[?&]term=(SRP\d+|ERP\d+|DRP\d+)', re.IGNORECASE)

_GEO_REPO = "NCBI Gene Expression Omnibus (GEO)"
_SRA_REPO = "NCBI Sequence Read Archive (SRA)"


def parse_accession(external_link: str) -> Optional[str]:
    """Extract a GEO or SRP accession from a Synapse markdown link cell.

    Returns None for ambiguous links (SRX experiment IDs, PRJNA BioProject
    IDs, or anything without a recognisable GEO/SRP accession in the URL).

    Handled formats:
      [GSE277269](...acc=GSE277269)           → GSE277269
      [PRJNA376203](...acc=GSE95157)          → GSE95157  (acc= wins)
      [SRP073767](...acc=SRP073767)           → SRP073767
      [SRP128135](...?term=SRP128135)         → SRP128135
    Skipped:
      [exomeSeq](...?term=SRX3420291)         → None (experiment-level)
      [SRP279383](...?term=PRJNA660307)       → None (BioProject)
    """
    if not external_link:
        return None

    url_m = re.search(r'\]\(([^)]+)\)', external_link)
    if not url_m:
        return None
    url = url_m.group(1)

    m = _GEO_ACC.search(url)
    if m:
        return m.group(1).upper()

    m = _SRP_ACC.search(url)
    if m:
        return m.group(1).upper()

    m = _SRP_TERM.search(url)
    if m:
        return m.group(1).upper()

    return None


def query_unprocessed(
    syn: synapseclient.Synapse,
    table_id: str,
) -> List[Dict]:
    """Return rows from the MC2 datasets table that need a download entity.

    Each row dict has:
      row_id, row_version, dataset_entity_id, accession, grant_number
    Rows where the accession cannot be reliably parsed are silently skipped.
    """
    results = syn.tableQuery(
        f"SELECT datasetId, externalLink, grantNumber "
        f"FROM {table_id} "
        f"WHERE sourceRepository IN ('{_GEO_REPO}', '{_SRA_REPO}') "
        f"AND downloadSynId IS NULL"
    )
    df = results.asDataFrame()

    out = []
    for idx, row in df.iterrows():
        # The DataFrame index is "{ROW_ID}_{ROW_VERSION}" e.g. "31491_1252"
        parts = str(idx).split("_")
        if len(parts) < 2:
            continue
        row_id, row_version = int(parts[0]), int(parts[1])

        accession = parse_accession(row.get("externalLink") or "")
        if accession is None:
            continue
        dataset_id = row.get("datasetId") or ""
        grant_raw = row.get("grantNumber") or []
        grant_number = grant_raw[0] if isinstance(grant_raw, list) and grant_raw else str(grant_raw or "")
        out.append({
            "row_id": row_id,
            "row_version": row_version,
            "dataset_entity_id": str(dataset_id),
            "accession": accession,
            "grant_number": grant_number,
        })
    return out


_GRANT_PROJECT_CACHE: Dict[str, str] = {}

def find_project_for_grant(
    syn: synapseclient.Synapse,
    grant_number: str,
    grant_table_id: str = "syn21918972",
) -> Optional[str]:
    """Return the Synapse project synID for a grant number, or None if not found.

    Uses a module-level cache so repeated calls for the same grant don't re-query.
    """
    if not grant_number:
        return None
    if grant_number in _GRANT_PROJECT_CACHE:
        return _GRANT_PROJECT_CACHE[grant_number] or None

    _syn_re = re.compile(r'(syn\d+)', re.IGNORECASE)
    try:
        results = syn.tableQuery(
            f"SELECT grantSynapseProject FROM {grant_table_id} "
            f"WHERE grantNumber LIKE '%{grant_number}%'"
        )
        df = results.asDataFrame()
    except Exception:
        _GRANT_PROJECT_CACHE[grant_number] = ""
        return None

    project_synid = ""
    if not df.empty:
        url = str(df.iloc[0].get("grantSynapseProject") or "")
        m = _syn_re.search(url)
        if m:
            project_synid = m.group(1)

    _GRANT_PROJECT_CACHE[grant_number] = project_synid
    return project_synid or None


def fetch_curator_metadata(
    syn: synapseclient.Synapse,
    table_id: str,
    accession: str,
) -> Dict:
    """Fetch curator-maintained metadata for an accession from the MC2 datasets table.

    Returns a dict with:
      curator_assay  — list of assay values (for dataset measurementTechnique)
      tumor_type     — list of tumor types (for file tumorType annotation)
      organ          — list of tissues (for file organ annotation)
    Returns empty dict if no matching row found.
    """
    try:
        results = syn.tableQuery(
            f"SELECT assay, tumorType, tissue FROM {table_id} "
            f"WHERE externalLink LIKE '%{accession}%'"
        )
        df = results.asDataFrame()
    except Exception:
        return {}

    if df.empty:
        return {}

    row = df.iloc[0]

    def _to_list(val) -> list:
        if isinstance(val, list):
            return [v for v in val if v]
        if isinstance(val, str) and val:
            return [val]
        return []

    return {
        "curator_assay": _to_list(row.get("assay")),
        "tumor_type": _to_list(row.get("tumorType")),
        "organ": _to_list(row.get("tissue")),
    }


def set_download_synid(
    syn: synapseclient.Synapse,
    table_id: str,
    row_id: int,
    row_version: int,
    download_synid: str,
) -> None:
    """Write the new Dataset synID back into the MC2 table's downloadSynId column.

    This write is transient — the table is rebuilt from the manifest CSV on every
    sync_datasets.py run. It serves as an idempotency guard so the bulk workflow
    does not re-process the same accession before the next sync. For a durable
    update use update_manifest_datasetview_ids() instead.
    """
    data = pd.DataFrame([{
        "ROW_ID": row_id,
        "ROW_VERSION": row_version,
        "downloadSynId": download_synid,
    }])
    syn.store(synapseclient.Table(table_id, data))


# Matches GSE/SRP/ERP/DRP accessions in acc=, term=, or study= URL params
_RAW_ACC = re.compile(
    r'[?&](?:acc|term|study)=(GSE\d+|SRP\d+|ERP\d+|DRP\d+)',
    re.IGNORECASE,
)


def update_manifest_datasetview_ids(
    syn: synapseclient.Synapse,
    manifest_synid: str,
    accession_to_synid: Dict[str, str],
) -> int:
    """Update DatasetView_id in the manifest CSV for newly indexed GEO/SRA datasets.

    Matches rows by parsing the GEO/SRP accession out of the 'Dataset Url' column
    (more reliable than 'Dataset Alias', which can be prefixed like
    "Processed_GSE186344"). For each matched row, overwrites DatasetView_id with
    the new Synapse Dataset synID so that the next sync_datasets.py run will detect
    the entity as a Synapse Dataset and set downloadType = "Synapse Indexed".

    Downloads the latest manifest version, modifies it in a temp file, and stores
    a new version. Returns the number of rows updated (0 if nothing matched).
    """
    entity = syn.get(manifest_synid, downloadFile=True, ifcollision="overwrite.local")
    df = pd.read_csv(entity.path, dtype=str).fillna("")

    # Strip spaces from column names to match sync_datasets.py convention
    df.columns = [c.replace(" ", "") for c in df.columns]

    if "DatasetUrl" not in df.columns or "DatasetView_id" not in df.columns:
        raise ValueError(
            f"Manifest {manifest_synid} missing expected columns. "
            f"Found: {list(df.columns)}"
        )

    # Build a lookup: parsed accession (upper) → row index
    manifest_acc: Dict[str, int] = {}
    for idx, row in df.iterrows():
        m = _RAW_ACC.search(row.get("DatasetUrl", ""))
        if m:
            manifest_acc[m.group(1).upper()] = idx

    updated = 0
    for accession, new_synid in accession_to_synid.items():
        idx = manifest_acc.get(accession.upper())
        if idx is None:
            continue
        df.at[idx, "DatasetView_id"] = new_synid
        updated += 1

    if updated == 0:
        return 0

    # Restore original column names (with spaces) so the file stays compatible
    # with the curator workflow and sync_datasets.py
    original_cols = pd.read_csv(entity.path, nrows=0).columns.tolist()
    df.columns = original_cols

    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".csv", delete=False,
        dir=Path(entity.path).parent, prefix="manifest_updated_",
        encoding="utf-8",
    ) as tmp:
        tmp_path = tmp.name
    df.to_csv(tmp_path, index=False)

    entity.path = tmp_path
    syn.store(entity)
    return updated
