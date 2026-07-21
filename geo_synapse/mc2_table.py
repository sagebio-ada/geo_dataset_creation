from __future__ import annotations

import re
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
      row_id, row_version, dataset_entity_id, accession
    Rows where the accession cannot be reliably parsed are silently skipped.
    """
    results = syn.tableQuery(
        f"SELECT datasetId, externalLink "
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
        out.append({
            "row_id": row_id,
            "row_version": row_version,
            "dataset_entity_id": str(dataset_id),
            "accession": accession,
        })
    return out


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
    """Write the new Dataset synID back into the MC2 table's downloadSynId column."""
    data = pd.DataFrame([{
        "ROW_ID": row_id,
        "ROW_VERSION": row_version,
        "downloadSynId": download_synid,
    }])
    syn.store(synapseclient.Table(table_id, data))
