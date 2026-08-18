from __future__ import annotations

import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from typing import Any, Dict, FrozenSet, List

from geo_synapse.ena import make_session

# Maps BioSample XML attribute_name → snake_case key used in download_rows / CSV
_BIOSAMPLE_ATTR_MAP: Dict[str, str] = {
    "tissue": "tissue",
    "tissue type": "tissue",
    "tissue_type": "tissue",
    "cell_line": "cell_line",
    "cell line": "cell_line",
    "cell type": "cell_type",
    "cell_type": "cell_type",
    "cell_subtype": "cell_subtype",
    "cell subtype": "cell_subtype",
    "disease": "disease",
    "disease state": "disease",
    "disease_state": "disease",
    "treatment": "treatment",
    "drug treatment": "treatment",
    "drug_treatment": "treatment",
    "age": "age",
    "dev_stage": "developmental_stage",
    "developmental stage": "developmental_stage",
    "biomaterial_provider": "biomaterial_provider",
    "biomaterial provider": "biomaterial_provider",
    # Sex — harmonized BioSample name; complements ENA sex field
    "sex": "sex",
    # Genotype / strain — common in mouse model and cell-line cancer datasets
    "genotype": "genotype",
    "genotype/variation": "genotype",
    "genetic background": "genotype",
    "strain": "strain",
    "strain/background": "strain",
    "organism variant": "strain",
    # Source name — free-text sample description, used as sampleDescription fallback
    "source_name": "source_name",
    # Cell line passage — useful for in-vitro experiments
    "passage": "passage_number",
    "passage number": "passage_number",
    "passage_number": "passage_number",
}

# Fields that vary per sample — only annotated at file level, not dataset level
_SAMPLE_LEVEL_ATTRS: FrozenSet[str] = frozenset({"treatment"})

_BATCH_SIZE = 100


def fetch_biosample_attributes(
    accessions: List[str], timeout: int = 30
) -> Dict[str, Dict[str, str]]:
    """Fetch BioSample attributes from NCBI for a list of SAMN/SRS accessions.

    Returns {accession: {row_key: value}} where row_key uses the snake_case
    names from _BIOSAMPLE_ATTR_MAP.
    """
    unique = list({a for a in accessions if a})
    if not unique:
        return {}

    results: Dict[str, Dict[str, str]] = {}
    with make_session() as session:
        for i in range(0, len(unique), _BATCH_SIZE):
            batch = unique[i : i + _BATCH_SIZE]
            try:
                r = session.get(
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                    params={"db": "biosample", "id": ",".join(batch), "retmode": "xml"},
                    timeout=timeout,
                )
                r.raise_for_status()
                root = ET.fromstring(r.content)
                for bs in root.findall(".//BioSample"):
                    samn = bs.get("accession", "")
                    # Also index by SRS/ERS/DRS so GEO lookups work
                    sra_id = ""
                    for id_el in bs.findall(".//Id"):
                        if id_el.get("db") == "SRA":
                            sra_id = id_el.text or ""
                            break
                    attrs: Dict[str, str] = {}
                    for attr in bs.findall(".//Attribute"):
                        raw_name = (
                            attr.get("attribute_name")
                            or attr.get("harmonized_name")
                            or ""
                        ).lower().strip()
                        key = _BIOSAMPLE_ATTR_MAP.get(raw_name)
                        if key and attr.text and attr.text.strip():
                            attrs[key] = attr.text.strip()
                    for acc in filter(None, [samn, sra_id]):
                        results[acc] = attrs
            except Exception as e:
                print(
                    f"Warning: BioSample fetch failed for batch [{batch[0]}...]: {e}",
                    file=sys.stderr,
                )
    return results


def enrich_download_rows(
    download_rows: List[dict], biosample_attrs: Dict[str, Dict[str, str]]
) -> List[dict]:
    """Merge BioSample attributes into download rows in-place (returns new list)."""
    enriched = []
    for row in download_rows:
        # For SRP: sample_id = SAMN; for GEO: biosample_accession = SAMN, ena_sample_accession = SRS
        lookup_keys = [
            row.get("biosample_accession", ""),
            row.get("sample_id", ""),
            row.get("ena_sample_accession", ""),
        ]
        attrs: Dict[str, str] = {}
        for key in lookup_keys:
            if key and key in biosample_attrs:
                attrs = biosample_attrs[key]
                break
        enriched.append({**row, **attrs})
    return enriched


def extract_dataset_biosample_annotations(
    download_rows: List[dict],
) -> Dict[str, Any]:
    """Return dataset-level annotations derived from uniform BioSample fields.

    A field is "uniform" if it has exactly one distinct non-empty value across
    all rows. Uniform values (excluding treatment which is always file-level)
    are candidates for dataset-level keywords / subject.
    """
    all_keys = set(_BIOSAMPLE_ATTR_MAP.values()) - _SAMPLE_LEVEL_ATTRS
    values_by_key: Dict[str, set] = defaultdict(set)
    for row in download_rows:
        for k in all_keys:
            v = str(row.get(k, "")).strip()
            if v:
                values_by_key[k].add(v)

    uniform: Dict[str, str] = {
        k: next(iter(v)) for k, v in values_by_key.items() if len(v) == 1
    }
    if not uniform:
        return {}

    annotations: Dict[str, Any] = {}

    keyword_fields = [
        "disease", "tissue", "cell_line", "cell_subtype", "cell_type",
        "genotype", "strain",
    ]
    keywords = [uniform[f] for f in keyword_fields if f in uniform]
    if keywords:
        annotations["keywords"] = keywords

    subject_parts = [uniform[f] for f in ["cell_line", "disease"] if f in uniform]
    if not subject_parts and "strain" in uniform:
        subject_parts = [uniform["strain"]]
    if subject_parts:
        annotations["subject"] = [" / ".join(subject_parts)]

    # contributor from biomaterial_provider if uniform
    if "biomaterial_provider" in uniform:
        annotations["contributor"] = [uniform["biomaterial_provider"]]

    # individualCount: if all samples share one cell line → 1 biological individual
    if "cell_line" in uniform:
        annotations["individualCount"] = 1

    return annotations
