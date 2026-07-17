from __future__ import annotations

import sys
from typing import Any, Dict, List

from geo_synapse.ena import ena_filereport, make_session, normalize_accession

_SRP_RUN_FIELDS = ("run_accession", "sample_accession", "library_strategy", "study_accession")


def fetch_srp_study_metadata(srp_accession: str, timeout: int = 30) -> Dict[str, Any]:
    """Fetch study-level metadata for an SRP accession from ENA.

    Returns a dict shaped like fetch_geo_series_metadata():
      title, summary, contributors, pubmed_ids, citations, is_public,
      nsamples, library_strategies, first_public
    """
    result: Dict[str, Any] = {
        "srp_accession": srp_accession.upper(),
        "is_public": True,
        "contributors": [],
        "pubmed_ids": [],
        "citations": [],
    }

    with make_session() as session:
        try:
            r = session.get(
                "https://www.ebi.ac.uk/ena/portal/api/search",
                params={
                    "result": "study",
                    "query": f'secondary_study_accession="{srp_accession}"',
                    "fields": "study_title,study_description,center_name,first_public",
                    "format": "json",
                },
                timeout=timeout,
            )
            r.raise_for_status()
            data = r.json()
            if data:
                study = data[0]
                if study.get("study_title"):
                    result["title"] = study["study_title"]
                if study.get("study_description"):
                    result["summary"] = study["study_description"]
                if study.get("center_name"):
                    result["contributors"] = [study["center_name"]]
                if study.get("first_public"):
                    result["first_public"] = study["first_public"]
        except Exception as e:
            print(
                f"Warning: ENA study metadata fetch failed for {srp_accession}: {e}",
                file=sys.stderr,
            )

        try:
            rows = ena_filereport(
                session, srp_accession, fields=list(_SRP_RUN_FIELDS), timeout=timeout
            )
            samples = {r.get("sample_accession", "") for r in rows if r.get("sample_accession")}
            result["nsamples"] = len(samples)
            strategies = sorted({
                r.get("library_strategy", "").strip()
                for r in rows
                if r.get("library_strategy", "").strip()
            })
            result["library_strategies"] = strategies
            bioprojects = {r.get("study_accession", "").strip() for r in rows if r.get("study_accession", "").strip()}
            if bioprojects:
                result["bioproject"] = next(iter(bioprojects))
        except Exception:
            result.setdefault("nsamples", 0)
            result.setdefault("library_strategies", [])

    return result


def get_srp_source_rows(srp_accession: str, timeout: int = 30) -> List[dict]:
    """Return source rows for all runs under an SRP accession.

    Each row has:
      sample_id   — BioSample accession (SAMN...) or run accession as fallback
      source_type — "run"
      source_value — SRR accession
    """
    with make_session() as session:
        rows = ena_filereport(
            session,
            srp_accession,
            fields=list(_SRP_RUN_FIELDS),
            timeout=timeout,
        )

    out = []
    for row in rows:
        run = normalize_accession(row.get("run_accession", ""))
        sample = row.get("sample_accession", "").strip()
        if not run:
            continue
        out.append({
            "sample_id": sample or run,
            "source_type": "run",
            "source_value": run,
        })
    return out
