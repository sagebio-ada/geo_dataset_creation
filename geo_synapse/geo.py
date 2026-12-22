from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Sequence

import copy

import pandas as pd
import requests
from geofetch import Geofetcher
from geofetch.geofetch import _sanitize_name, _standardize_colnames, _update_columns


def _patched_check_sample_name_standard(metadata_dict):
    """Drop-in for Geofetcher._check_sample_name_standard.

    Upstream crashes with KeyError when a sample lacks 'Sample_title'.
    Falls back to the GSM accession key.
    """
    fixed_dict = {}
    for key_sample, value_sample in metadata_dict.items():
        fixed_dict[key_sample] = value_sample
        if not fixed_dict[key_sample].get("sample_name"):
            fixed_dict[key_sample]["sample_name"] = value_sample.get(
                "Sample_title", key_sample
            )
        fixed_dict[key_sample]["sample_name"] = _sanitize_name(
            fixed_dict[key_sample]["sample_name"]
        )
    return _standardize_colnames(fixed_dict)


def _patched_process_sra_meta(self, srp_list_result=None, gsm_enter_dict=None, gsm_metadata=None):
    """Drop-in for Geofetcher._process_sra_meta.

    Upstream crashes with KeyError when a sample lacks 'Sample_title'.
    Falls back to the SRX experiment ID as the sample name.
    """
    gsm_multi_table = {}
    runs = []
    for line in srp_list_result:
        experiment = line["Experiment"]
        run_name = line["Run"]
        if experiment not in gsm_metadata:
            continue

        sample_name = None
        try:
            sample_name = gsm_enter_dict[gsm_metadata[experiment]["gsm_id"]]
        except KeyError:
            pass

        if not sample_name or sample_name == "":
            sample_name = _sanitize_name(
                gsm_metadata[experiment].get("Sample_title", experiment)
            )

        _update_columns(
            gsm_metadata,
            experiment,
            sample_name=sample_name,
            read_type=line["LibraryLayout"],
        )

        if gsm_metadata[experiment].get("SRR") is not None:
            if (
                isinstance(gsm_metadata[experiment]["SRR"], str)
                and experiment not in gsm_multi_table
            ):
                gsm_multi_table[experiment] = []
                gsm_multi_table[experiment].append(
                    [sample_name, experiment, gsm_metadata[experiment]["SRR"]]
                )
                gsm_multi_table[experiment].append(
                    [sample_name, experiment, run_name]
                )
            else:
                gsm_multi_table[experiment].append(
                    [sample_name, experiment, run_name]
                )

            if self.split_experiments:
                rep_number = len(gsm_multi_table[experiment])
                new_SRX = experiment + "_" + str(rep_number)
                gsm_metadata[new_SRX] = copy.copy(gsm_metadata[experiment])
                gsm_metadata[new_SRX]["sample_name"] += "_" + str(rep_number)
                gsm_metadata[new_SRX]["SRR"] = run_name
            else:
                gsm_metadata[experiment]["SRR"] = "multi"
        else:
            gsm_metadata[experiment]["SRR"] = run_name
        runs.append(run_name)

    return gsm_multi_table, gsm_metadata, runs


Geofetcher._check_sample_name_standard = staticmethod(
    _patched_check_sample_name_standard
)
Geofetcher._process_sra_meta = _patched_process_sra_meta


def combine_metadata_frames(metadata_frames: Sequence[pd.DataFrame]) -> pd.DataFrame:
    prepared: List[pd.DataFrame] = []
    for idx, frame in enumerate(metadata_frames, start=1):
        df = frame.copy()
        df.insert(0, "geo_part", idx)
        prepared.append(df)
    if not prepared:
        return pd.DataFrame()
    return pd.concat(prepared, ignore_index=True, sort=False)


def extract_geo_metadata(geo_accession: str) -> List[pd.DataFrame]:
    gf = Geofetcher(just_metadata=True)
    try:
        projects = gf.get_projects(geo_accession)
    except Exception:
        # geofetch internal errors (e.g. malformed SOFT files) — return empty
        # so the caller falls through to the SRP/GEO-FTP fallback path.
        return []
    all_data = []
    for project in projects:
        sample_data = [sample.to_dict() for sample in projects[project].samples]
        all_data.append(pd.DataFrame(sample_data))
    return all_data


def export_geo_metadata(geo_accession: str, outdir: str = ".") -> List[Path]:
    metadata_dfs = extract_geo_metadata(geo_accession)
    outdir_path = Path(outdir)
    outdir_path.mkdir(parents=True, exist_ok=True)
    paths = []
    for i, df in enumerate(metadata_dfs, start=1):
        path = outdir_path / f"{geo_accession}_part{i}.csv"
        df.to_csv(path, index=False)
        paths.append(path)
    return paths


def _parse_geo_contributor(raw: str) -> str:
    """Parse GEO SOFT contributor 'First,Middle,Last' → 'First Middle Last'.

    GEO writes ``!Series_contributor = Iman,,Osman`` (empty middle) or
    ``Lai,M,Wu`` (middle initial); empty parts are dropped.
    """
    return " ".join(p.strip() for p in raw.split(",") if p.strip())


def _fetch_pubmed_metadata(pmid: str, timeout: int = 30) -> tuple:
    """Return (formatted_citation, doi) for a PubMed ID. Either string may be empty."""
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
        doi = next(
            (e.get("value", "") for e in doc.get("articleids", []) if e.get("idtype") == "doi"),
            "",
        )
        doi_str = f" doi: {doi}" if doi else ""
        citation = f"{first_author}{et_al} ({year}). {title}. {source}. {loc}.{doi_str}".strip()
        return citation, doi
    except Exception:
        return "", ""


def fetch_geo_series_metadata(geo_accession: str, timeout: int = 30) -> Dict[str, Any]:
    """Return series-level metadata from GEO SOFT + NCBI eutils + PubMed."""
    result: Dict[str, Any] = {}

    prjna_id = None
    try:
        soft = requests.get(
            "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi",
            params={"acc": geo_accession, "targ": "self", "form": "text", "view": "full"},
            timeout=timeout,
        )
        soft.raise_for_status()
        # GEO SOFT files are UTF-8; force the encoding so Greek/special chars
        # aren't mangled into Latin-1 artifacts (e.g. "Î±" instead of "α").
        soft_text = soft.content.decode("utf-8")
        contributors, pubmed_ids, series_keywords = [], [], []
        soft_title = ""
        soft_summary_parts: list = []
        soft_organisms: list = []
        soft_sample_ids: set = set()
        srp_re = re.compile(r"\b(SRP\d+|ERP\d+|DRP\d+)\b", re.IGNORECASE)
        prjna_re = re.compile(r"\b(PRJNA\d+)\b", re.IGNORECASE)
        for line in soft_text.splitlines():
            if line.startswith("!Series_title = ") and not soft_title:
                soft_title = line.split(" = ", 1)[1].strip()
            elif line.startswith("!Series_summary = "):
                soft_summary_parts.append(line.split(" = ", 1)[1].strip())
            elif line.startswith("!Series_platform_organism = "):
                org = line.split(" = ", 1)[1].strip()
                if org and org not in soft_organisms:
                    soft_organisms.append(org)
            elif line.startswith("!Series_sample_id = "):
                soft_sample_ids.add(line.split(" = ", 1)[1].strip())
            elif line.startswith("!Series_contributor = "):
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
            elif line.startswith("!Series_keywords = "):
                kw = line.split(" = ", 1)[1].strip()
                if kw:
                    series_keywords.append(kw)
            elif line.startswith("!Series_relation = ") and "srp" not in result:
                val = line.split(" = ", 1)[1].strip()
                m = srp_re.search(val)
                if m:
                    result["srp"] = m.group(1).upper()
                elif prjna_id is None:
                    m = prjna_re.search(val)
                    if m:
                        prjna_id = m.group(1).upper()
        if soft_title:
            result["soft_title"] = soft_title
        if soft_summary_parts:
            result["soft_summary"] = " ".join(soft_summary_parts)
        if soft_organisms:
            result["platform_organisms"] = soft_organisms
        if soft_sample_ids:
            result["soft_nsamples"] = len(soft_sample_ids)
        if contributors:
            result["contributors"] = contributors
        if pubmed_ids:
            result["pubmed_ids"] = pubmed_ids
        if series_keywords:
            result["keywords"] = series_keywords
    except Exception:
        pass

    # If no SRP found directly, try converting a BioProject PRJNA ID via ENA
    if "srp" not in result and prjna_id:
        try:
            ena_r = requests.get(
                "https://www.ebi.ac.uk/ena/portal/api/search",
                params={
                    "query": f"study_accession={prjna_id}",
                    "result": "study",
                    "fields": "secondary_study_accession",
                    "format": "json",
                },
                timeout=timeout,
            )
            ena_data = ena_r.json()
            if ena_data:
                srp = ena_data[0].get("secondary_study_accession", "")
                if srp and re.match(r"^(SRP|ERP|DRP)\d+$", srp, re.IGNORECASE):
                    result["srp"] = srp.upper()
        except Exception:
            pass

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

    # Fall back to SOFT-parsed fields when GDS eutils returned nothing.
    # Some accessions are never indexed in GDS, so the SOFT file is the only
    # reliable source for title, summary, species, and sample count.
    if not result.get("title") and result.get("soft_title"):
        result["title"] = result["soft_title"]
    if not result.get("summary") and result.get("soft_summary"):
        raw_summary = result["soft_summary"]
        # Synapse annotation values are capped at 1000 chars.
        result["summary"] = raw_summary[:997] + "..." if len(raw_summary) > 1000 else raw_summary
    if not result.get("nsamples") and result.get("soft_nsamples"):
        result["nsamples"] = result["soft_nsamples"]
    result.pop("soft_title", None)
    result.pop("soft_summary", None)
    result.pop("soft_nsamples", None)

    for pmid in result.get("pubmed_ids", []):
        citation, doi = _fetch_pubmed_metadata(pmid, timeout=timeout)
        if citation:
            result.setdefault("citations", []).append(citation)
        if doi and "doi" not in result:
            result["doi"] = doi  # first DOI found wins

    return result
