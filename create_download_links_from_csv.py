#!/usr/bin/env python3
"""
create_download_links_from_csv.py

Build a download-link CSV from an input CSV containing one of the following:
- GSM accessions
- SRR/ERR/DRR run accessions
- direct FASTQ/HTTP/FTP URLs

Output CSV columns:
  sample_id, source_type, source_value, run_accession, link

Primary use cases:
- standalone use on a one-column CSV of GSMs
- use inside geo_to_synapse_dataset_workflow.py after GEO metadata extraction
"""

from __future__ import annotations

import argparse
import csv
import random
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

GEO_SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
ENA_FILEREPORT_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"

GSM_RE = re.compile(r"^GSM\d+$", re.IGNORECASE)
RUN_RE = re.compile(r"^(?:SRR|ERR|DRR)\d+$", re.IGNORECASE)
EXPERIMENT_RE = re.compile(r"^(?:SRX|ERX|DRX)\d+$", re.IGNORECASE)
SRR_IN_TEXT_RE = re.compile(r"\b(?:SRR|ERR|DRR)\d+\b", re.IGNORECASE)
SRX_IN_TEXT_RE = re.compile(r"\b(?:SRX|ERX|DRX)\d+\b", re.IGNORECASE)
HTTP_RE = re.compile(r"^(?:https?|ftp)://", re.IGNORECASE)
FASTQ_EXT_RE = re.compile(r"\.(?:fastq|fq)(?:\.gz|\.bz2|\.xz)?(?:\?.*)?$", re.IGNORECASE)

ZERO_WIDTH = "\u200b\u200c\u200d\ufeff"


def clean_cell(s: str) -> str:
    if s is None:
        return ""
    s = str(s)
    for ch in ZERO_WIDTH:
        s = s.replace(ch, "")
    s = s.replace("\xa0", " ").strip().strip('"').strip("'")
    return s


def normalize_accession(s: str) -> str:
    s = clean_cell(s).upper()
    for prefix in ("GSM", "SRR", "ERR", "DRR", "SRX", "ERX", "DRX"):
        if s.endswith(".0") and s.startswith(prefix) and s[len(prefix):-2].isdigit():
            return s[:-2]
    return s


def dedupe_preserve_order(items: Iterable[str]) -> List[str]:
    seen = set()
    out = []
    for x in items:
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out


def make_session() -> requests.Session:
    session = requests.Session()
    retry = Retry(
        total=5,
        backoff_factor=0.6,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET"]),
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry, pool_connections=50, pool_maxsize=50)
    session.mount("http://", adapter)
    session.mount("https://", adapter)
    session.headers.update({"User-Agent": "geo-synapse-link-builder/2.0"})
    return session


def fetch_gsm_soft(session: requests.Session, gsm: str, timeout: int = 30) -> str:
    params = {"acc": gsm, "targ": "self", "form": "text", "view": "full"}
    r = session.get(GEO_SOFT_URL, params=params, timeout=timeout)
    r.raise_for_status()
    txt = r.text
    if "^SAMPLE" not in txt and "GEO accession" not in txt:
        raise RuntimeError(f"Unexpected GEO response for {gsm} (not SOFT?)")
    return txt


def extract_sra_accessions_from_soft(soft_text: str) -> Tuple[Set[str], Set[str]]:
    srrs = {m.upper() for m in SRR_IN_TEXT_RE.findall(soft_text)}
    srxs = {m.upper() for m in SRX_IN_TEXT_RE.findall(soft_text)}
    return srrs, srxs


def ena_filereport(session: requests.Session, accession: str, fields: Sequence[str], timeout: int = 30) -> List[Dict[str, str]]:
    params = {
        "accession": accession,
        "result": "read_run",
        "fields": ",".join(fields),
        "format": "tsv",
        "limit": "0",
    }
    r = session.get(ENA_FILEREPORT_URL, params=params, timeout=timeout)
    r.raise_for_status()
    lines = [ln for ln in r.text.splitlines() if ln.strip()]
    if not lines:
        return []
    header = lines[0].split("\t")
    rows: List[Dict[str, str]] = []
    for ln in lines[1:]:
        parts = ln.split("\t")
        rows.append({header[i]: (parts[i] if i < len(parts) else "") for i in range(len(header))})
    return rows


def normalize_url(url: str) -> str:
    url = clean_cell(url)
    if url.startswith("ftp://"):
        return "https://" + url[len("ftp://"):]
    if url.startswith("http://"):
        return "https://" + url[len("http://"):]
    return url


def fastq_https_links_from_fastq_ftp(fastq_ftp_field: str) -> List[str]:
    if not fastq_ftp_field:
        return []
    out: List[str] = []
    for item in fastq_ftp_field.split(";"):
        item = clean_cell(item)
        if not item:
            continue
        out.append(normalize_url(item if HTTP_RE.match(item) else f"https://{item}"))
    return out


def experiment_to_flat_links(session: requests.Session, experiment: str, timeout: int = 30) -> List[Tuple[str, str]]:
    mapping: Dict[str, List[str]] = {}
    rows = ena_filereport(session, experiment, fields=["run_accession", "fastq_ftp"], timeout=timeout)
    for row in rows:
        run = normalize_accession(row.get("run_accession", ""))
        if not run:
            continue
        links = fastq_https_links_from_fastq_ftp(row.get("fastq_ftp", ""))
        if links:
            mapping.setdefault(run, []).extend(links)
    flat: List[Tuple[str, str]] = []
    for run in sorted(mapping.keys()):
        seen = set()
        for lk in mapping[run]:
            if lk not in seen:
                seen.add(lk)
                flat.append((run, lk))
    return flat


def run_to_flat_links(session: requests.Session, run: str, timeout: int = 30) -> List[Tuple[str, str]]:
    rows = ena_filereport(session, run, fields=["run_accession", "fastq_ftp"], timeout=timeout)
    flat: List[Tuple[str, str]] = []
    seen = set()
    for row in rows:
        run_accession = normalize_accession(row.get("run_accession", run)) or run
        for lk in fastq_https_links_from_fastq_ftp(row.get("fastq_ftp", "")):
            key = (run_accession, lk)
            if key not in seen:
                seen.add(key)
                flat.append(key)
    return flat


def gsm_to_flat_links(session: requests.Session, gsm: str, timeout: int = 30, polite_jitter: Tuple[float, float] = (0.0, 0.15)) -> List[Tuple[str, str]]:
    if polite_jitter[1] > 0:
        time.sleep(random.uniform(polite_jitter[0], polite_jitter[1]))
    soft = fetch_gsm_soft(session, gsm, timeout=timeout)
    srrs, srxs = extract_sra_accessions_from_soft(soft)
    mapping: Dict[str, List[str]] = {}
    for srr in sorted(srrs):
        for run, link in run_to_flat_links(session, srr, timeout=timeout):
            mapping.setdefault(run, []).append(link)
    for srx in sorted(srxs):
        for run, link in experiment_to_flat_links(session, srx, timeout=timeout):
            mapping.setdefault(run, []).append(link)
    flat: List[Tuple[str, str]] = []
    for run in sorted(mapping.keys()):
        seen = set()
        for lk in mapping[run]:
            if lk not in seen:
                seen.add(lk)
                flat.append((run, lk))
    return flat


def classify_value(value: str) -> Optional[str]:
    v = normalize_accession(value)
    if not v:
        return None
    if GSM_RE.fullmatch(v):
        return "gsm"
    if RUN_RE.fullmatch(v):
        return "run"
    if EXPERIMENT_RE.fullmatch(v):
        return "experiment"
    if HTTP_RE.match(v) and FASTQ_EXT_RE.search(v):
        return "fastq_url"
    return None


def detect_accession_column(headers: Sequence[str], rows: Sequence[dict]) -> Optional[Tuple[str, str]]:
    preferred = [
        "gsm", "sample_id", "sample", "geo_accession", "sample_geo_accession", "run_accession",
        "srr", "fastq", "fastq_url", "download_link", "link", "url"
    ]
    lower_to_actual = {str(h).strip().lower(): h for h in headers if h}

    def score_column(col: str) -> Tuple[float, Optional[str]]:
        counts = {"gsm": 0, "run": 0, "experiment": 0, "fastq_url": 0}
        nonempty = 0
        for row in rows:
            val = clean_cell(row.get(col, ""))
            if not val:
                continue
            nonempty += 1
            kind = classify_value(val)
            if kind:
                counts[kind] += 1
        if nonempty == 0:
            return 0.0, None
        best_kind = max(counts, key=counts.get)
        return counts[best_kind] / nonempty, best_kind if counts[best_kind] else None

    for pref in preferred:
        if pref in lower_to_actual:
            actual = lower_to_actual[pref]
            score, kind = score_column(actual)
            if score >= 0.5 and kind:
                return actual, kind

    best: Optional[Tuple[str, str]] = None
    best_score = 0.0
    for col in headers:
        score, kind = score_column(col)
        if score > best_score and kind:
            best_score = score
            best = (col, kind)
    return best if best and best_score >= 0.5 else None


def read_source_rows(path: str, source_column: Optional[str] = None) -> List[dict]:
    with open(path, newline="", encoding="utf-8-sig") as f:
        sample = f.read(4096)
        f.seek(0)
        first_line = sample.splitlines()[0].strip() if sample.splitlines() else ""
        if source_column is None and classify_value(first_line):
            out = []
            reader = csv.reader(f)
            for i, row in enumerate(reader, start=1):
                if not row:
                    continue
                raw = clean_cell(row[0])
                if not raw:
                    continue
                kind = classify_value(raw)
                if not kind:
                    raise ValueError(f"Unsupported accession/URL on line {i}: {raw!r}")
                out.append({"sample_id": normalize_accession(raw), "source_type": kind, "source_value": raw})
            return out

        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise ValueError("Input CSV appears to have no header row")
        field_map = {h.strip().lower(): h for h in reader.fieldnames if h}
        actual_col = None
        detected_kind = None
        buffered_rows = list(reader)
        if source_column:
            key = source_column.strip().lower()
            if key not in field_map:
                raise ValueError(f"Missing source column {source_column!r}. Found headers: {reader.fieldnames}")
            actual_col = field_map[key]
        else:
            detected = detect_accession_column(reader.fieldnames, buffered_rows)
            if not detected:
                raise ValueError(
                    "Could not detect a GSM, SRR/ERR/DRR, SRX/ERX/DRX, or FASTQ URL column in the input CSV."
                )
            actual_col, detected_kind = detected

        out = []
        for line_no, row in enumerate(buffered_rows, start=2):
            raw = clean_cell(row.get(actual_col, ""))
            if not raw:
                continue
            kind = detected_kind or classify_value(raw)
            if not kind:
                raise ValueError(f"Unsupported accession/URL on line {line_no}: {raw!r}")
            sample_id = normalize_accession(raw) if kind != "fastq_url" else raw
            out.append({"sample_id": sample_id, "source_type": kind, "source_value": raw})
        return out


def source_to_flat_links(session: requests.Session, row: dict, timeout: int) -> List[Tuple[str, str]]:
    kind = row["source_type"]
    value = row["source_value"]
    normalized = normalize_accession(value)
    if kind == "gsm":
        return gsm_to_flat_links(session, normalized, timeout=timeout)
    if kind == "run":
        return run_to_flat_links(session, normalized, timeout=timeout)
    if kind == "experiment":
        return experiment_to_flat_links(session, normalized, timeout=timeout)
    if kind == "fastq_url":
        return [("", normalize_url(value))]
    raise ValueError(f"Unsupported source_type: {kind}")


def build_rows(source_rows: Sequence[dict], workers: int, timeout: int) -> Tuple[List[dict], List[Tuple[str, str]]]:
    per_source: Dict[Tuple[str, str], List[Tuple[str, str]]] = {}
    failures: List[Tuple[str, str]] = []
    with make_session() as session:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            fut_map = {
                ex.submit(source_to_flat_links, session, row, timeout): (row["sample_id"], row["source_value"])
                for row in source_rows
            }
            row_by_key = {(row["sample_id"], row["source_value"]): row for row in source_rows}
            for fut in as_completed(fut_map):
                key = fut_map[fut]
                try:
                    per_source[key] = fut.result()
                except Exception as e:
                    failures.append((key[0], str(e)))

    out: List[dict] = []
    for row in source_rows:
        key = (row["sample_id"], row["source_value"])
        flat = per_source.get(key, [])
        if not flat:
            continue
        if len(flat) == 1:
            run_accession, link = flat[0]
            out.append({
                "sample_id": row["sample_id"],
                "source_type": row["source_type"],
                "source_value": row["source_value"],
                "run_accession": run_accession,
                "link": link,
            })
        else:
            for i, (run_accession, link) in enumerate(flat, start=1):
                out.append({
                    "sample_id": f"{row['sample_id']}_{i}",
                    "source_type": row["source_type"],
                    "source_value": row["source_value"],
                    "run_accession": run_accession,
                    "link": link,
                })
    return out, failures


def main() -> int:
    ap = argparse.ArgumentParser(description="Build download links from GSM/SRR/experiment/FASTQ URL input.")
    ap.add_argument("--input", required=True, help="Input CSV path")
    ap.add_argument("--out", default="download_links.csv", help="Output CSV path")
    ap.add_argument("--source-column", help="Optional explicit column to use from the input CSV")
    ap.add_argument("--timeout", type=int, default=30, help="HTTP timeout seconds per request")
    ap.add_argument("--workers", type=int, default=12, help="Concurrent workers")
    args = ap.parse_args()

    try:
        source_rows = read_source_rows(args.input, source_column=args.source_column)
    except Exception as e:
        print(f"Error reading input CSV: {e}", file=sys.stderr)
        return 2

    if not source_rows:
        print("No supported accessions or URLs found in input.", file=sys.stderr)
        return 2

    rows, failures = build_rows(source_rows, workers=args.workers, timeout=args.timeout)
    if not rows:
        print("No download links found for any input rows.", file=sys.stderr)
        return 3

    with open(args.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["sample_id", "source_type", "source_value", "run_accession", "link"])
        w.writeheader()
        w.writerows(rows)

    print(f"Wrote {len(rows)} rows to {args.out}")
    if failures:
        print(f"Failed inputs: {len(failures)}", file=sys.stderr)
        for sample_id, err in failures[:20]:
            print(f"[FAIL] {sample_id}: {err}", file=sys.stderr)
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
