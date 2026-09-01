from __future__ import annotations

import re
from typing import Dict, List, Optional, Tuple
from urllib.parse import urlparse, parse_qs, unquote

import requests

_GEO_SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

_SUPPL_NONE_RE = re.compile(r"^none$", re.IGNORECASE)

# filename extension → (fileFormat, dataSubtype)
# Longest-match wins; checked case-insensitively.
_EXT_MAP: Dict[str, Tuple[str, str]] = {
    # Raw sequencing reads
    "fastq.gz": ("fastq", "raw"),
    "fq.gz": ("fastq", "raw"),
    "fastq": ("fastq", "raw"),
    "fq": ("fastq", "raw"),
    # Reference/assembly sequences (raw in the sense of unprocessed sequence)
    "fasta.gz": ("fasta", "raw"),
    "fa.gz": ("fasta", "raw"),
    "fasta": ("fasta", "raw"),
    "fa": ("fasta", "raw"),
    # Alignments — BAM/CRAM are processed (aligned reads, not raw FASTQ)
    "bam": ("bam", "processed"),
    "bam.bai": ("bai", "processed"),
    "bai": ("bai", "processed"),
    "cram": ("cram", "processed"),
    "cram.crai": ("crai", "processed"),
    "crai": ("crai", "processed"),
    # Variant calls — processed
    "vcf.gz": ("vcf", "processed"),
    "vcf": ("vcf", "processed"),
    "maf": ("maf", "processed"),
    "maf.gz": ("maf", "processed"),
    # Copy number / segmentation — processed
    "seg": ("seg", "processed"),
    "seg.gz": ("seg", "processed"),
    # Genome annotation / interval files — processed
    "gff3.gz": ("gff3", "processed"),
    "gff3": ("gff3", "processed"),
    "gff.gz": ("gff", "processed"),
    "gff": ("gff", "processed"),
    "gtf.gz": ("gtf", "processed"),
    "gtf": ("gtf", "processed"),
    "bed.gz": ("bed", "processed"),
    "bed": ("bed", "processed"),
    # Signal tracks — processed
    "bigwig": ("bigWig", "processed"),
    "bw": ("bigWig", "processed"),
    "bedgraph.gz": ("bedGraph", "processed"),
    "bedgraph": ("bedGraph", "processed"),
    # Single-cell / matrix formats — processed
    "h5ad": ("h5ad", "processed"),
    "loom": ("loom", "processed"),
    "h5": ("h5", "processed"),
    "rds.gz": ("RDS", "processed"),
    "rds": ("RDS", "processed"),
    "mtx.gz": ("mtx", "processed"),
    "mtx": ("mtx", "processed"),
    # Tabular / expression matrices — processed
    "gct.gz": ("gct", "processed"),
    "gct": ("gct", "processed"),
    "tar.gz": ("tar", "processed"),
    "tar": ("tar", "processed"),
    "txt.gz": ("txt", "processed"),
    "txt": ("txt", "processed"),
    "csv.gz": ("csv", "processed"),
    "csv": ("csv", "processed"),
    "tsv.gz": ("tsv", "processed"),
    "tsv": ("tsv", "processed"),
    "xlsx": ("xlsx", "processed"),
    "xls.gz": ("xlsx", "processed"),
    "xls": ("xlsx", "processed"),
    # Microarray — processed (CEL is raw intensity, but dataSubtype "raw" is
    # reserved for sequencing reads in the MC2 schema)
    "cel.gz": ("cel", "processed"),
    "cel": ("cel", "processed"),
    "idat": ("idat", "processed"),
    # Generic compressed archive (ambiguous contents)
    "gz": ("gz", "processed"),
    "zip": ("zip", "processed"),
    # Documentation / metadata / images — not experimental data, but annotate
    # so they aren't left blank
    "xml.gz": ("xml", "processed"),
    "xml": ("xml", "processed"),
    "pdf": ("pdf", "processed"),
    "png": ("png", "processed"),
    "jpg": ("jpg", "processed"),
    "jpeg": ("jpeg", "processed"),
    "tif": ("tif", "processed"),
    "tiff": ("tiff", "processed"),
}

# Checked in descending length order so "fastq.gz" matches before "gz".
_EXT_MAP_SORTED: List[Tuple[str, Tuple[str, str]]] = sorted(
    _EXT_MAP.items(), key=lambda x: -len(x[0])
)

# If no ^SAMPLE line appears within this many bytes, the series section is too
# large (e.g. scRNA-seq datasets) and we give up on per-sample parsing.
_SOFT_SAMPLE_SCAN_BYTES = 2 * 1024 * 1024   # 2 MB

# Max total bytes to read once a sample section has started.
_SOFT_MAX_BYTES = 50 * 1024 * 1024  # 50 MB


def infer_geo_format(filename: str) -> Tuple[str, str]:
    """Return (fileFormat, dataSubtype) inferred from a filename extension."""
    lower = filename.lower()
    for ext, result in _EXT_MAP_SORTED:
        if lower.endswith("." + ext):
            return result
    return ("", "")


def fetch_geo_supplementary_rows(
    geo_accession: str, timeout: int = 60
) -> List[dict]:
    """Return download-row dicts for GEO FTP supplementary files.

    Prefers per-sample supplementary files.  Tries three strategies in order:

    1. Stream the full SOFT (fast for small/medium series).  Bails after
       _SOFT_SAMPLE_SCAN_BYTES if no ^SAMPLE line appears — indicates a very
       large series section that would take too long to stream.
    2. Per-GSM fallback: fetch the series-only SOFT to get the GSM list, then
       fetch each sample's individual SOFT.  Used when strategy 1 bails early.
    3. Series-level fallback: return files listed in !Series_supplementary_file
       (e.g. a RAW.tar).  Used only when neither sample strategy yields rows.

    Returned rows are compatible with write_download_links_csv() and
    create_link_entities_parallel(); source_type is set to "geo_ftp".
    """
    sample_rows = _parse_sample_suppl(geo_accession, timeout)
    if sample_rows:
        return sample_rows
    gsm_rows = _parse_sample_suppl_via_gsm_list(geo_accession, timeout)
    if gsm_rows:
        return gsm_rows
    return _parse_series_suppl(geo_accession, timeout)


# Max number of GSMs to fetch individually to avoid unbounded API usage
# on extremely large studies (e.g. atlas-scale single-cell datasets).
_MAX_GSM_INDIVIDUAL_FETCH = 500


def _parse_sample_suppl_via_gsm_list(geo_accession: str, timeout: int) -> List[dict]:
    """Fetch per-sample supplementary files by querying each GSM SOFT separately.

    Used as a fallback when the full-SOFT stream bails early because the series
    section exceeds _SOFT_SAMPLE_SCAN_BYTES before the first ^SAMPLE line.
    """
    try:
        resp = requests.get(
            _GEO_SOFT_URL,
            params={"acc": geo_accession, "targ": "self", "form": "text", "view": "full"},
            timeout=timeout,
        )
        resp.raise_for_status()
        gsm_ids = [
            line.split("=", 1)[1].strip()
            for line in resp.text.splitlines()
            if line.startswith("!Series_sample_id")
        ]
    except Exception:
        return []

    if not gsm_ids:
        return []

    gsm_ids = gsm_ids[:_MAX_GSM_INDIVIDUAL_FETCH]

    rows: List[dict] = []
    for gsm in gsm_ids:
        try:
            gsm_resp = requests.get(
                _GEO_SOFT_URL,
                params={"acc": gsm, "targ": "self", "form": "text", "view": "full"},
                timeout=timeout,
            )
            gsm_resp.raise_for_status()
            for line in gsm_resp.text.splitlines():
                if not line.startswith("!Sample_supplementary_file"):
                    continue
                url = line.split("=", 1)[1].strip()
                row = _url_to_row(url, sample_id=gsm)
                if row:
                    rows.append(row)
        except Exception:
            continue

    return rows


def _parse_sample_suppl(geo_accession: str, timeout: int) -> List[dict]:
    """Parse !Sample_supplementary_file lines from the full GEO SOFT.

    Bails early if no ^SAMPLE line appears in the first _SOFT_SAMPLE_SCAN_BYTES
    (indicates a huge series section, e.g. scRNA-seq) to avoid wasting time.
    """
    try:
        resp = requests.get(
            _GEO_SOFT_URL,
            params={"acc": geo_accession, "targ": "all", "form": "text", "view": "full"},
            timeout=timeout,
            stream=True,
        )
        resp.raise_for_status()
    except Exception:
        return []

    rows: List[dict] = []
    current_gsm = ""
    bytes_read = 0
    found_sample_section = False

    try:
        for raw_line in resp.iter_lines(decode_unicode=True):
            if isinstance(raw_line, bytes):
                line = raw_line.decode("utf-8", errors="replace")
            else:
                line = raw_line
            bytes_read += len(line) + 2  # +2 for \r\n
            line = line.strip()

            if line.startswith("^SAMPLE = "):
                found_sample_section = True
                current_gsm = line.split(" = ", 1)[1].strip()
            elif line.startswith("!Sample_supplementary_file = "):
                url = line.split(" = ", 1)[1].strip()
                row = _url_to_row(url, sample_id=current_gsm)
                if row:
                    rows.append(row)

            if not found_sample_section and bytes_read > _SOFT_SAMPLE_SCAN_BYTES:
                break  # Series section too large; fall back to series-level parsing
            if found_sample_section and bytes_read > _SOFT_MAX_BYTES:
                break
    except Exception:
        pass
    finally:
        resp.close()

    return rows


def _parse_series_suppl(geo_accession: str, timeout: int) -> List[dict]:
    """Parse !Series_supplementary_file lines from series-only SOFT."""
    try:
        resp = requests.get(
            _GEO_SOFT_URL,
            params={"acc": geo_accession, "targ": "self", "form": "text", "view": "full"},
            timeout=timeout,
        )
        resp.raise_for_status()
    except Exception:
        return []

    rows: List[dict] = []
    for line in resp.text.splitlines():
        if not line.startswith("!Series_supplementary_file = "):
            continue
        url = line.split(" = ", 1)[1].strip()
        row = _url_to_row(url, sample_id=geo_accession)
        if row:
            rows.append(row)
    return rows


def _url_to_row(url: str, sample_id: str) -> Optional[dict]:
    """Build a download-row dict from a GEO FTP URL, or None if invalid."""
    if not url or _SUPPL_NONE_RE.match(url):
        return None
    parsed = urlparse(url)
    qs = parse_qs(parsed.query)
    # GEO per-file HTTPS download links encode the filename in ?file=...
    filename = unquote(qs["file"][0]) if "file" in qs else parsed.path.split("/")[-1]
    if not filename:
        return None
    fmt, subtype = infer_geo_format(filename)
    return {
        "sample_id": sample_id,
        "name": filename,
        "source_type": "geo_ftp",
        "source_value": url,
        "link": url,
        "md5": "",
        "file_size": "",
        "fileFormat": fmt,
        "dataSubtype": subtype,
        # ENA fields left empty — filled by caller from series_meta where possible
        "species": "",
        "assay": "",
        "sex": "",
        "run_type": "",
        "platform": "",
        "read_count": "",
        "base_count": "",
        "run_accession": "",
        "experiment_accession": "",
        "ena_sample_accession": "",
        "biosample_accession": "",
        "tissue": "",
        "cell_line": "",
        "cell_type": "",
        "cell_subtype": "",
        "disease": "",
        "treatment": "",
        "age": "",
        "developmental_stage": "",
        "biomaterial_provider": "",
        "genotype": "",
        "strain": "",
        "source_name": "",
        "passage_number": "",
        "library_selection": "",
        "library_source": "",
        "sample_title": "",
        "tumor_type": "",
        "organ": "",
    }
