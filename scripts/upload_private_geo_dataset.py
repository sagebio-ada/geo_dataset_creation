"""upload_private_geo_dataset.py

Upload files from a private GEO dataset to Synapse, create a Dataset entity,
and apply the same annotations as the standard geo-dataset-creation pipeline.

Two modes are supported:

  --download   Stream files from GEO one at a time: download, verify, upload to
               Synapse, delete.  Peak disk use = largest single file.  GEO
               reviewer downloads are behind a reCAPTCHA, so this needs the
               Cookie (and User-Agent) header from a browser session that
               solved it: DevTools > Network > download a file > Copy as cURL,
               then save those lines as "Cookie: ..." / "User-Agent: ..." in a
               file passed via --cookie-headers.  Re-running resumes: files
               already in Synapse at the right size are skipped.

  --local-dir  Upload from a directory of already-downloaded files.

Every file is checked before upload; GEO HTML error pages are rejected.

Usage
-----
  # Re-upload GSE274451 into its existing folder/dataset, one file at a time:
  python3 scripts/upload_private_geo_dataset.py \\
      --accession GSE274451 --download --cookie-headers ~/geo_headers.txt \\
      --project syn74568018 --folder syn78404761 --dataset syn78405056 \\
      --token <reviewer token>

  # Upload from pre-downloaded files:
  python3 scripts/upload_private_geo_dataset.py \\
      --accession GSE274451 --local-dir ~/Downloads/GSE274451 \\
      --project syn74568018 --token <reviewer token>

  # Add --dry-run to either to print the plan without writing to Synapse.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor, as_completed  # ThreadPoolExecutor used by synapse_ops

import requests
import synapseclient
from synapseclient import File, Folder
from synapseclient.models import Dataset

GEO_DOWNLOAD_URL = "https://www.ncbi.nlm.nih.gov/geo/download/"

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from geo_synapse.synapse_ops import apply_dataset_annotations, add_to_dataset_collection

ACCESSION = "GSE274451"
GEO_SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

# Donor ID embedded in GSE274451 sample titles ("Multiome ADL0001-TI" -> ADL0001).
DONOR_ID_REGEX = r"\b([A-Z]+\d+)(?=-)"  # ADL0001-TI, ADL0004-R-1, BR639-R


class InvalidDownloadError(RuntimeError):
    """A local file is a GEO HTML/error page rather than real data."""


def _validate_data_file(path: Path) -> None:
    """Raise InvalidDownloadError if *path* looks like an HTML page, not data.

    GEO's download endpoint answers bad or unauthorised requests with HTTP 200
    and a ~4 KB "Download data" HTML page, so the status code alone is not
    enough.  Every file we expect (gz, rds, xlsx, txt) is checked by sniffing
    its first bytes.
    """
    size = path.stat().st_size
    if size == 0:
        raise InvalidDownloadError(f"{path.name}: empty file")
    head = path.open("rb").read(512).lstrip().lower()
    if head.startswith((b"<?xml", b"<!doctype", b"<html")):
        raise InvalidDownloadError(
            f"{path.name}: is an HTML page ({size} bytes), not data — "
            "GEO likely rejected the request (reviewer downloads need a browser session)"
        )
    if path.name.endswith(".gz") and not head.startswith(b"\x1f\x8b"):
        raise InvalidDownloadError(f"{path.name}: not gzip data")
    if path.name.endswith(".xlsx") and not head.startswith(b"pk"):
        raise InvalidDownloadError(f"{path.name}: not an xlsx (zip) file")

# File-level annotations by filename pattern
_SERIES_FILE_ANNOTATIONS = {
    r"_atac_fragments\.tsv\.gz$": {
        "fileFormat": "tsv",
        "dataSubtype": "processed",
        "resourceType": "experimentalData",
        "assay": "snATAC-seq",
    },
    r"DESeq2.*ATAC.*\.txt\.gz$": {
        "fileFormat": "txt",
        "dataSubtype": "processed",
        "resourceType": "experimentalData",
        "assay": "snATAC-seq",
    },
    r"DESeq2.*RNA.*\.txt\.gz$": {
        "fileFormat": "txt",
        "dataSubtype": "processed",
        "resourceType": "experimentalData",
        "assay": "snRNA-seq",
    },
    r"_multiome_Seurat_object\.rds$": {
        "fileFormat": "RDS",
        "dataSubtype": "processed",
        "resourceType": "experimentalData",
        "assay": ["snRNA-seq", "snATAC-seq"],
    },
    r"_snATAC_Seurat_object\.rds$": {
        "fileFormat": "RDS",
        "dataSubtype": "processed",
        "resourceType": "experimentalData",
        "assay": "snATAC-seq",
    },
    r"_metadata_donor_sample\.xlsx$": {
        "fileFormat": "xlsx",
        "dataSubtype": "metadata",
        "resourceType": "experimentalData",
    },
    r"_readme\.txt$": {
        "fileFormat": "txt",
        "dataSubtype": "metadata",
        "resourceType": "experimentalData",
    },
    # Raw FASTQ files — assay inferred from filename conventions
    r"(?i)_rna_.*\.fastq\.gz$": {
        "fileFormat": "fastq",
        "dataSubtype": "raw",
        "resourceType": "experimentalData",
        "assay": "snRNA-seq",
    },
    r"(?i)_atac_.*\.fastq\.gz$": {
        "fileFormat": "fastq",
        "dataSubtype": "raw",
        "resourceType": "experimentalData",
        "assay": "snATAC-seq",
    },
    r"\.fastq\.gz$": {
        "fileFormat": "fastq",
        "dataSubtype": "raw",
        "resourceType": "experimentalData",
    },
}


def _file_annotations(filename: str, gsm_meta: dict | None = None) -> dict:
    """Return Synapse annotations for a file based on its name and GSM metadata."""
    ann: dict = {}
    for pattern, base_ann in _SERIES_FILE_ANNOTATIONS.items():
        if re.search(pattern, filename, re.IGNORECASE):
            ann.update(base_ann)
            break
    if not ann:
        ann = {"resourceType": "experimentalData", "dataSubtype": "processed"}

    if gsm_meta:
        if gsm_meta.get("tissue"):
            ann["tissue"] = gsm_meta["tissue"]
        if gsm_meta.get("disease"):
            ann["diagnosis"] = gsm_meta["disease"]
        if gsm_meta.get("age"):
            ann["age"] = gsm_meta["age"]
        if gsm_meta.get("sex"):
            ann["sex"] = gsm_meta["sex"]
        if gsm_meta.get("gsm"):
            ann["sample_id"] = gsm_meta["gsm"]
        # individualID is the donor, not the GSM sample.  Donor IDs appear in
        # the sample title (e.g. "Multiome ADL0001-TI" -> "ADL0001"); leave it
        # unset rather than guess when the pattern doesn't match.
        donor = re.search(DONOR_ID_REGEX, gsm_meta.get("sample_title", ""))
        if donor:
            ann["individualID"] = donor.group(1)
        if gsm_meta.get("endoscopic_status"):
            ann["endoscopicStatus"] = gsm_meta["endoscopic_status"]
        if gsm_meta.get("reported_ancestry"):
            ann["reportedAncestry"] = gsm_meta["reported_ancestry"]
        if gsm_meta.get("ethnicity"):
            ann["ethnicity"] = gsm_meta["ethnicity"]
        if gsm_meta.get("AILD"):
            ann["AILD"] = gsm_meta["AILD"]
        if gsm_meta.get("molecule"):
            ann["molecule"] = gsm_meta["molecule"]
        if gsm_meta.get("instrument_model"):
            ann["instrumentModel"] = gsm_meta["instrument_model"]
        if gsm_meta.get("library_layout"):
            ann["libraryLayout"] = gsm_meta["library_layout"]
        if gsm_meta.get("sample_title"):
            ann["sampleTitle"] = gsm_meta["sample_title"]

    return ann


def _fetch_soft_metadata(accession: str, token: str) -> dict:
    """Fetch series and sample metadata from GEO SOFT."""
    # Series metadata
    r = requests.get(GEO_SOFT_URL, params={
        "acc": accession, "targ": "self", "form": "text", "view": "full", "token": token
    }, timeout=30)
    r.raise_for_status()
    series_lines = r.text.splitlines()

    series_meta: dict = {}
    for line in series_lines:
        if line.startswith("!Series_title"):
            series_meta["title"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Series_summary"):
            series_meta["summary"] = series_meta.get("summary", "") + line.split("=", 1)[1].strip()
        elif line.startswith("!Series_overall_design"):
            series_meta["overall_design"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Series_contributor"):
            series_meta.setdefault("contributors", []).append(line.split("=", 1)[1].strip())
        elif line.startswith("!Series_platform_organism"):
            series_meta["species"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Series_supplementary_file"):
            ftp_path = line.split("=", 1)[1].strip()
            if ftp_path and ftp_path.upper() != "NONE":
                series_meta.setdefault("supplementary_files", []).append(ftp_path.rsplit("/", 1)[-1])

    # Sample metadata
    r2 = requests.get(GEO_SOFT_URL, params={
        "acc": accession, "targ": "gsm", "form": "text", "view": "full", "token": token
    }, timeout=60)
    r2.raise_for_status()

    gsm_meta: dict[str, dict] = {}
    current_gsm: dict = {}
    current_files: list[str] = []  # all files (processed + raw) for this GSM

    def _flush_gsm() -> None:
        """Key every collected file name to the current GSM metadata dict."""
        for f in current_files:
            gsm_meta[f.rsplit("/", 1)[-1]] = current_gsm.copy()

    for line in r2.text.splitlines():
        # Each sample block starts with "^SAMPLE = GSM…".  !Sample_title comes
        # *before* !Sample_geo_accession in SOFT, so starting a new record on
        # !Sample_geo_accession attached every title to the previous sample.
        if line.startswith("^SAMPLE"):
            if current_gsm:
                _flush_gsm()
            current_gsm = {"gsm": line.split("=", 1)[1].strip()}
            current_files = []
        elif line.startswith("!Sample_geo_accession"):
            current_gsm["gsm"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_title"):
            current_gsm["sample_title"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_supplementary_file"):
            raw = line.split("=", 1)[1].strip()
            if raw and raw.upper() != "NONE":
                current_files.append(raw)
                fname = raw.rsplit("/", 1)[-1]
                series_meta.setdefault("gsm_supplementary_files", []).append(fname)
                gsm_acc = current_gsm.get("gsm", "")
                if gsm_acc:
                    series_meta.setdefault("gsm_file_accessions", {})[fname] = gsm_acc
        elif line.startswith("!Sample_raw_file"):
            raw = line.split("=", 1)[1].strip()
            if raw and raw.upper() != "NONE":
                current_files.append(raw)
                fname = raw.rsplit("/", 1)[-1]
                series_meta.setdefault("gsm_raw_files", []).append(fname)
                gsm_acc = current_gsm.get("gsm", "")
                if gsm_acc:
                    series_meta.setdefault("gsm_file_accessions", {})[fname] = gsm_acc
        elif line.startswith("!Sample_characteristics_ch1"):
            val = line.split("=", 1)[1].strip()
            if val.startswith("tissue:"):
                current_gsm["tissue"] = val.split(":", 1)[1].strip()
            elif val.startswith("disease:"):
                current_gsm["disease"] = val.split(":", 1)[1].strip()
            elif val.startswith("age:"):
                current_gsm["age"] = val.split(":", 1)[1].strip().replace(" yo", "")
            elif val.lower().startswith("sex:"):
                current_gsm["sex"] = val.split(":", 1)[1].strip()
            elif val.startswith("endoscopic status:"):
                current_gsm["endoscopic_status"] = val.split(":", 1)[1].strip()
            elif val.startswith("reported ancestry:"):
                current_gsm["reported_ancestry"] = val.split(":", 1)[1].strip()
            elif val.startswith("ethnicity:"):
                current_gsm["ethnicity"] = val.split(":", 1)[1].strip()
            elif val.lower().startswith("aild:"):  # GEO writes "aild:" in lowercase
                current_gsm["AILD"] = val.split(":", 1)[1].strip()
            elif val.startswith("molecule:"):
                current_gsm["molecule"] = val.split(":", 1)[1].strip()
            elif val.startswith("instrument model:"):
                current_gsm["instrument_model"] = val.split(":", 1)[1].strip()
            elif val.startswith("single or paired-end:"):
                current_gsm["library_layout"] = val.split(":", 1)[1].strip()
            elif val.startswith("description:"):
                current_gsm["description"] = val.split(":", 1)[1].strip()
    # Flush last sample
    if current_gsm:
        _flush_gsm()

    return series_meta, gsm_meta


def _all_filenames(series_meta: dict) -> list[str]:
    """All series- and sample-level files listed in the SOFT metadata, deduplicated."""
    return list(dict.fromkeys(
        series_meta.get("supplementary_files", [])
        + series_meta.get("gsm_supplementary_files", [])
        + series_meta.get("gsm_raw_files", [])
    ))


def _load_headers(path: str) -> dict:
    """Read 'Name: value' lines (e.g. Cookie, User-Agent) from a file.

    GEO reviewer downloads are authorised by the browser session that solved
    the reCAPTCHA, not by the token, so the browser's Cookie header is needed.
    Get it from DevTools > Network > (download request) > Copy as cURL.
    """
    headers = {}
    for line in Path(path).expanduser().read_text().splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            headers[k.strip()] = v.strip()
    if "Cookie" not in headers:
        raise SystemExit(f"ERROR: no 'Cookie:' line in {path}")
    return headers


def _download_url(accession: str, fname: str, series_meta: dict) -> str:
    """GEO download URL for one file; sample files are addressed by their GSM."""
    acc = series_meta.get("gsm_file_accessions", {}).get(fname, accession)
    return GEO_DOWNLOAD_URL + "?" + urlencode({"acc": acc, "format": "file", "file": fname})


def _open_download(url: str, headers: dict) -> requests.Response:
    """Start a streaming GET and check the headers before any body is read.

    GEO answers HEAD requests with 502, and answers rejected requests with
    HTTP 200 + an HTML page, so we check Content-Type and Content-Length here.
    """
    r = requests.get(url, headers=headers, stream=True, timeout=(30, 120))
    ct = r.headers.get("Content-Type", "")
    if not r.ok or "html" in ct or not r.headers.get("Content-Length"):
        r.close()
        raise InvalidDownloadError(
            f"GEO returned HTTP {r.status_code} ({ct or 'no content type'}) — "
            "the browser session cookie has probably expired; re-copy it"
        )
    return r


def _save_download(r: requests.Response, dest: Path) -> int:
    """Write a response opened by _open_download to *dest* and verify it.

    GEO ignores HTTP Range requests for the data files (it returns the full
    file with 200), so a stalled transfer can't be resumed; the caller retries
    from scratch instead.
    """
    expected = int(r.headers["Content-Length"])
    written = 0
    with r, dest.open("wb") as fh:
        for chunk in r.iter_content(chunk_size=8 << 20):
            fh.write(chunk)
            written += len(chunk)
    if written != expected:
        raise InvalidDownloadError(f"{dest.name}: got {written} of {expected} bytes")
    _validate_data_file(dest)
    return written


def _upload_file(syn: synapseclient.Synapse, fpath: Path, folder_id: str, gsm_meta: dict) -> str:
    """Upload one file (a new version if the name already exists) with annotations."""
    fname = fpath.name
    file_ann = _file_annotations(fname, gsm_meta.get(fname))
    md5 = _compute_md5(fpath)
    file_ann["md5"] = md5
    f = File(path=str(fpath), parent=folder_id, name=fname)
    f.annotations = file_ann
    stored = syn.store(f)
    # The md5 annotation must describe the file Synapse actually holds.
    stored_md5 = (getattr(stored, "_file_handle", None) or {}).get("contentMd5")
    if stored_md5 and stored_md5 != md5:
        raise RuntimeError(
            f"stored file md5 {stored_md5} != local md5 {md5} "
            f"(entity {stored.id}; Synapse may have kept an older version)"
        )
    return stored.id


def _already_uploaded(syn: synapseclient.Synapse, entity_id: str | None, size: int) -> bool:
    """True if *entity_id* already holds a real (non-placeholder) file of *size* bytes."""
    if not entity_id:
        return False
    e = syn.get(entity_id, downloadFile=False)
    fh = getattr(e, "_file_handle", None) or {}
    md5_ann = e.annotations.get("md5")
    md5_ann = md5_ann[0] if isinstance(md5_ann, list) and md5_ann else md5_ann
    return int(fh.get("contentSize", -1)) == size and md5_ann == fh.get("contentMd5")


def _stream_geo_to_synapse(
    syn: synapseclient.Synapse,
    accession: str,
    series_meta: dict,
    gsm_meta: dict,
    headers: dict,
    work_dir: Path,
    folder_id: str,
) -> list[str]:
    """Download → validate → upload → delete, one file at a time.

    Peak local disk use is the largest single file.  Files whose Synapse
    entity already holds a file of the right size are skipped, so an
    interrupted run (e.g. expired cookie) can simply be re-run.
    """
    names = _all_filenames(series_meta)
    existing = {c["name"]: c["id"] for c in syn.getChildren(folder_id, includeTypes=["file"])}
    work_dir.mkdir(parents=True, exist_ok=True)
    uploaded: list[str] = []
    for i, fname in enumerate(names, 1):
        tag = f"[{i}/{len(names)}] {fname}"
        dest = work_dir / fname
        last_err: Exception | None = None
        for attempt in range(1, 6):
            try:
                url = _download_url(accession, fname, series_meta)
                r = _open_download(url, headers)
                size = int(r.headers["Content-Length"])
                if _already_uploaded(syn, existing.get(fname), size):
                    r.close()
                    print(f"  {tag}  already in Synapse ({existing[fname]}), skipping")
                    uploaded.append(existing[fname])
                    break
                print(f"  {tag}  downloading {size / 1e9:.2f} GB ...", flush=True)
                _save_download(r, dest)
                print(f"  {tag}  uploading ...", flush=True)
                syn_id = _upload_file(syn, dest, folder_id, gsm_meta)
                uploaded.append(syn_id)
                print(f"  {tag}  ✓ {syn_id}")
                break
            except (InvalidDownloadError, requests.RequestException) as e:
                last_err = e
                print(f"  {tag}  attempt {attempt} failed: {e}", file=sys.stderr)
            finally:
                dest.unlink(missing_ok=True)
        else:
            raise InvalidDownloadError(
                f"{fname}: giving up after 5 attempts ({last_err}).  "
                f"{len(uploaded)} file(s) done so far; re-run to resume."
            )
    return uploaded


def _compute_md5(path: Path) -> str:
    """Return the MD5 hex digest of a file."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _build_dataset_annotations(accession: str, series_meta: dict, gsm_meta: dict, project_id: str) -> dict:
    """Build dataset-level annotations matching the portal schema."""
    tissues = sorted({m.get("tissue", "") for m in gsm_meta.values() if m.get("tissue")})
    diseases = sorted({m.get("disease", "") for m in gsm_meta.values() if m.get("disease")})

    ann = {
        "title": series_meta.get("title", ""),
        "description": (series_meta.get("summary", "")[:497] + "...") if len(series_meta.get("summary", "")) > 500 else series_meta.get("summary", ""),
        "species": [series_meta.get("species", "Homo sapiens")],
        "creator": series_meta.get("contributors", []),
        "alternateName": [accession],
        "externalRepositoryUri": [f"geo:{accession}"],
        "conditionsOfAccess": "Controlled",
        "dataType": ["epigenomeProfiling", "expressionProfiling"],
        "measurementTechnique": ["snATAC-seq", "snRNA-seq"],
        "tissue": tissues,
        "diseaseFocus": diseases,
        "specimenCount": len(gsm_meta),
        "downloadType": "Synapse Hosted",
        "studyId": [project_id],
        "keywords":["IBD", "Crohn's disease", "Ulcerative colitis", "ATAC-seq", "multiome", "chromatin accessibility", "pediatric"],
    }
    return ann


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Upload a private GEO dataset to Synapse.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--accession", default="GSE274451")

    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--download", action="store_true",
                      help="Stream files from GEO one at a time (download, verify, "
                           "upload, delete).  Requires --cookie-headers.")
    mode.add_argument("--local-dir", metavar="DIR",
                      help="Upload from a pre-downloaded local directory.")

    parser.add_argument("--cookie-headers", metavar="FILE",
                        help="File of 'Name: value' header lines (at least Cookie, ideally "
                             "User-Agent) from a browser session that passed GEO's reCAPTCHA.")
    parser.add_argument("--download-dir", metavar="DIR",
                        help="Scratch dir for the one file in flight (default: temp dir).")
    parser.add_argument("--project", required=True, metavar="SYN_ID",
                        help="Synapse project to create the dataset in")
    parser.add_argument("--parent-folder", metavar="SYN_ID",
                        help="Where to create Datasets/<ACC>_multiome/ (default: project root)")
    parser.add_argument("--folder", metavar="SYN_ID",
                        help="Upload straight into this existing folder (overrides --parent-folder)")
    parser.add_argument("--dataset", metavar="SYN_ID",
                        help="Update this existing Dataset instead of creating a new one")
    parser.add_argument("--token", required=True,
                        help="GEO reviewer access token (used for SOFT metadata)")
    parser.add_argument("--collection", metavar="SYN_ID",
                        help="DatasetCollection synID to add the dataset to after upload")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    if args.download and not args.cookie_headers:
        parser.error("--download needs --cookie-headers: GEO reviewer downloads are "
                     "reCAPTCHA-gated, so a browser session cookie is required")

    print("Fetching GEO metadata...")
    series_meta, gsm_meta = _fetch_soft_metadata(args.accession, args.token)
    print(f"  Series: {series_meta.get('title', '(no title)')}")
    print(f"  Series supplementary files: {len(series_meta.get('supplementary_files', []))}")
    print(f"  Samples with metadata: {len({m['gsm'] for m in gsm_meta.values()})}")
    accession = args.accession.upper()

    files: list[Path] = []
    if args.local_dir:
        local_dir = Path(args.local_dir).expanduser()
        if not local_dir.is_dir():
            print(f"ERROR: {local_dir} is not a directory", file=sys.stderr)
            sys.exit(1)
        files = sorted(p for p in local_dir.iterdir() if p.is_file())
        if not files:
            print(f"ERROR: No files found in {local_dir}", file=sys.stderr)
            sys.exit(1)
        # Refuse to touch Synapse if any local file is an error page.
        bad = []
        for f in files:
            try:
                _validate_data_file(f)
            except InvalidDownloadError as e:
                bad.append(str(e))
        if bad:
            print(f"ERROR: {len(bad)} file(s) in {local_dir} are not valid data:", file=sys.stderr)
            for b in bad:
                print(f"  {b}", file=sys.stderr)
            sys.exit(1)
        print(f"\nFound {len(files)} file(s) in {local_dir} "
              f"({sum(f.stat().st_size for f in files) / 1e9:.1f} GB)")

    if args.dry_run:
        names = [f.name for f in files] if files else _all_filenames(series_meta)
        print(f"\n[dry-run] Would upload {len(names)} file(s) "
              f"{'one at a time from GEO' if args.download else ''} into "
              f"{args.folder or 'Datasets/' + accession + '_multiome/'}:")
        for n in names:
            ann = _file_annotations(n, gsm_meta.get(n))
            print(f"  {n}  individualID={ann.get('individualID')}  "
                  f"sampleTitle={ann.get('sampleTitle')}  tissue={ann.get('tissue')}")
        print(f"\n[dry-run] Would {'update Dataset ' + args.dataset if args.dataset else 'create a new Dataset'}"
              " and create a snapshot.  Dataset annotations:")
        for k, v in sorted(_build_dataset_annotations(accession, series_meta, gsm_meta, args.project).items()):
            print(f"  {k}: {v}")
        print("\n[dry-run] No changes written to Synapse.")
        return

    syn = synapseclient.login(silent=True)

    # Synapse public group principal ID
    PUBLIC_PRINCIPAL = 273949

    def _restrict_access(entity_id: str) -> None:
        """Remove public read from an entity (local ACL override)."""
        try:
            acl = syn.restGET(f"/entity/{entity_id}/acl")
            acl["resourceAccess"] = [
                ra for ra in acl.get("resourceAccess", [])
                if ra.get("principalId") != PUBLIC_PRINCIPAL
            ]
            syn.restPUT(f"/entity/{entity_id}/acl", body=json.dumps(acl))
        except Exception:
            # If no local ACL exists, create one by setting permissions explicitly
            syn.setPermissions(entity_id, PUBLIC_PRINCIPAL, accessType=None)

    if args.folder:
        folder_id = args.folder
        print(f"\nUsing folder {folder_id}")
    else:
        folder_parent = args.parent_folder or args.project
        existing = {c["name"]: c["id"] for c in syn.getChildren(folder_parent, includeTypes=["folder"])}
        if "Datasets" in existing:
            datasets_folder_id = existing["Datasets"]
        else:
            datasets_folder_id = syn.store(Folder(name="Datasets", parent=folder_parent)).id
        folder_name = f"{accession}_multiome"
        existing_acc = {c["name"]: c["id"] for c in syn.getChildren(datasets_folder_id, includeTypes=["folder"])}
        if folder_name in existing_acc:
            folder_id = existing_acc[folder_name]
        else:
            folder_id = syn.store(Folder(name=folder_name, parent=datasets_folder_id)).id
        print(f"\nUsing folder {folder_name}: {folder_id}")
    _restrict_access(folder_id)

    if args.download:
        _temp_dir = None
        if args.download_dir:
            work_dir = Path(args.download_dir).expanduser()
        else:
            _temp_dir = tempfile.mkdtemp(prefix=f"{accession}_")
            work_dir = Path(_temp_dir)
        print(f"\nStreaming files from GEO to {folder_id} via {work_dir} ...")
        try:
            uploaded = _stream_geo_to_synapse(
                syn, accession, series_meta, gsm_meta,
                _load_headers(args.cookie_headers), work_dir, folder_id,
            )
        except InvalidDownloadError as e:
            print(f"\nERROR: {e}", file=sys.stderr)
            print("Dataset NOT updated.  Refresh the cookie file if needed and re-run.", file=sys.stderr)
            sys.exit(1)
        finally:
            if _temp_dir:
                shutil.rmtree(_temp_dir, ignore_errors=True)
    else:
        print(f"\nUploading {len(files)} file(s) to {folder_id}...")
        uploaded, failed = [], []
        for i, fpath in enumerate(files, 1):
            try:
                syn_id = _upload_file(syn, fpath, folder_id, gsm_meta)
                uploaded.append(syn_id)
                print(f"  [{i}/{len(files)}] ✓ {fpath.name} → {syn_id}")
            except Exception as e:
                failed.append(fpath.name)
                print(f"  [{i}/{len(files)}] ✗ {fpath.name}: {e}", file=sys.stderr)
        if failed:
            print(f"\nERROR: {len(failed)} upload(s) failed: {failed}.  Dataset NOT updated.",
                  file=sys.stderr)
            sys.exit(1)

    uploaded = list(dict.fromkeys(uploaded))
    print(f"\nUploaded/verified {len(uploaded)} file(s).")

    # Create or update the Dataset entity
    if args.dataset:
        dataset_id = args.dataset
        print(f"\nUpdating Dataset {dataset_id}...")
    else:
        print(f"\nCreating Dataset '{accession}'...")
        dataset_id = Dataset(name=accession, parent_id=args.project).store(synapse_client=syn).id
        _restrict_access(dataset_id)
    print(f"  Dataset: {dataset_id}")

    # Point dataset items at the latest version of every uploaded file
    coll = syn.restGET(f"/entity/{dataset_id}")
    keep = [it for it in coll.get("items", []) if it["entityId"] not in set(uploaded)]
    new_items = [
        {"entityId": syn_id, "versionNumber": syn.restGET(f"/entity/{syn_id}")["versionNumber"]}
        for syn_id in uploaded
    ]
    coll["items"] = keep + new_items
    syn.restPUT(f"/entity/{dataset_id}", body=json.dumps(coll))
    print(f"  Items: {len(new_items)} set to latest versions ({len(keep)} other item(s) kept).")

    print("Applying dataset annotations...")
    ann = _build_dataset_annotations(accession, series_meta, gsm_meta, args.project)
    apply_dataset_annotations(syn, dataset_id, ann)

    # Create stable snapshot (required for Croissant DAG and collection references)
    print("Creating stable snapshot...")
    # versionLabel must be unique per entity, so include the date
    label = f"{accession} — uploaded via upload_private_geo_dataset {datetime.date.today()}"
    snap_ver = syn.create_snapshot_version(dataset_id, label=label)
    print(f"  Snapshot: v{snap_ver}")

    if args.collection:
        print(f"Adding to DatasetCollection {args.collection}...")
        add_to_dataset_collection(syn, args.collection, dataset_id)

    print(f"\nDone.")
    print(f"  Folder:  {folder_id}  (https://www.synapse.org/Synapse:{folder_id})")
    print(f"  Dataset: {dataset_id}  (https://www.synapse.org/Synapse:{dataset_id})")
    if args.collection:
        print(f"  Collection: {args.collection}  (v{snap_ver} added)")


if __name__ == "__main__":
    main()
