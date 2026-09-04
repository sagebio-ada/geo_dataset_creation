"""backfill_geo_metadata.py

Update Synapse annotations on existing GEO supplementary files with enriched
metadata extracted from GSM SOFT (species, assay, platform, tissue, sex, age,
disease, cell type/subtype, genotype, treatment, developmental stage, BioSample).

A file is identified as a GEO supplementary file if its individualID annotation
starts with "GSM".  Only fields that are currently absent from the file's
annotations are written (existing values are not overwritten).

Usage:
    python3 scripts/backfill_geo_metadata.py [--dry-run] [--accession GSE186344]
    python3 scripts/backfill_geo_metadata.py [--workers N] [--gsm-cache /tmp/gsm_cache.json]

With no --accession flag, processes all GSE datasets in syn77025217.
"""

from __future__ import annotations

import argparse
import json
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests
import synapseclient

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from geo_synapse.geo_ftp import _parse_gsm_characteristics, _CHAR_KEY_MAP, _BIOSAMPLE_RE
from geo_synapse.synapse_ops import _build_file_annotations

_DATASETS_FOLDER = "syn77025217"
_GEO_SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

# Annotation keys that the enrichment can populate — we skip files that already
# have ALL of species, assay, and at least one sample-characteristic field.
_ENRICHMENT_KEYS = {
    "species", "assay", "platform", "tissue", "sex", "age",
    "diagnosis", "cellType", "cellSubtype", "cellLine", "genotype",
    "treatment", "developmentalStage", "passageNumber",
    "biosampleAccession", "specimenID",
}

# Annotation keys that map geo_ftp row fields to Synapse keys (scalar only).
_SCALAR_MAP = {
    "species": "species",
    "assay": "assay",
    "platform": "platform",
    "tissue": "tissue",
    "cell_line": "cellLine",
    "cell_type": "cellType",
    "cell_subtype": "cellSubtype",
    "disease": "diagnosis",
    "sex": "sex",
    "age": "age",
    "genotype": "genotype",
    "treatment": "treatment",
    "developmental_stage": "developmentalStage",
    "passage_number": "passageNumber",
    "biosample_accession": "biosampleAccession",
    "biosample_accession_specimen": "specimenID",  # same value, different key
}

# Cache lock for the shared GSM characteristics dict.
_cache_lock = threading.Lock()


def _fetch_gsm_characteristics(gsm: str, cache: dict, session: requests.Session) -> dict:
    """Return characteristics for a GSM, fetching SOFT if not cached."""
    with _cache_lock:
        if gsm in cache:
            return cache[gsm]

    try:
        resp = session.get(
            _GEO_SOFT_URL,
            params={"acc": gsm, "targ": "self", "form": "text", "view": "full"},
            timeout=30,
        )
        resp.raise_for_status()
        meta = _parse_gsm_characteristics(resp.text)
    except Exception:
        meta = {}

    with _cache_lock:
        cache[gsm] = meta
    return meta


def _annotations_to_add(existing: dict, meta: dict) -> dict:
    """Compute annotation key→value pairs to add (skip already-present keys)."""
    new: dict = {}
    for row_key, synapse_key in _SCALAR_MAP.items():
        if synapse_key in existing:
            continue  # already set — don't overwrite
        if row_key == "biosample_accession_specimen":
            val = meta.get("biosample_accession", "")
        else:
            val = meta.get(row_key, "")
        if val:
            new[synapse_key] = val
    # tumorType is a list field
    if "tumorType" not in existing:
        tumor = meta.get("tumor_type", "")
        if tumor:
            new["tumorType"] = [v.strip() for v in tumor.split(";") if v.strip()]
    return new


def _needs_enrichment(annots: dict) -> bool:
    """True if none of the enrichable annotation keys are set."""
    return not any(k in annots for k in _ENRICHMENT_KEYS)


def _scalar(val) -> str:
    """Unwrap single-element list annotation values to a plain string."""
    if isinstance(val, list):
        return val[0] if val else ""
    return val or ""


def process_folder(
    syn: synapseclient.Synapse,
    accession: str,
    folder_id: str,
    gsm_cache: dict,
    http_session: requests.Session,
    dry_run: bool,
) -> dict:
    """Update metadata on all GEO supplementary files in one dataset folder."""
    updated = skipped = failed = 0

    try:
        children = list(syn.getChildren(folder_id, includeTypes=["file", "link"]))
    except Exception as e:
        return {"accession": accession, "status": f"error_listing: {e}",
                "updated": 0, "skipped": 0, "failed": 0}

    for child in children:
        fid = child["id"]
        try:
            entity = syn.get(fid, downloadFile=False)
            annots = dict(entity.annotations)
        except Exception as e:
            print(f"    WARN get {fid}: {e}")
            failed += 1
            continue

        individual_id = _scalar(annots.get("individualID", ""))
        if not individual_id.startswith("GSM"):
            skipped += 1
            continue

        gsm = individual_id
        if not _needs_enrichment(annots):
            skipped += 1
            continue

        meta = _fetch_gsm_characteristics(gsm, gsm_cache, http_session)
        if not meta:
            skipped += 1
            continue

        new_annots = _annotations_to_add(annots, meta)
        if not new_annots:
            skipped += 1
            continue

        if dry_run:
            updated += 1
            continue

        try:
            entity.annotations.update(new_annots)
            syn.store(entity, forceVersion=False)
            updated += 1
        except Exception as e:
            print(f"    WARN store {fid}: {e}")
            failed += 1

    return {"accession": accession, "status": "ok",
            "updated": updated, "skipped": skipped, "failed": failed}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run", action="store_true",
                        help="Count what would change without writing to Synapse")
    parser.add_argument("--accession", default=None,
                        help="Restrict to a single GEO accession (e.g. GSE186344)")
    parser.add_argument("--workers", type=int, default=6,
                        help="Parallel dataset workers (default 6)")
    parser.add_argument("--gsm-cache", default="/tmp/gsm_char_cache.json",
                        help="Path to JSON file for caching GSM characteristics")
    args = parser.parse_args()

    syn = synapseclient.login(silent=True)

    # Load or initialise GSM characteristics cache.
    gsm_cache: dict = {}
    cache_path = Path(args.gsm_cache)
    if cache_path.exists():
        try:
            with cache_path.open() as f:
                gsm_cache = json.load(f)
            print(f"Loaded {len(gsm_cache)} cached GSM records from {cache_path}")
        except Exception:
            pass

    # Build folder map: accession → links_folder_id
    print("Indexing _links folders...", flush=True)
    folder_map: dict[str, str] = {}
    for folder in syn.getChildren(_DATASETS_FOLDER, includeTypes=["folder"]):
        name: str = folder["name"]
        if name.endswith("_links"):
            acc = name[: -len("_links")]
            if acc.startswith("GSE"):
                folder_map[acc] = folder["id"]
    print(f"  {len(folder_map)} GSE link folders found")

    if args.accession:
        accessions = [args.accession]
    else:
        accessions = sorted(folder_map.keys())

    print(f"\n{'[dry-run] ' if args.dry_run else ''}Processing {len(accessions)} accession(s) "
          f"with {args.workers} workers...", flush=True)

    http_session = requests.Session()
    http_session.headers["User-Agent"] = "geo-dataset-backfill/1.0"

    results = []
    total_updated = total_skipped = total_failed = 0
    done_count = 0

    def _process(acc):
        fid = folder_map.get(acc)
        if not fid:
            return {"accession": acc, "status": "no_folder",
                    "updated": 0, "skipped": 0, "failed": 0}
        return process_folder(syn, acc, fid, gsm_cache, http_session, args.dry_run)

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futures = {ex.submit(_process, acc): acc for acc in accessions}
        for fut in as_completed(futures):
            acc = futures[fut]
            try:
                result = fut.result()
            except Exception as e:
                result = {"accession": acc, "status": f"error: {e}",
                          "updated": 0, "skipped": 0, "failed": 0}
            results.append(result)
            done_count += 1
            total_updated += result.get("updated", 0)
            total_skipped += result.get("skipped", 0)
            total_failed += result.get("failed", 0)
            if result.get("updated", 0) > 0:
                verb = "would update" if args.dry_run else "updated"
                print(f"  [{done_count}/{len(accessions)}] {acc}: "
                      f"{verb} {result['updated']} file(s)", flush=True)
            elif done_count % 50 == 0:
                print(f"  [{done_count}/{len(accessions)}] checked...", flush=True)

    # Persist cache
    try:
        with cache_path.open("w") as f:
            json.dump(gsm_cache, f)
        print(f"\nGSM cache written to {cache_path} ({len(gsm_cache)} entries)")
    except Exception as e:
        print(f"\nWARN: could not write GSM cache: {e}")

    verb = "Would update" if args.dry_run else "Updated"
    print(f"\nSummary ({('dry-run' if args.dry_run else 'live')}):")
    print(f"  {verb}: {total_updated} files across {len([r for r in results if r.get('updated',0)>0])} datasets")
    print(f"  Skipped (already enriched or no GSM data): {total_skipped}")
    print(f"  Failed: {total_failed}")


if __name__ == "__main__":
    main()
