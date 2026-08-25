#!/usr/bin/env python3
"""
Bulk GEO/SRA → Synapse workflow driven by the MC2 datasets table.

Reads unprocessed GEO/SRA rows from the MC2 table (syn21897968 by default),
creates a Synapse Dataset entity + links folder for each accession, runs the
full indexing workflow, and writes the new Dataset synID back to the table.

Steps per accession:
  1. Parse GEO/SRP accession from externalLink
  2. Walk up from datasetId → find parent project
  3. Find or create a "datasets" folder under that project (case-insensitive)
  4. Create a Dataset entity named {accession} under "datasets"
  5. Create a {accession}_links folder under "datasets"
  6. Run the full workflow (ENA links, BioSample, annotations)
  7. Update downloadSynId in the MC2 table
  8. Add Dataset to the MC2 DatasetCollection (syn21498902)

Rows with ambiguous accessions (SRX, PRJNA, etc.) are skipped automatically.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import synapseclient

from geo_synapse.mc2_table import (
    query_unprocessed,
    set_download_synid,
    update_manifest_datasetview_ids,
    find_project_for_grant,
)
from geo_synapse.pipeline import run_one
from geo_synapse.synapse_ops import (
    add_to_dataset_collection,
    create_synapse_dataset,
    find_or_create_folder,
    find_project,
)

_MC2_TABLE_SYNID = "syn21897968"
_MANIFEST_SYNID = "syn53478774"   # DatasetView manifest CSV — durable source of truth
_DATASETS_FOLDER = "datasets"

# Central public project where all externally-indexed dataset entities and link
# folders are created. This project (CCKP Indexed Datasets, syn76986881) has
# PUBLIC: READ+DOWNLOAD so all link entities are accessible without opening
# individual PI projects. The originating PI project synID is recorded as the
# `studyId` annotation on each dataset so the portal can still link back to the
# correct study.
#
# Dataset entities are created as direct children of the project (not in a
# subfolder) so they appear on the project's Datasets tab in the Synapse portal.
# Link folders are created under the _DATASETS_FOLDER subfolder to keep the
# project root uncluttered.
_CENTRAL_PROJECT_SYNID = "syn76986881"
_COLLECTION_SYNID = "syn77025587"  # DatasetCollection inside CCKP Indexed Datasets

_LOG_FIELDS = [
    "accession", "dataset_synid", "folder_synid",
    "project_synid", "created", "updated", "failed",
    "skipped", "added_to_dataset", "no_raw_data", "error",
]


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Bulk-index GEO/SRA datasets from the MC2 Synapse table."
    )
    ap.add_argument("--table-synid", default=_MC2_TABLE_SYNID,
                    help="MC2 datasets table synId")
    ap.add_argument("--outdir", default="runs",
                    help="Root directory for per-accession output files")
    ap.add_argument("--workers", type=int, default=12,
                    help="Concurrent ENA/Synapse workers per accession")
    ap.add_argument("--timeout", type=int, default=30,
                    help="HTTP timeout in seconds")
    ap.add_argument("--limit", type=int, default=None,
                    help="Process at most N accessions (useful for testing)")
    ap.add_argument("--accession", default=None,
                    help="Process only this accession (overrides --limit)")
    ap.add_argument("--dry-run", action="store_true",
                    help="Resolve metadata and write CSVs but make no Synapse changes")
    ap.add_argument("--skip-table-update", action="store_true",
                    help="Do not write downloadSynId back to the MC2 table")
    ap.add_argument("--manifest-synid", default=_MANIFEST_SYNID,
                    help="Synapse FileEntity ID of the DatasetView manifest CSV")
    ap.add_argument("--skip-manifest-update", action="store_true",
                    help="Do not update DatasetView_id in the manifest CSV")
    ap.add_argument("--central-project", default=_CENTRAL_PROJECT_SYNID,
                    help="Synapse project where datasets and link folders are created "
                         "(must be publicly readable + downloadable). Defaults to "
                         f"{_CENTRAL_PROJECT_SYNID} (CCKP Indexed Datasets).")
    ap.add_argument("--replace", action="store_true",
                    help="Clear existing Dataset items and delete old link entities before "
                         "re-indexing. Use when a previous run left partial state.")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    log_path = outdir / "bulk_run_log.csv"

    syn = synapseclient.Synapse(skip_checks=True)
    syn.login()

    print(f"Querying {args.table_synid} for unprocessed GEO/SRA rows...")
    all_rows = query_unprocessed(syn, args.table_synid)
    total_parseable = len(all_rows)

    if args.accession:
        rows = [r for r in all_rows if r["accession"] == args.accession.strip().upper()]
    elif args.limit:
        rows = all_rows[: args.limit]
    else:
        rows = all_rows

    print(f"Found {total_parseable} parseable accessions; processing {len(rows)}.")

    log_rows = []
    accession_to_synid: dict = {}  # built up during run; used for manifest update at end

    for i, row in enumerate(rows, 1):
        accession = row["accession"]
        dataset_entity_id = row["dataset_entity_id"]
        print(f"\n[{i}/{len(rows)}] {accession}  (source entity: {dataset_entity_id})")

        new_dataset_synid = "dry_run"
        links_folder_synid = "dry_run"
        project_synid = ""

        try:
            # Resolve the originating PI project (used as studyId annotation).
            try:
                study_project = find_project(syn, dataset_entity_id)
                project_synid = study_project.id
            except Exception as proj_e:
                if "404" not in str(proj_e) and "does not exist" not in str(proj_e):
                    raise
                # Source entity was deleted — fall back to the grant's Synapse project
                grant_number = row.get("grant_number", "")
                fallback_id = find_project_for_grant(syn, grant_number) if grant_number else None
                if not fallback_id:
                    raise ValueError(
                        f"Source entity {dataset_entity_id!r} not found and no grant project "
                        f"for grant {grant_number!r}"
                    ) from proj_e
                study_project = syn.get(fallback_id)
                project_synid = fallback_id
                print(f"  Source entity {dataset_entity_id} not found; "
                      f"using grant {grant_number} project {project_synid}")
            print(f"  Study project: {project_synid} ({study_project.name[:60]})")

            # Datasets and link folders are created in the central public project
            # so they are immediately downloadable without touching private PI projects.
            # Dataset entities go directly under the project root (visible on Datasets tab);
            # link folders go under the datasets/ subfolder to keep the root uncluttered.
            central_project = args.central_project
            if not args.dry_run:
                datasets_folder_id = find_or_create_folder(syn, _DATASETS_FOLDER, central_project)
                links_folder_synid = find_or_create_folder(
                    syn, f"{accession}_links", datasets_folder_id
                )
                new_dataset_synid = create_synapse_dataset(syn, accession, central_project)
                print(f"  Dataset: {new_dataset_synid}  Folder: {links_folder_synid}  "
                      f"(in central project {central_project})")

            result = run_one(
                syn=syn if not args.dry_run else None,
                accession=accession,
                folder_synid=links_folder_synid,
                dataset_synid=new_dataset_synid,
                outdir=outdir / accession,
                workers=args.workers,
                timeout=args.timeout,
                dry_run=args.dry_run,
                replace=args.replace,
                grant_number=row.get("grant_number", ""),
                study_synid=project_synid,
                skip_make_public=True,  # central project already has PUBLIC READ+DOWNLOAD
            )
            result["project_synid"] = project_synid

            if not args.dry_run and not result.get("error") and not result.get("no_raw_data"):
                # Transient write: marks row as processed so a re-run before the
                # next sync_datasets.py won't pick it up again via query_unprocessed.
                if not args.skip_table_update:
                    set_download_synid(
                        syn, args.table_synid,
                        row["row_id"], row["row_version"],
                        new_dataset_synid,
                    )
                    print(f"  MC2 table updated: downloadSynId = {new_dataset_synid}")

                # Collect for the durable manifest update at end of run.
                accession_to_synid[accession] = new_dataset_synid

                try:
                    add_to_dataset_collection(syn, _COLLECTION_SYNID, new_dataset_synid)
                    print(f"  Added to DatasetCollection {_COLLECTION_SYNID}")
                except Exception as coll_e:
                    print(f"  Warning: could not add to DatasetCollection: {coll_e}")

        except Exception as e:
            result = {
                "accession": accession,
                "dataset_synid": new_dataset_synid,
                "folder_synid": links_folder_synid,
                "project_synid": project_synid,
                "created": 0, "updated": 0, "failed": 0,
                "skipped": 0, "added_to_dataset": 0,
                "error": str(e),
            }

        if result.get("error"):
            status = "ERROR"
        elif result.get("no_raw_data"):
            status = "NO_RAW_DATA"
        else:
            status = "OK"
        print(f"  → {status}  created={result.get('created', 0)}  "
              f"updated={result.get('updated', 0)}  "
              f"failed={result.get('failed', 0)}"
              + (f"  error={result['error']}" if result.get("error") else ""))

        log_rows.append(result)

    # Write run log
    with open(log_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=_LOG_FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(log_rows)

    total = len(log_rows)
    errors = sum(1 for r in log_rows if r.get("error"))
    no_raw = sum(1 for r in log_rows if r.get("no_raw_data"))
    ok = total - errors - no_raw
    print(f"\n{'DRY RUN ' if args.dry_run else ''}Done: {total} processed — "
          f"{ok} OK, {no_raw} no raw data, {errors} errors.  Log: {log_path}")

    # Update manifest CSV (syn53478774) so the next sync_datasets.py run picks up
    # our new Dataset entities and sets downloadType = "Synapse Indexed" on CCKP.
    if not args.dry_run and not args.skip_manifest_update and accession_to_synid:
        print(f"\nUpdating manifest {args.manifest_synid} for {len(accession_to_synid)} accessions...")
        try:
            updated = update_manifest_datasetview_ids(
                syn, args.manifest_synid, accession_to_synid
            )
            print(f"  Manifest updated: {updated} rows set in DatasetView_id.")
        except Exception as manifest_e:
            print(f"  Warning: manifest update failed: {manifest_e}")

    return 0 if errors == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
