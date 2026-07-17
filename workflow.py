#!/usr/bin/env python3
"""
Single-accession GEO/SRA → Synapse workflow CLI.

For bulk processing from the MC2 datasets table, use bulk_workflow.py.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import synapseclient

from geo_synapse.pipeline import run_one


def main() -> int:
    ap = argparse.ArgumentParser(description="Run GEO/SRA -> Synapse link-entity -> dataset workflow.")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--geo-accession", help="GEO series accession (e.g. GSE277269)")
    src.add_argument("--srp-accession", help="SRA study accession (e.g. SRP144106)")
    ap.add_argument("--folder-synid", required=True, help="Synapse folder synId for new link entities")
    ap.add_argument("--dataset-synid", required=True, help="Synapse dataset synId to receive entities")
    ap.add_argument("--outdir", default=".", help="Directory for output CSV files")
    ap.add_argument("--timeout", type=int, default=30, help="HTTP timeout in seconds")
    ap.add_argument("--workers", type=int, default=12, help="Concurrent workers")
    ap.add_argument("--skip-existing", action="store_true", help="Update annotations on existing entities instead of skipping")
    ap.add_argument("--replace", action="store_true", help="Remove and delete all existing dataset items before adding new ones")
    ap.add_argument("--dry-run", action="store_true", help="Resolve links and write CSVs but make no changes in Synapse")
    ap.add_argument("--nadia", action="store_true", help="Use Claude AI to suggest values for empty PortalDataset fields")
    ap.add_argument("--metadata-config", default=None, help="Path to JSON or YAML file with PortalDataset annotation overrides")
    args = ap.parse_args()

    accession = (args.srp_accession or args.geo_accession).strip().upper()

    if args.dry_run:
        syn = None
    else:
        syn = synapseclient.Synapse(skip_checks=True)
        syn.login()

    result = run_one(
        syn=syn,
        accession=accession,
        folder_synid=args.folder_synid,
        dataset_synid=args.dataset_synid,
        outdir=Path(args.outdir),
        workers=args.workers,
        timeout=args.timeout,
        skip_existing=args.skip_existing,
        replace=args.replace,
        dry_run=args.dry_run,
        nadia=args.nadia,
        metadata_config=args.metadata_config,
    )

    if result["error"]:
        print(f"Workflow failed: {result['error']}", file=sys.stderr)
        return 1

    outdir = Path(args.outdir)
    mode = "DRY RUN" if args.dry_run else "completed"
    is_srp = accession.startswith(("SRP", "ERP", "DRP"))
    print(f"\nWorkflow {mode} for {accession}")
    if not is_srp:
        print(f"Metadata CSV:        {outdir / f'{accession}_metadata_combined.csv'}")
    print(f"Detected sources:    {outdir / f'{accession}_sample_sources.csv'}")
    print(f"Download links:      {outdir / f'{accession}_download_links.csv'}")
    print(f"Created entities:    {outdir / f'{accession}_created_link_entities.csv'}")
    print(f"Created entity IDs:  {outdir / f'{accession}_created_entity_ids.txt'}")
    if args.dry_run:
        print(f"Would-create link entities: {result['created']}")
    else:
        print(f"Created link entities:  {result['created']}")
        print(f"Updated existing:       {result['updated']}")
    print(f"Skipped existing:       {result['skipped']}")
    print(f"Failed:                 {result['failed']}")
    print(f"Added to dataset:       {result['added_to_dataset']}")
    if result["annotations"]:
        print(f"Dataset annotations applied: {result['annotations']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
