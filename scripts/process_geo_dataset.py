"""process_geo_dataset.py

Process a single GEO (or SRA) accession and create or update a Synapse Dataset.

Create mode  (--project):
  Creates <accession>_links folder and a Dataset entity in the target project,
  indexes all SRA/ENA FASTQs and GEO supplementary files, applies annotations,
  and optionally adds the result to a DatasetCollection.

Update mode  (--dataset):
  Updates an existing Dataset entity: adds any new files not already present and
  refreshes annotations on all existing files.  The _links folder is inferred
  from the dataset's existing items; use --folder to override or when the
  dataset has no items yet.

Usage
-----
  # Create a new dataset in a project:
  python3 scripts/process_geo_dataset.py \\
      --accession GSE186344 --project syn12345678

  # Create and add to an existing collection:
  python3 scripts/process_geo_dataset.py \\
      --accession GSE186344 --project syn12345678 --collection syn77025587

  # Update an existing dataset (re-index + refresh annotations):
  python3 scripts/process_geo_dataset.py \\
      --accession GSE186344 --dataset syn77025758

  # Dry-run (no Synapse writes):
  python3 scripts/process_geo_dataset.py \\
      --accession GSE186344 --project syn12345678 --dry-run
"""

from __future__ import annotations

import argparse
import sys
import tempfile
from pathlib import Path

import synapseclient

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from geo_synapse.pipeline import run_one
from geo_synapse.synapse_ops import (
    add_to_dataset_collection,
    create_synapse_dataset,
    find_or_create_folder,
)


def _infer_links_folder(syn: synapseclient.Synapse, dataset_synid: str) -> str | None:
    """Return the parentId of the first file/link item in the dataset, or None."""
    ds = syn.restGET(f"/entity/{dataset_synid}")
    items = ds.get("items", [])
    if not items:
        return None
    first_id = items[0]["entityId"]
    try:
        child = syn.restGET(f"/entity/{first_id}")
        return child.get("parentId")
    except Exception:
        return None


def _snapshot(syn: synapseclient.Synapse, dataset_synid: str, label: str) -> int:
    return syn.create_snapshot_version(dataset_synid, label=label)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Create or update a Synapse Dataset for a GEO/SRA accession."
    )
    parser.add_argument("--accession", required=True,
                        help="GEO or SRA accession (e.g. GSE186344, SRP144106)")

    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--project", metavar="SYN_ID",
                      help="Create mode: Synapse project to create the dataset in")
    mode.add_argument("--dataset", metavar="SYN_ID",
                      help="Update mode: existing Dataset entity to update")

    parser.add_argument("--folder", metavar="SYN_ID", default=None,
                        help=(
                            "Create mode: parent folder for the _links folder "
                            "(default: project root). "
                            "Update mode: explicit _links folder override."
                        ))
    parser.add_argument("--collection", metavar="SYN_ID", default=None,
                        help="Add/update result in this DatasetCollection after processing")
    parser.add_argument("--snapshot", action="store_true",
                        help="Create a stable snapshot after processing "
                             "(always done automatically when --collection is used)")
    parser.add_argument("--workers", type=int, default=12,
                        help="Parallel workers for ENA/file fetching (default 12)")
    parser.add_argument("--timeout", type=int, default=30,
                        help="HTTP request timeout in seconds (default 30)")
    parser.add_argument("--dry-run", action="store_true",
                        help="Fetch metadata and plan Synapse writes without executing them")
    parser.add_argument("--outdir", default=None,
                        help="Directory for intermediate CSVs (default: temp dir)")
    args = parser.parse_args()

    accession = args.accession.strip().upper()
    syn = synapseclient.login(silent=True)

    with tempfile.TemporaryDirectory() as _tmpdir:
        outdir = Path(args.outdir) if args.outdir else Path(_tmpdir)
        outdir.mkdir(parents=True, exist_ok=True)

        # ── Create mode ──────────────────────────────────────────────────────
        if args.project:
            project_id = args.project
            links_parent = args.folder or project_id

            if args.dry_run:
                print(f"[dry-run] Would create {accession}_links folder under {links_parent}")
                print(f"[dry-run] Would create Dataset '{accession}' in {project_id}")
                folder_id = f"<folder:{links_parent}>"
                dataset_id = f"<dataset:{project_id}>"
            else:
                print(f"Creating {accession}_links folder under {links_parent}...")
                folder_id = find_or_create_folder(syn, f"{accession}_links", links_parent)
                print(f"  Folder: {folder_id}")

                print(f"Creating Dataset '{accession}' in {project_id}...")
                dataset_id = create_synapse_dataset(syn, accession, project_id)
                print(f"  Dataset: {dataset_id}")

            print(f"\nIndexing {accession}...")
            result = run_one(
                syn=None if args.dry_run else syn,
                accession=accession,
                folder_synid=folder_id,
                dataset_synid=dataset_id,
                outdir=outdir,
                workers=args.workers,
                timeout=args.timeout,
                skip_existing=False,
                dry_run=args.dry_run,
                mc2_table_id=None,
            )

        # ── Update mode ───────────────────────────────────────────────────────
        else:
            dataset_id = args.dataset

            # Resolve links folder
            folder_id = args.folder
            if not folder_id and not args.dry_run:
                folder_id = _infer_links_folder(syn, dataset_id)
                if folder_id:
                    print(f"Inferred _links folder: {folder_id}")
                else:
                    print(
                        "ERROR: dataset has no items to infer the _links folder from. "
                        "Pass --folder explicitly.",
                        file=sys.stderr,
                    )
                    sys.exit(1)
            elif not folder_id:
                folder_id = f"<inferred from {dataset_id}>"

            print(f"\nUpdating {accession} (dataset={dataset_id}, folder={folder_id})...")
            result = run_one(
                syn=None if args.dry_run else syn,
                accession=accession,
                folder_synid=folder_id,
                dataset_synid=dataset_id,
                outdir=outdir,
                workers=args.workers,
                timeout=args.timeout,
                skip_existing=True,   # update annotations on existing + add new
                dry_run=args.dry_run,
                mc2_table_id=None,
            )

        # ── Report ────────────────────────────────────────────────────────────
        if result.get("error"):
            print(f"\nERROR: {result['error']}", file=sys.stderr)
            sys.exit(1)

        if result.get("no_raw_data"):
            print(f"\nNo raw data found for {accession} — dataset left empty.")
        else:
            print(f"\nResult:")
            print(f"  Dataset:          {dataset_id}")
            print(f"  Files created:    {result['created']}")
            print(f"  Files updated:    {result['updated']}")
            print(f"  Files skipped:    {result['skipped']}")
            print(f"  Files failed:     {result['failed']}")
            print(f"  Added to dataset: {result['added_to_dataset']}")

        # ── Snapshot + collection ─────────────────────────────────────────────
        if not args.dry_run and not result.get("no_raw_data") and not result.get("error"):
            if args.snapshot or args.collection:
                label = f"{accession} — indexed by geo-dataset-creation"
                snap_ver = _snapshot(syn, dataset_id, label=label)
                print(f"\nSnapshot created: v{snap_ver} ({label})")

            if args.collection:
                add_to_dataset_collection(syn, args.collection, dataset_id)
                print(f"Added to collection {args.collection}")

        if args.dry_run:
            print("\n[dry-run] No changes were written to Synapse.")


if __name__ == "__main__":
    main()
