#!/usr/bin/env python3
"""Create Synapse external-link File entities from a download-links CSV."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import synapseclient
from geo_synapse.synapse_ops import (
    create_link_entities_parallel,
    list_child_name_to_id,
    write_created_entities_csv,
    write_id_list,
)


def main() -> int:
    ap = argparse.ArgumentParser(description="Create Synapse external-link File entities from a CSV.")
    ap.add_argument("--input", required=True, help="Input download-links CSV path")
    ap.add_argument("--folder-synid", help="Override destination folder for all rows")
    ap.add_argument("--output-csv", default="created_link_entities.csv", help="Results CSV path")
    ap.add_argument("--output-ids", default="created_entity_ids.txt", help="Output text file of created IDs")
    ap.add_argument("--workers", type=int, default=8, help="Parallel workers")
    ap.add_argument("--dry-run", action="store_true", help="Print actions without storing entities")
    ap.add_argument("--skip-existing", action="store_true", help="Skip if entity name already exists")
    args = ap.parse_args()

    syn = synapseclient.Synapse(skip_checks=True)
    syn.login()

    results = create_link_entities_parallel(
        syn=syn,
        download_csv=args.input,
        folder_synid=args.folder_synid or "",
        workers=args.workers,
        skip_existing=args.skip_existing,
    )

    write_created_entities_csv(Path(args.output_csv), results)
    created_ids = [r["created_synid"] for r in results if r.get("status") == "created" and r.get("created_synid")]
    write_id_list(Path(args.output_ids), created_ids)

    created = sum(1 for r in results if r["status"] == "created")
    skipped = sum(1 for r in results if r["status"] == "skipped_existing")
    failed = sum(1 for r in results if str(r["status"]).startswith("failed:"))
    print(f"Done. Created: {created}, Skipped: {skipped}, Failed: {failed}, Total: {len(results)}")
    print(f"Results CSV: {args.output_csv}")
    print(f"Created IDs: {args.output_ids}")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
