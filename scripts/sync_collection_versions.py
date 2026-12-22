"""sync_collection_versions.py

Ensure every item in a Synapse DatasetCollection points to the latest
stable snapshot version of its Dataset entity.

When new snapshots are created (e.g. after a backfill), the collection
items are not automatically updated.  The Croissant DAG reads the version
stored in the collection, so stale references cause it to process old
content.  Run this script before each Croissant DAG run to keep the
collection current.

Usage
-----
  python3 scripts/sync_collection_versions.py --collection syn21498902
  python3 scripts/sync_collection_versions.py --collection syn21498902 --dry-run
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import synapseclient

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from geo_synapse.synapse_ops import _latest_stable_version


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Sync DatasetCollection item versions to latest stable snapshots."
    )
    parser.add_argument("--collection", required=True, metavar="SYN_ID",
                        help="DatasetCollection synID to update")
    parser.add_argument("--dry-run", action="store_true",
                        help="Report what would change without writing to Synapse")
    args = parser.parse_args()

    syn = synapseclient.login(silent=True)

    import json as _json
    coll = syn.restGET(f"/entity/{args.collection}")
    items = coll.get("items", [])

    if not items:
        print("Collection has no items.")
        return

    updated = []
    already_current = []
    errors = []

    for item in items:
        dataset_id = item["entityId"]
        current_ver = item.get("versionNumber")
        try:
            latest_ver = _latest_stable_version(syn, dataset_id)
        except Exception as e:
            errors.append((dataset_id, str(e)))
            continue

        if current_ver == latest_ver:
            already_current.append(dataset_id)
        else:
            updated.append((dataset_id, current_ver, latest_ver))
            item["versionNumber"] = latest_ver

    print(f"Already at latest version: {len(already_current)}")
    print(f"Needs update:              {len(updated)}")
    if errors:
        print(f"Errors:                    {len(errors)}")

    if updated:
        print("\nChanges:")
        for ds_id, old, new in updated:
            print(f"  {ds_id}: v{old} → v{new}")

    if errors:
        print("\nErrors:")
        for ds_id, err in errors:
            print(f"  {ds_id}: {err}")

    if updated and not args.dry_run:
        coll["items"] = items
        syn.restPUT(f"/entity/{args.collection}", body=_json.dumps(coll))
        print(f"\nUpdated {len(updated)} item(s) in {args.collection}.")
    elif updated and args.dry_run:
        print("\n[dry-run] No changes written.")
    else:
        print("\nNothing to update.")


if __name__ == "__main__":
    main()
