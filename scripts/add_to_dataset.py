#!/usr/bin/env python3
"""Add Synapse entity IDs from a CSV to an existing Synapse Dataset."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import List, Set

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import synapseclient
from geo_synapse.synapse_ops import add_new_entities_to_dataset, write_id_list
from geo_synapse.ena import clean_cell


def read_ids_from_csv(
    path: str, id_column: str, status_column: str, status_filter: str
) -> List[str]:
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            raise ValueError("CSV appears to have no header row.")
        field_map = {h.strip().lower(): h for h in reader.fieldnames if h}
        key = id_column.strip().lower()
        if key not in field_map:
            raise ValueError(f"Missing column {id_column!r}. Found headers: {reader.fieldnames}")
        actual_col = field_map[key]
        actual_status_col = field_map.get(status_column.strip().lower())
        ids: List[str] = []
        seen: Set[str] = set()
        for row in reader:
            if actual_status_col and status_filter:
                if clean_cell(row.get(actual_status_col, "")) != status_filter:
                    continue
            synid = clean_cell(row.get(actual_col))
            if not synid or synid in seen:
                continue
            seen.add(synid)
            ids.append(synid)
        return ids


def main() -> int:
    ap = argparse.ArgumentParser(description="Add entity IDs from a CSV to an existing Synapse Dataset.")
    ap.add_argument("--input", required=True, help="CSV containing Synapse IDs")
    ap.add_argument("--dataset-synid", required=True, help="Destination dataset synId")
    ap.add_argument("--id-column", default="created_synid", help="Column containing Synapse IDs")
    ap.add_argument("--status-column", default="status", help="Status column name")
    ap.add_argument("--status-filter", default="created", help="Only add rows whose status matches")
    ap.add_argument("--output-ids", default="dataset_added_entity_ids.txt", help="Output text file of added IDs")
    args = ap.parse_args()

    try:
        ids = read_ids_from_csv(args.input, args.id_column, args.status_column, args.status_filter)
    except Exception as e:
        print(f"Error reading CSV: {e}", file=sys.stderr)
        return 2

    if not ids:
        print("No Synapse IDs matched the requested filters.", file=sys.stderr)
        return 2

    syn = synapseclient.Synapse(skip_checks=True)
    syn.login()

    fake_rows = [{"created_synid": eid, "status": "created"} for eid in ids]
    try:
        added = add_new_entities_to_dataset(syn, args.dataset_synid, fake_rows)
    except Exception as e:
        print(f"Error adding entities to dataset: {e}", file=sys.stderr)
        return 1

    write_id_list(Path(args.output_ids), added)
    print(f"Added {len(added)} entities to dataset {args.dataset_synid}")
    print(f"Added IDs: {args.output_ids}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
