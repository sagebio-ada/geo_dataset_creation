#!/usr/bin/env python3
"""Build a download-link CSV from GSM / SRR / experiment / FASTQ URL input."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from geo_synapse.ena import build_rows, read_source_rows


def main() -> int:
    ap = argparse.ArgumentParser(description="Build download links from GSM/SRR/experiment/FASTQ URL input.")
    ap.add_argument("--input", required=True, help="Input CSV path")
    ap.add_argument("--out", default="download_links.csv", help="Output CSV path")
    ap.add_argument("--source-column", help="Explicit column to use from the input CSV")
    ap.add_argument("--timeout", type=int, default=30, help="HTTP timeout seconds")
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
        w = csv.DictWriter(f, fieldnames=[
            "sample_id", "name", "source_type", "source_value", "run_accession", "link",
            "md5", "file_size", "species", "sex", "run_type", "assay", "platform",
            "read_count", "base_count", "experiment_accession", "ena_sample_accession",
        ])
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
