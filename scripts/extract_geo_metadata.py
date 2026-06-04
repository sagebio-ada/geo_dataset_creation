#!/usr/bin/env python3
"""Extract GEO metadata to CSV files."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from geo_synapse.geo import export_geo_metadata


def main() -> int:
    ap = argparse.ArgumentParser(description="Extract GEO metadata to CSV files.")
    ap.add_argument("--geo-accession", required=True, help="GEO accession (e.g. GSE277269)")
    ap.add_argument("--outdir", default=".", help="Output directory")
    args = ap.parse_args()
    paths = export_geo_metadata(args.geo_accession.strip().upper(), outdir=args.outdir)
    for path in paths:
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
