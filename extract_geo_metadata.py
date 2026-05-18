#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from geofetch import Geofetcher
import pandas as pd


def extract_geo_metadata(geo_accession):
    gf = Geofetcher(just_metadata=True)
    projects = gf.get_projects(geo_accession)
    all_data = []
    for project in projects:
        sample_data = []
        for sample in projects[project].samples:
            sample_data.append(sample.to_dict())
        all_data.append(pd.DataFrame(sample_data))
    return all_data


def export_geo_metadata(geo_accession: str, outdir: str = "."):
    metadata_dfs = extract_geo_metadata(geo_accession)
    outdir_path = Path(outdir)
    outdir_path.mkdir(parents=True, exist_ok=True)
    paths = []
    for i, df in enumerate(metadata_dfs, start=1):
        path = outdir_path / f"{geo_accession}_part{i}.csv"
        df.to_csv(path, index=False)
        paths.append(path)
    return paths


def main() -> int:
    ap = argparse.ArgumentParser(description="Extract GEO metadata to CSV files.")
    ap.add_argument("--geo-accession", required=True, help="GEO accession, typically a GSE accession")
    ap.add_argument("--outdir", default=".", help="Output directory")
    args = ap.parse_args()
    paths = export_geo_metadata(args.geo_accession.strip().upper(), outdir=args.outdir)
    for path in paths:
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
