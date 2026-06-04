#!/usr/bin/env python3
"""
End-to-end GEO -> Synapse workflow.

Extracts GEO metadata, resolves ENA download links, creates Synapse
external-link entities, adds them to a dataset, and sets full
PortalDataset annotations.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import synapseclient
from synapseclient.models import Dataset

from geo_synapse.annotations import (
    auto_extract_portal_annotations,
    fill_metadata_with_ai,
    load_metadata_config,
)
from geo_synapse.ena import build_rows, read_source_rows
from geo_synapse.geo import combine_metadata_frames, extract_geo_metadata, fetch_geo_series_metadata
from geo_synapse.synapse_ops import (
    add_new_entities_to_dataset,
    apply_dataset_annotations,
    create_link_entities_parallel,
    derive_synapse_annotations,
    make_entities_public,
    read_link_rows,
    replace_dataset_items_and_delete_old,
    write_created_entities_csv,
    write_download_links_csv,
    write_id_list,
    write_source_csv,
)


def main() -> int:
    ap = argparse.ArgumentParser(description="Run GEO -> Synapse link-entity -> dataset workflow.")
    ap.add_argument("--geo-accession", required=True, help="GEO accession (e.g. GSE277269)")
    ap.add_argument("--folder-synid", required=True, help="Synapse folder synId for new link entities")
    ap.add_argument("--dataset-synid", required=True, help="Synapse dataset synId to receive entities")
    ap.add_argument("--outdir", default=".", help="Directory for output CSV files")
    ap.add_argument("--timeout", type=int, default=30, help="HTTP timeout in seconds")
    ap.add_argument("--workers", type=int, default=12, help="Concurrent workers")
    ap.add_argument("--skip-existing", action="store_true", help="Skip entities whose name already exists in the folder")
    ap.add_argument("--replace", action="store_true", help="Remove and delete all existing dataset items before adding new ones")
    ap.add_argument("--dry-run", action="store_true", help="Resolve links and write CSVs but make no changes in Synapse")
    ap.add_argument("--nadia", action="store_true", help="Use Claude AI to suggest values for empty PortalDataset fields")
    ap.add_argument("--metadata-config", default=None, help="Path to JSON or YAML file with PortalDataset annotation overrides")
    args = ap.parse_args()

    geo_accession = str(args.geo_accession).strip().upper()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    metadata_csv = outdir / f"{geo_accession}_metadata_combined.csv"
    source_csv = outdir / f"{geo_accession}_sample_sources.csv"
    download_csv = outdir / f"{geo_accession}_download_links.csv"
    created_csv = outdir / f"{geo_accession}_created_link_entities.csv"
    created_ids_txt = outdir / f"{geo_accession}_created_entity_ids.txt"
    errors_txt = outdir / f"{geo_accession}_download_errors.txt"

    try:
        metadata_frames = extract_geo_metadata(geo_accession)
        metadata_df = combine_metadata_frames(metadata_frames)
        if metadata_df.empty:
            raise ValueError(f"No metadata returned for {geo_accession}")
        metadata_df.to_csv(metadata_csv, index=False)

        source_rows = read_source_rows(str(metadata_csv))
        if not source_rows:
            raise ValueError("No GSM/run/experiment/FASTQ source values found in GEO metadata.")
        write_source_csv(source_csv, source_rows)

        download_rows, download_errors = build_rows(source_rows, workers=args.workers, timeout=args.timeout)
        if not download_rows:
            raise ValueError("No download links could be built from the detected metadata columns.")
        write_download_links_csv(download_csv, download_rows, args.folder_synid)

        if download_errors:
            with open(errors_txt, "w", encoding="utf-8") as f:
                for sample_id, err in download_errors:
                    f.write(f"{sample_id}\t{err}\n")

        series_meta = fetch_geo_series_metadata(geo_accession, timeout=args.timeout)
        annotations = auto_extract_portal_annotations(geo_accession, metadata_df, series_meta, download_rows)

        if args.dry_run:
            created_rows = [
                {**row, "created_synid": "", "status": "dry_run"}
                for row in read_link_rows(str(download_csv), folder_synid_override=args.folder_synid)
            ]
            write_created_entities_csv(created_csv, created_rows)
            added_ids: list = []
            deleted_ids: list = []
            if args.metadata_config:
                annotations.update(load_metadata_config(args.metadata_config))
        else:
            syn = synapseclient.Synapse(skip_checks=True)
            syn.login()

            if args.replace:
                deleted_ids = replace_dataset_items_and_delete_old(syn, args.dataset_synid)
                write_id_list(outdir / f"{geo_accession}_deleted_entity_ids.txt", deleted_ids)
            else:
                deleted_ids = []

            created_rows = create_link_entities_parallel(
                syn=syn,
                download_csv=str(download_csv),
                folder_synid=args.folder_synid,
                workers=max(1, min(args.workers, 16)),
                skip_existing=args.skip_existing,
            )
            write_created_entities_csv(created_csv, created_rows)

            added_ids = add_new_entities_to_dataset(syn, args.dataset_synid, created_rows)
            write_id_list(created_ids_txt, added_ids)

            annotations.update(derive_synapse_annotations(syn, args.dataset_synid, series_meta))
            if series_meta.get("is_public"):
                made_public = make_entities_public(syn, args.dataset_synid, args.folder_synid)
                print(f"Made {made_public} entities public (GEO series is public)")
            if args.nadia:
                current = dict(Dataset(id=args.dataset_synid).get(synapse_client=syn).annotations or {})
                current.update(annotations)
                annotations.update(fill_metadata_with_ai(series_meta, current))
            if args.metadata_config:
                annotations.update(load_metadata_config(args.metadata_config))
            apply_dataset_annotations(syn, args.dataset_synid, annotations)

    except Exception as e:
        print(f"Workflow failed: {e}", file=sys.stderr)
        return 1

    created_count = sum(1 for r in created_rows if r["status"] == "created")
    dry_run_count = sum(1 for r in created_rows if r["status"] == "dry_run")
    skipped_count = sum(1 for r in created_rows if r["status"] == "skipped_existing")
    failed_count = sum(1 for r in created_rows if str(r["status"]).startswith("failed:"))

    mode = "DRY RUN" if args.dry_run else "completed"
    print(f"Workflow {mode} for {geo_accession}")
    print(f"Metadata CSV:        {metadata_csv}")
    print(f"Detected sources:    {source_csv}")
    print(f"Download links:      {download_csv}")
    print(f"Created entities:    {created_csv}")
    print(f"Created entity IDs:  {created_ids_txt}")
    if download_errors:
        print(f"Download errors:     {errors_txt}")
    if args.dry_run:
        print(f"Would-create link entities: {dry_run_count}")
    else:
        print(f"Created link entities:  {created_count}")
    print(f"Skipped existing:       {skipped_count}")
    print(f"Failed:                 {failed_count}")
    if args.replace and deleted_ids:
        print(f"Removed and deleted:    {len(deleted_ids)}")
    print(f"Added to dataset:       {len(added_ids)}")
    if annotations:
        print(f"Dataset annotations applied: {sorted(annotations)}")
    return 0 if failed_count == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
