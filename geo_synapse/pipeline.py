from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

import synapseclient
from synapseclient.models import Dataset

from geo_synapse.annotations import (
    auto_extract_portal_annotations,
    auto_extract_srp_annotations,
    fill_metadata_with_ai,
    load_metadata_config,
)
from geo_synapse.biosample import (
    enrich_download_rows,
    extract_dataset_biosample_annotations,
    fetch_biosample_attributes,
)
from geo_synapse.ena import build_rows, read_source_rows
from geo_synapse.mc2_table import fetch_curator_metadata
from geo_synapse.geo import combine_metadata_frames, extract_geo_metadata, fetch_geo_series_metadata
from geo_synapse.geo_ftp import fetch_geo_supplementary_rows
from geo_synapse.sra import fetch_srp_study_metadata, get_srp_source_rows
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


def run_one(
    syn: Optional[synapseclient.Synapse],
    accession: str,
    folder_synid: str,
    dataset_synid: str,
    outdir: Path,
    *,
    workers: int = 12,
    timeout: int = 30,
    skip_existing: bool = False,
    replace: bool = False,
    dry_run: bool = False,
    nadia: bool = False,
    metadata_config: Optional[str] = None,
    mc2_table_id: str = "syn21897968",
    grant_number: str = "",
    study_synid: str = "",
    skip_make_public: bool = False,
) -> Dict[str, Any]:
    """Run the full GEO/SRA → Synapse workflow for one accession.

    Returns a summary dict with keys:
      accession, dataset_synid, folder_synid, created, updated,
      failed, skipped, added_to_dataset, annotations, error.
    """
    accession = accession.strip().upper()
    is_srp = accession.startswith(("SRP", "ERP", "DRP"))
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    metadata_csv = outdir / f"{accession}_metadata_combined.csv"
    source_csv = outdir / f"{accession}_sample_sources.csv"
    download_csv = outdir / f"{accession}_download_links.csv"
    created_csv = outdir / f"{accession}_created_link_entities.csv"
    created_ids_txt = outdir / f"{accession}_created_entity_ids.txt"
    errors_txt = outdir / f"{accession}_download_errors.txt"

    created_rows: List[dict] = []
    added_ids: List[str] = []
    annotations: Dict[str, Any] = {}

    try:
        # --- Source rows + series metadata ---
        if is_srp:
            print(f"  Fetching SRA runs for {accession}...")
            source_rows = get_srp_source_rows(accession, timeout=timeout)
            if not source_rows:
                raise ValueError(f"No runs found for {accession} in ENA.")
            series_meta = fetch_srp_study_metadata(accession, timeout=timeout)
            metadata_df = None
        else:
            print(f"  Fetching GEO metadata for {accession}...")
            metadata_frames = extract_geo_metadata(accession)
            metadata_df = combine_metadata_frames(metadata_frames)
            # Always fetch series metadata (needed for SRP retry + FTP fallback
            # even when geofetch fails to parse sample-level data).
            series_meta = fetch_geo_series_metadata(accession, timeout=timeout)
            if metadata_df.empty:
                # geofetch couldn't process this accession (too-large SOFT,
                # network error, etc.). Fall through to SRP retry + GEO FTP
                # fallback below rather than failing hard.
                source_rows = []
            else:
                metadata_df.to_csv(metadata_csv, index=False)
                source_rows = read_source_rows(str(metadata_csv))
                if not source_rows:
                    raise ValueError("No GSM/run/experiment/FASTQ source values found.")

        write_source_csv(source_csv, source_rows)

        # --- Download links ---
        download_rows, download_errors = build_rows(source_rows, workers=workers, timeout=timeout)
        if not is_srp:
            srp = series_meta.get("srp", "")
            # Trigger SRP fallback when GSM lookup returned nothing, or when it
            # returned fewer unique runs than we have source samples (partial
            # result — some GSM SOFT files lacked SRR entries or ENA FTP files
            # weren't available yet for those samples).
            unique_runs = len({r.get("run_accession", "") for r in download_rows} - {""})
            partial = download_rows and srp and unique_runs < len(source_rows)
            if (not download_rows or partial) and srp:
                print(
                    f"  {'Partial ENA data via GSM (' + str(unique_runs) + ' run(s) < ' + str(len(source_rows)) + ' sample(s)); retrying' if partial else 'No ENA data via GSM; retrying'}"
                    f" via SRP {srp}..."
                )
                srp_source_rows = get_srp_source_rows(srp, timeout=timeout)
                if srp_source_rows:
                    srp_rows, srp_errors = build_rows(
                        srp_source_rows, workers=workers, timeout=timeout
                    )
                    if len(srp_rows) > len(download_rows):
                        download_rows, download_errors = srp_rows, srp_errors
                        print(f"  Found {len(download_rows)} ENA run(s) via SRP fallback.")
                        # Swap to SRP study metadata so annotations are correct
                        series_meta = fetch_srp_study_metadata(srp, timeout=timeout)

        if not download_rows and not is_srp:
            # GEO FTP supplementary files as final fallback
            print(f"  No SRA data found; trying GEO FTP supplementary files...")
            download_rows = fetch_geo_supplementary_rows(accession, timeout=timeout)
            if download_rows:
                print(f"  Found {len(download_rows)} GEO FTP supplementary file(s).")
                download_errors = []
        # Rows with no download URL produce duplicate blank link entities that
        # Synapse rejects when adding to the Dataset. Drop them before proceeding.
        download_rows = [r for r in download_rows if r.get("link", "").strip()]

        if not download_rows:
            return {
                "accession": accession,
                "dataset_synid": dataset_synid,
                "folder_synid": folder_synid,
                "created": 0, "updated": 0, "failed": 0,
                "skipped": 0, "added_to_dataset": 0,
                "annotations": [],
                "no_raw_data": True,
                "error": None,
            }

        if download_errors:
            with open(errors_txt, "w", encoding="utf-8") as f:
                for sample_id, err in download_errors:
                    f.write(f"{sample_id}\t{err}\n")

        # --- BioSample enrichment ---
        bs_accessions = list({
            r.get("biosample_accession") or r.get("sample_id", "")
            for r in download_rows
            if (r.get("biosample_accession") or r.get("sample_id", "")).startswith(
                ("SAMN", "SAME", "SAMD", "SRS", "ERS", "DRS")
            )
        })
        if bs_accessions:
            print(f"  Fetching BioSample attributes for {len(bs_accessions)} sample(s)...")
            biosample_attrs = fetch_biosample_attributes(bs_accessions, timeout=timeout)
            download_rows = enrich_download_rows(download_rows, biosample_attrs)
        biosample_dataset_annotations = extract_dataset_biosample_annotations(download_rows)

        # --- MC2 curator metadata ---
        curator_meta: Dict[str, Any] = {}
        if syn is not None and mc2_table_id:
            curator_meta = fetch_curator_metadata(syn, mc2_table_id, accession)
        if curator_meta.get("tumor_type") or curator_meta.get("organ"):
            # Store as semicolon-delimited strings so CSV round-trip works cleanly
            tumor_str = "; ".join(curator_meta.get("tumor_type", []))
            organ_str = "; ".join(curator_meta.get("organ", []))
            for row in download_rows:
                if tumor_str:
                    row["tumor_type"] = tumor_str
                if organ_str:
                    row["organ"] = organ_str

        write_download_links_csv(download_csv, download_rows, folder_synid)

        # --- Annotations ---
        if is_srp:
            annotations = auto_extract_srp_annotations(accession, series_meta, download_rows)
        else:
            annotations = auto_extract_portal_annotations(
                accession, metadata_df, series_meta, download_rows
            )
        for k, v in biosample_dataset_annotations.items():
            if k not in annotations:
                annotations[k] = v

        # Merge curator assay list into measurementTechnique
        if curator_meta.get("curator_assay"):
            existing = annotations.get("measurementTechnique", [])
            if isinstance(existing, str):
                existing = [existing]
            merged = sorted(set(list(existing) + curator_meta["curator_assay"]))
            annotations["measurementTechnique"] = merged

        if grant_number:
            annotations["grantNumber"] = [grant_number]

        # --- Synapse operations ---
        if dry_run:
            # Can't inspect folder children during dry-run; all datasets created
            # by this pipeline use external links, so "Synapse Indexed" is correct.
            annotations["downloadType"] = "Synapse Indexed"
            created_rows = [
                {**row, "created_synid": "", "status": "dry_run"}
                for row in read_link_rows(str(download_csv), folder_synid_override=folder_synid)
            ]
            write_created_entities_csv(created_csv, created_rows)
            if metadata_config:
                annotations.update(load_metadata_config(metadata_config))
        else:
            assert syn is not None, "syn client required for non-dry-run"

            if replace:
                deleted_ids = replace_dataset_items_and_delete_old(syn, dataset_synid)
                write_id_list(outdir / f"{accession}_deleted_entity_ids.txt", deleted_ids)

            created_rows = create_link_entities_parallel(
                syn=syn,
                download_csv=str(download_csv),
                folder_synid=folder_synid,
                workers=max(1, min(workers, 16)),
                skip_existing=skip_existing,
            )
            write_created_entities_csv(created_csv, created_rows)

            added_ids = add_new_entities_to_dataset(syn, dataset_synid, created_rows)
            write_id_list(created_ids_txt, added_ids)

            # derive_synapse_annotations inspects folder children to set
            # downloadType: "Synapse Hosted" (FileEntity) or "Synapse Indexed" (Link).
            annotations.update(derive_synapse_annotations(
                syn, dataset_synid, series_meta, folder_synid,
                study_synid=study_synid or None,
            ))
            if not skip_make_public and series_meta.get("is_public", True):
                made_public = make_entities_public(syn, dataset_synid, folder_synid)
                print(f"  Made {made_public} entities public")
            if nadia:
                current = dict(Dataset(id=dataset_synid).get(synapse_client=syn).annotations or {})
                current.update(annotations)
                annotations.update(fill_metadata_with_ai(series_meta, current))
            if metadata_config:
                annotations.update(load_metadata_config(metadata_config))
            apply_dataset_annotations(syn, dataset_synid, annotations)

    except Exception as e:
        return {
            "accession": accession,
            "dataset_synid": dataset_synid,
            "folder_synid": folder_synid,
            "created": 0,
            "updated": 0,
            "failed": 0,
            "skipped": 0,
            "added_to_dataset": 0,
            "annotations": [],
            "error": str(e),
        }

    return {
        "accession": accession,
        "dataset_synid": dataset_synid,
        "folder_synid": folder_synid,
        "created": sum(1 for r in created_rows if r["status"] == "created"),
        "updated": sum(1 for r in created_rows if r["status"] == "updated_existing"),
        "failed": sum(1 for r in created_rows if str(r["status"]).startswith("failed:")),
        "skipped": sum(1 for r in created_rows if r["status"] == "skipped_existing"),
        "added_to_dataset": len(added_ids),
        "annotations": sorted(annotations),
        "error": None,
    }
