"""fix_file_annotations.py

Audit and repair file-level annotations on all Synapse link entities in the
CCKP Indexed Datasets project (syn76986881).

Uses a temporary FileEntityView scoped to the project so all files and their
annotations can be queried in one SQL call rather than one API call per file.

Two classes of issues fixed:

1. Files with wrong dataSubtype:
   bam/bai/cram/vcf/maf/seg/tar with dataSubtype "raw" → "processed"

2. Files with no annotations at all (entity named by GSM accession):
   The real filename is in the externalURL's `file=` query param.
   Extract it, infer fileFormat/dataSubtype, set annotations, and rename entity.

Run:
    python3 scripts/fix_file_annotations.py [--dry-run]
"""

import argparse
import sys
import time
from pathlib import Path
from urllib.parse import urlparse, parse_qs, unquote

import synapseclient
from synapseclient import EntityViewSchema, Column, EntityViewType

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from geo_synapse.geo_ftp import infer_geo_format

_PROJECT_SYNID = "syn76986881"

_SUBTYPE_FIXES: dict[str, dict[str, str]] = {
    "bam":  {"raw": "processed"},
    "bai":  {"raw": "processed"},
    "cram": {"raw": "processed"},
    "crai": {"raw": "processed"},
    "vcf":  {"raw": "processed"},
    "maf":  {"raw": "processed"},
    "seg":  {"raw": "processed"},
    "tar":  {"raw": "processed"},
}


def _create_view(syn: synapseclient.Synapse) -> str:
    cols = [
        Column(name="fileFormat", columnType="STRING", maximumSize=64),
        Column(name="dataSubtype", columnType="STRING", maximumSize=64),
    ]
    view = EntityViewSchema(
        name="_tmp_fix_annotations_view",
        columns=cols,
        parent=_PROJECT_SYNID,
        scopes=[_PROJECT_SYNID],
        includeEntityTypes=[EntityViewType.FILE],
        addDefaultViewColumns=True,
    )
    view = syn.store(view)
    print(f"Created temporary view: {view.id}")
    return view.id


def _delete_view(syn: synapseclient.Synapse, view_id: str) -> None:
    syn.delete(view_id)
    print(f"Deleted temporary view: {view_id}")


def _filename_from_url(url: str) -> str:
    """Extract and URL-decode a filename from a GEO externalURL.

    Prefers the `file=` query parameter (GEO per-file download links).
    Falls back to the last path segment.
    """
    parsed = urlparse(url)
    qs = parse_qs(parsed.query)
    if "file" in qs:
        return unquote(qs["file"][0])
    return unquote(parsed.path.split("/")[-1])


def _get_ann(entity, key: str) -> str:
    val = entity.annotations.get(key, "")
    if isinstance(val, list):
        val = val[0] if val else ""
    return str(val).strip()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    syn = synapseclient.login(silent=True)

    view_id = _create_view(syn)
    try:
        print("Querying view (waiting 60 s for Synapse to index)...")
        time.sleep(60)

        results = syn.tableQuery(
            f"SELECT id, name, fileFormat, dataSubtype FROM {view_id}"
        )
        df = results.asDataFrame()
        print(f"Found {len(df)} file entities.\n")

        to_fix: list[dict] = []
        for _, row in df.iterrows():
            import math
            fid = str(row["id"])
            entity_name = str(row.get("name", "") or "")

            raw_fmt = row.get("fileFormat", "")
            raw_subtype = row.get("dataSubtype", "")
            fmt = "" if (raw_fmt is None or (isinstance(raw_fmt, float) and math.isnan(raw_fmt))) else str(raw_fmt).strip()
            subtype = "" if (raw_subtype is None or (isinstance(raw_subtype, float) and math.isnan(raw_subtype))) else str(raw_subtype).strip()

            # Case 1: wrong dataSubtype for a known processed format
            updates: dict[str, str] = {}
            new_name: str | None = None

            if fmt in _SUBTYPE_FIXES and subtype in _SUBTYPE_FIXES[fmt]:
                updates["dataSubtype"] = _SUBTYPE_FIXES[fmt][subtype]

            # Case 2: no annotations at all — need the real filename from externalURL
            if not fmt and not subtype:
                entity = syn.get(fid, downloadFile=False)
                url = getattr(entity, "externalURL", "") or ""
                real_fname = _filename_from_url(url) if url else ""
                inf_fmt, inf_subtype = infer_geo_format(real_fname) if real_fname else ("", "")

                if inf_fmt:
                    updates["fileFormat"] = inf_fmt
                if inf_subtype:
                    updates["dataSubtype"] = inf_subtype

                # Rename entity to the real filename if it's currently a GSM/GSE accession
                if real_fname and real_fname != entity_name:
                    new_name = real_fname

            if updates or new_name:
                to_fix.append({
                    "id": fid,
                    "entity_name": entity_name,
                    "fmt": fmt,
                    "subtype": subtype,
                    "updates": updates,
                    "new_name": new_name,
                })

        print(f"Files needing annotation updates: {len(to_fix)}")
        for item in to_fix:
            print(f"  {item['id']}  {item['entity_name']}")
            for k, v in item["updates"].items():
                old = item["fmt"] if k == "fileFormat" else item["subtype"]
                print(f"    {k}: {old!r:20s} → {v!r}")
            if item["new_name"]:
                print(f"    name: {item['entity_name']!r} → {item['new_name']!r}")

        if not args.dry_run and to_fix:
            print(f"\nApplying updates...")
            for item in to_fix:
                entity = syn.get(item["id"], downloadFile=False)
                for k, v in item["updates"].items():
                    entity.annotations[k] = v
                if item["new_name"]:
                    entity.name = item["new_name"]
                syn.store(entity)
                print(f"  Updated {item['id']}")
            print("Done.")
        elif args.dry_run:
            print("\n(dry-run — no changes written)")

    finally:
        _delete_view(syn, view_id)


if __name__ == "__main__":
    main()
