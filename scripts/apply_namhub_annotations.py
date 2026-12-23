"""Apply NAM Hub 4.0.0 annotations to one real dataset.

For the dataset's files folder:
  1. Save a JSON backup of the current file and dataset annotations.
  2. Create one subfolder per file template and bind it to NAMhub-<Template>-4.0.0.
  3. Move each file into its template subfolder, create a new file version (same
     file handle), and set the new annotations on that version (old keys are
     dropped on the new version and remain on the previous one).
  4. Upsert the dataset's records into study-level RecordSets in <study>/Records,
     bind them, and run a Curator grid export so Synapse validates them.
  5. Point the Dataset at the new file versions, replace its annotations with the
     NAMPortalDataset ones, and bind it. No snapshot; the collection is untouched.

Re-running skips files whose current annotations already match.

CONFIG.json maps an accession to its Synapse IDs and inputs, e.g.
  {"GSE267139": {"dataset": "syn...", "files_folder": "syn...", "study": "syn...",
                 "mappings": "<dir with <GSE>/file_annotations.csv and dataset_annotations.csv>",
                 "curator": "<Curator JSON dir>", "work": "<dir for backups and logs>",
                 "records": {"Individual": {"csv": "<path>", "key": ["StudyId", "IndividualId"]}}}}

Used on 2026-11-16 for GSE267139, GSE195688 and GSE274451.

Usage: python apply_namhub_annotations.py ACCESSION CONFIG.json [--dry-run]
"""
import csv
import io
import json
import sys
import time
from pathlib import Path

import requests
import synapseclient
from synapseclient.core.upload.multipart_upload import multipart_upload_file
from synapseclient.models import Grid

ORG, VERSION = "NAMhub", "4.0.0"
acc = sys.argv[1]
cfg = json.loads(Path(sys.argv[2]).read_text())[acc]
DRY = "--dry-run" in sys.argv
mappings, curator, work = Path(cfg["mappings"]), Path(cfg["curator"]), Path(cfg["work"])
work.mkdir(parents=True, exist_ok=True)
syn = synapseclient.login(silent=True)
schemas = {p.stem: json.loads(p.read_text()) for p in curator.glob("*.json")}
log = []


def note(msg):
    print(msg, flush=True)
    log.append(msg)


def sid(template):
    return f"{ORG}-{template}-{VERSION}"


def child(parent, name, types=("folder", "file", "recordset", "dataset")):
    for c in syn.getChildren(parent, includeTypes=list(types)):
        if c["name"] == name:
            return c["id"]
    return None


def find_or_create_folder(parent, name):
    fid = child(parent, name, ("folder",))
    if fid or DRY:
        return fid or f"<new folder {name}>"
    return syn.restPOST("/entity", json.dumps({
        "concreteType": "org.sagebionetworks.repo.model.Folder", "name": name, "parentId": parent}))["id"]


def bind(entity_id, template):
    if DRY:
        return
    syn.restPUT(f"/entity/{entity_id}/schema/binding",
                json.dumps({"entityId": entity_id, "schema$id": sid(template)}))


def typed(value, prop):
    vals = value if isinstance(value, list) else [value]
    kind = prop.get("type")
    item = prop.get("items", {}).get("type") if kind == "array" else kind
    if item == "integer":
        return {"type": "LONG", "value": [str(int(v)) for v in vals]}
    if item == "number":
        return {"type": "DOUBLE", "value": [str(float(v)) for v in vals]}
    return {"type": "STRING", "value": [str(v) for v in vals]}


def target_annotations(row, template):
    props = schemas[template]["properties"]
    out = {}
    for k, v in row.items():
        if k not in props or v in ("", None):
            continue
        v = json.loads(v) if isinstance(v, str) and v.startswith("[") else v
        if v == []:
            continue
        out[k] = typed(v, props[k])
    return out


def same(a, b):
    norm = lambda d: {k: (v["type"], sorted(v["value"])) for k, v in d.items()}
    return norm(a) == norm(b)


def download_csv(entity_id):
    """Current CSV of a RecordSet. Refuses error pages (S3 can return 200/403 XML)."""
    e = syn.restGET(f"/entity/{entity_id}")
    for _ in range(3):
        d = syn._getFileHandleDownload(e["dataFileHandleId"], entity_id, objectType="FileEntity")
        r = requests.get(d["preSignedURL"])
        if r.ok and not r.text.lstrip().startswith("<"):
            return r.text
    raise RuntimeError(f"{entity_id}: could not download its CSV (HTTP {r.status_code})")


def validate_recordset(rid):
    g = Grid(record_set_id=rid).create(synapse_client=syn)
    try:
        g.export_to_record_set(synapse_client=syn)
    finally:
        Grid(session_id=g.session_id).delete(synapse_client=syn)
    return syn.restGET(f"/entity/{rid}").get("validationSummary") or {}


# 1. backup ------------------------------------------------------------------
real_ds = cfg["dataset"]
ds_entity = syn.restGET(f"/entity/{real_ds}")
backup = {"dataset": {"id": real_ds, "versionNumber": ds_entity["versionNumber"],
                      "items": ds_entity["items"],
                      "annotations": syn.restGET(f"/entity/{real_ds}/annotations2")["annotations"]},
          "files": {}}
for it in ds_entity["items"]:
    fid = it["entityId"]
    e = syn.restGET(f"/entity/{fid}")
    backup["files"][fid] = {"name": e["name"], "parentId": e["parentId"], "versionNumber": e["versionNumber"],
                            "annotations": syn.restGET(f"/entity/{fid}/annotations2")["annotations"]}
bpath = work / f"{acc}_annotations_backup_{time.strftime('%Y%m%dT%H%M%S')}.json"
bpath.write_text(json.dumps(backup, indent=1))
note(f"backup: {bpath} ({len(backup['files'])} files)")

# 2-3. files ------------------------------------------------------------------
rows = list(csv.DictReader(open(mappings / acc / "file_annotations.csv")))
assert {r["syn_id"] for r in rows} == {it["entityId"] for it in ds_entity["items"]}, "mapping rows != dataset items"
new_items, counts = [], {"moved": 0, "versioned": 0, "skipped": 0}
for template in sorted({r["template"] for r in rows}):
    tfolder = find_or_create_folder(cfg["files_folder"], template)
    bind(tfolder, template)
    note(f"folder {template}: {tfolder} bound to {sid(template)}")
    for r in (x for x in rows if x["template"] == template):
        fid = r["syn_id"]
        target = target_annotations(r, template)
        e = syn.restGET(f"/entity/{fid}")
        if DRY:
            continue
        if e["parentId"] != tfolder:
            e["parentId"] = tfolder
            e = syn.restPUT(f"/entity/{fid}", json.dumps(e))
            counts["moved"] += 1
        cur = syn.restGET(f"/entity/{fid}/annotations2")
        if same(cur["annotations"], target):
            counts["skipped"] += 1
        else:
            n = e["versionNumber"]
            e["versionLabel"] = str(n + 1)
            e["versionComment"] = f"NAM Hub {VERSION} annotations; v{n} keeps the previous annotations"
            e = syn.restPUT(f"/entity/{fid}?newVersion=true", json.dumps(e))
            assert e["versionNumber"] == n + 1
            cur = syn.restGET(f"/entity/{fid}/annotations2")
            syn.restPUT(f"/entity/{fid}/annotations2",
                        json.dumps({"id": fid, "etag": cur["etag"], "annotations": target}))
            counts["versioned"] += 1
        new_items.append({"entityId": fid, "versionNumber": syn.restGET(f"/entity/{fid}")["versionNumber"]})
note(f"files: {counts}")

# 4. records ------------------------------------------------------------------
records_folder = find_or_create_folder(cfg["study"], "Records")
for rec, spec in cfg["records"].items():
    props = schemas[rec]["properties"]
    key = spec["key"]
    with open(spec["csv"]) as fh:
        new_rows = [{k: ("" if v == "[]" else v) for k, v in r.items() if k in props} for r in csv.DictReader(fh)]
    rid = None if DRY else child(records_folder, rec, ("recordset",))
    merged = {}
    if rid:
        for r in csv.DictReader(io.StringIO(download_csv(rid))):
            merged[tuple(r[k] for k in key)] = r
    before = len(merged)
    for r in new_rows:
        merged[tuple(r[k] for k in key)] = r
    cols = list(dict.fromkeys([c for r in merged.values() for c in r if c in props]))
    out = work / f"{rec}_records.csv"
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(merged.values())
    assert len(list(csv.DictReader(open(out)))) == len(merged)
    if DRY:
        note(f"records {rec}: would write {len(merged)} rows ({len(new_rows)} from {acc})")
        continue
    handle = str(multipart_upload_file(syn, str(out), content_type="text/csv"))
    if rid:
        e = syn.restGET(f"/entity/{rid}")
        n = e["versionNumber"]
        e.update({"dataFileHandleId": handle, "versionLabel": str(n + 1),
                  "versionComment": f"Add {acc} records"})
        syn.restPUT(f"/entity/{rid}?newVersion=true", json.dumps(e))
    else:
        rid = syn.restPOST("/entity", json.dumps({
            "concreteType": "org.sagebionetworks.repo.model.RecordSet", "name": rec,
            "parentId": records_folder, "dataFileHandleId": handle, "upsertKey": key}))["id"]
    bind(rid, rec)
    vs = validate_recordset(rid)
    note(f"records {rec}: {rid} rows {before} -> {len(merged)}; validation "
         f"{ {k: v for k, v in vs.items() if k.startswith(('number', 'total'))} }")

# 5. dataset ------------------------------------------------------------------
drows = list(csv.DictReader(open(mappings / acc / "dataset_annotations.csv")))
dtarget = target_annotations({d["field"]: d["value"] for d in drows if d["field"] != "(removed)"}, "NAMPortalDataset")
if not DRY:
    d = syn.restGET(f"/entity/{real_ds}")
    d["items"] = new_items
    syn.restPUT(f"/entity/{real_ds}", json.dumps(d))
    cur = syn.restGET(f"/entity/{real_ds}/annotations2")
    syn.restPUT(f"/entity/{real_ds}/annotations2",
                json.dumps({"id": real_ds, "etag": cur["etag"], "annotations": dtarget}))
    bind(real_ds, "NAMPortalDataset")
note(f"dataset {real_ds}: {len(new_items)} items -> new file versions; {len(dtarget)} NAMPortalDataset annotations; "
     f"bound to {sid('NAMPortalDataset')}")
(work / f"{acc}_apply_log.txt").write_text("\n".join(log) + "\n")
