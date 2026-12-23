"""Set up a schema-binding test for GSE274451, GSE267139 and GSE195688 in the NAM Hub admin project.

Under TEST-content (syn74360405)/schema-binding-test-4.0.0/<GSE>/ it creates:
  - one folder per file template, bound to test.namhub-<Template>-4.0.0, holding
    new File entities that point at the SAME ENA external file handles as the
    real files (nothing is downloaded or uploaded), annotated with the mapped
    PascalCase annotations;
  - RecordSets from the mapped record CSVs, bound to their schemas;
  - a test Dataset pointing at the new File entities, bound to NAMPortalDataset
    and annotated with the mapped dataset annotations.

Real files, datasets and collections are not modified. Re-running finds existing
entities by name instead of creating duplicates.

Used on 2026-11-16 to test the 4.0.0 schemas registered in the test.namhub org.

Usage: python setup_schema_test.py MAPPINGS_DIR CURATOR_DIR GSE274451_RECORDS_DIR [--dry-run]
"""
import csv
import json
import sys
from pathlib import Path

import synapseclient
from synapseclient.core.upload.multipart_upload import multipart_upload_file

TEST_PARENT = "syn74360405"          # TEST-content in ComplementARIE-NAMHub-Admin
ROOT_NAME = "schema-binding-test-4.0.0"
ORG, VERSION = "test.namhub", "4.0.0"
KEYS = {"Individual": ["StudyId", "IndividualId"], "Biospecimen": ["StudyId", "BiospecimenId"],
        "IBDDiagnosis": ["StudyId", "IndividualId", "Diagnosis"],
        "Treatment": ["StudyId", "IndividualId", "TherapeuticAgent"]}

mappings, curator, gse274451_records = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
# accession -> real Dataset, record CSVs, and the real folder whose ACL a private copy must reuse
DATASETS = {
    "GSE274451": {"dataset": "syn78405056", "acl_from": "syn78404761",
                  "records": {"Individual": gse274451_records / "individual.csv",
                              "IBDDiagnosis": gse274451_records / "ibd_diagnosis.csv",
                              "Treatment": gse274451_records / "treatment.csv",
                              "Biospecimen": gse274451_records / "biospecimen.csv"}},
    "GSE267139": {"dataset": "syn78434439", "acl_from": None,
                  "records": {r: mappings / "GSE267139" / f"{r.lower()}.csv" for r in ("Individual", "Biospecimen")}},
    "GSE195688": {"dataset": "syn78434293", "acl_from": None,
                  "records": {r: mappings / "GSE195688" / f"{r.lower()}.csv" for r in ("Individual", "Biospecimen")}},
}
DRY = "--dry-run" in sys.argv
syn = synapseclient.login(silent=True)
schemas = {p.stem: json.loads(p.read_text()) for p in curator.glob("*.json")}


def schema_id(template):
    return f"{ORG}-{template}-{VERSION}"


def child(parent, name, ctype):
    if parent.startswith("<"):  # parent only exists in a dry run
        return None
    for c in syn.getChildren(parent, includeTypes=["folder", "file", "recordset", "dataset"]):
        if c["name"] == name:
            assert c["type"].endswith(ctype), (name, c["type"])
            return c["id"]
    return None


def create(parent, name, ctype, **extra):
    existing = child(parent, name, ctype)
    if existing:
        return existing, False
    if DRY:
        return f"<new {ctype} {name}>", True
    body = {"concreteType": f"org.sagebionetworks.repo.model.{ctype}", "name": name, "parentId": parent, **extra}
    if ctype == "Folder":
        body["concreteType"] = "org.sagebionetworks.repo.model.Folder"
    return syn.restPOST("/entity", json.dumps(body))["id"], True


def bind(entity_id, template):
    if DRY:
        return
    syn.restPUT(f"/entity/{entity_id}/schema/binding",
                json.dumps({"entityId": entity_id, "schema$id": schema_id(template)}))


def typed(value, prop):
    """Annotation value list and type for one schema property."""
    vals = value if isinstance(value, list) else [value]
    kind = prop.get("type")
    item = prop.get("items", {}).get("type") if kind == "array" else kind
    if item == "integer":
        return {"type": "LONG", "value": [str(int(v)) for v in vals]}
    if item == "number":
        return {"type": "DOUBLE", "value": [str(float(v)) for v in vals]}
    if item == "boolean":
        return {"type": "BOOLEAN", "value": [str(bool(v)).lower() for v in vals]}
    return {"type": "STRING", "value": [str(v) for v in vals]}


def set_annotations(entity_id, ann, template):
    props = schemas[template]["properties"]
    payload = {k: typed(v, props[k]) for k, v in ann.items() if k in props and v not in ("", None, [])}
    if DRY:
        return payload
    cur = syn.restGET(f"/entity/{entity_id}/annotations2")
    syn.restPUT(f"/entity/{entity_id}/annotations2",
                json.dumps({"id": entity_id, "etag": cur["etag"], "annotations": payload}))
    return payload


def parse(cell):
    return json.loads(cell) if cell.startswith("[") else cell


report = []
root, _ = create(TEST_PARENT, ROOT_NAME, "Folder")
for acc, cfg in DATASETS.items():
    real_ds = cfg["dataset"]
    ds_folder, made_folder = create(root, acc, "Folder")
    if cfg["acl_from"] and not DRY:
        # Private data: give the test folder the real folder's ACL before anything goes in it.
        src_acl = syn.restGET(f"/entity/{cfg['acl_from']}/acl")
        if syn.restGET(f"/entity/{ds_folder}/benefactor")["id"] == ds_folder:
            cur = syn.restGET(f"/entity/{ds_folder}/acl")
            cur["resourceAccess"] = src_acl["resourceAccess"]
            syn.restPUT(f"/entity/{ds_folder}/acl", json.dumps(cur))
        else:
            try:
                syn.restPOST(f"/entity/{ds_folder}/acl",
                             json.dumps({"id": ds_folder, "resourceAccess": src_acl["resourceAccess"]}))
            except Exception as e:
                if made_folder:
                    syn.restDELETE(f"/entity/{ds_folder}")
                print(f"SKIP {acc}: could not restrict access on its test folder ({e})")
                continue
        assert syn.restGET(f"/entity/{ds_folder}/benefactor")["id"] == ds_folder
    real_files = {}
    for it in syn.restGET(f"/entity/{real_ds}")["items"]:
        e = syn.restGET(f"/entity/{it['entityId']}/version/{it['versionNumber']}")
        real_files[it["entityId"]] = e
    rows = list(csv.DictReader(open(mappings / acc / "file_annotations.csv")))
    new_items, n_new = [], 0
    for template in sorted({r["template"] for r in rows}):
        tfolder, _ = create(ds_folder, template, "Folder")
        bind(tfolder, template)
        for r in (x for x in rows if x["template"] == template):
            src = real_files[r["syn_id"]]
            fid, made = create(tfolder, src["name"], "FileEntity", dataFileHandleId=src["dataFileHandleId"])
            n_new += made
            ann = {k: parse(v) for k, v in r.items()}
            set_annotations(fid, ann, template)
            if not DRY:
                new_items.append({"entityId": fid, "versionNumber": syn.restGET(f"/entity/{fid}")["versionNumber"]})
    # records
    rec_ids = {}
    for rec, src in cfg["records"].items():
        key = KEYS[rec]
        props = schemas[rec]["properties"]
        with open(src) as fh:
            rr = list(csv.DictReader(fh))
        cols = [c for c in rr[0] if c in props]
        out = gse274451_records.parent / f"{acc}_{rec}_recordset.csv"
        with open(out, "w", newline="") as fh:
            w = csv.DictWriter(fh, cols, extrasaction="ignore")
            w.writeheader()
            for r in rr:
                w.writerow({c: ("" if r.get(c) in (None, "[]") else r[c]) for c in cols})
        name = f"{acc} {rec}"
        existing = child(ds_folder, name, "RecordSet")
        if existing:
            rid = existing
        elif DRY:
            rid = f"<new RecordSet {name}>"
        else:
            handle = multipart_upload_file(syn, str(out), content_type="text/csv")
            rid = syn.restPOST("/entity", json.dumps({
                "concreteType": "org.sagebionetworks.repo.model.RecordSet", "name": name,
                "parentId": ds_folder, "dataFileHandleId": str(handle), "upsertKey": key}))["id"]
        bind(rid, rec)
        rec_ids[rec] = (rid, len(rr), cols)
        out.unlink()
    # dataset
    drows = list(csv.DictReader(open(mappings / acc / "dataset_annotations.csv")))
    dann = {d["field"]: parse(d["value"]) for d in drows if d["field"] != "(removed)" and d["value"]}
    ds_name = f"{acc} (schema test {VERSION})"
    ds_id = child(ds_folder, ds_name, "Dataset")
    if not ds_id and not DRY:
        ds_id = syn.restPOST("/entity", json.dumps({
            "concreteType": "org.sagebionetworks.repo.model.table.Dataset", "name": ds_name,
            "parentId": ds_folder, "items": new_items}))["id"]
    elif ds_id and not DRY:
        d = syn.restGET(f"/entity/{ds_id}")
        d["items"] = new_items
        syn.restPUT(f"/entity/{ds_id}", json.dumps(d))
    if ds_id:
        bind(ds_id, "NAMPortalDataset")
        payload = set_annotations(ds_id, dann, "NAMPortalDataset")
    report.append({"acc": acc, "folder": ds_folder, "files": len(rows), "new_files": n_new,
                   "templates": sorted({r["template"] for r in rows}), "records": rec_ids,
                   "dataset": ds_id, "dataset_fields": len(dann)})

print(json.dumps({"root": root, "dry_run": DRY, "datasets": report}, indent=1, default=str))
