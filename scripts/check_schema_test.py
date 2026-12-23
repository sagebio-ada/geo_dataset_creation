"""Report Synapse's schema validation results for the schema-binding test folders."""
import json
import sys

import synapseclient

ROOT_PARENT, ROOT_NAME = "syn74360405", "schema-binding-test-4.0.0"
syn = synapseclient.login(silent=True)


def kids(parent):
    return list(syn.getChildren(parent, includeTypes=["folder", "file", "recordset", "dataset"]))


root = next(c["id"] for c in kids(ROOT_PARENT) if c["name"] == ROOT_NAME)
print("root", root)
for ds_folder in kids(root):
    print(f"\n== {ds_folder['name']} ({ds_folder['id']})")
    for c in kids(ds_folder["id"]):
        t = c["type"].split(".")[-1]
        if t == "Folder":
            b = syn.restGET(f"/entity/{c['id']}/schema/binding")["jsonSchemaVersionInfo"]["$id"]
            st = syn.restGET(f"/entity/{c['id']}/schema/validation/statistics")
            print(f"  folder {c['name']:28} {b:48} total={st.get('totalNumberOfChildren')} "
                  f"valid={st.get('numberOfValidChildren')} invalid={st.get('numberOfInvalidChildren')} "
                  f"unknown={st.get('numberOfUnknownChildren')}")
            if st.get("numberOfInvalidChildren"):
                inv = syn.restPOST(f"/entity/{c['id']}/schema/validation/invalid", json.dumps({"containerId": c["id"]}))
                for r in inv.get("page", [])[:3]:
                    print("     invalid:", r["objectId"], r.get("validationErrorMessage"), r.get("allValidationMessages", [])[:3])
        elif t == "RecordSet":
            e = syn.restGET(f"/entity/{c['id']}")
            b = syn.restGET(f"/entity/{c['id']}/schema/binding")["jsonSchemaVersionInfo"]["$id"]
            vs = e.get("validationSummary") or {}
            print(f"  recordset {c['name']:25} {b:48} total={vs.get('totalNumberOfChildren')} "
                  f"valid={vs.get('numberOfValidChildren')} invalid={vs.get('numberOfInvalidChildren')} "
                  f"unknown={vs.get('numberOfUnknownChildren')}")
        elif t == "Dataset":
            b = syn.restGET(f"/entity/{c['id']}/schema/binding")["jsonSchemaVersionInfo"]["$id"]
            try:
                v = syn.restGET(f"/entity/{c['id']}/schema/validation")
                msg = "valid" if v["isValid"] else f"INVALID: {v.get('validationErrorMessage')} {v.get('allValidationMessages', [])[:5]}"
            except Exception as e:
                msg = f"no result yet ({str(e)[:60]})"
            items = len(syn.restGET(f"/entity/{c['id']}").get("items", []))
            print(f"  dataset {c['id']} {c['name']:30} {b:48} items={items} {msg}")
        else:
            print("  other", c["id"], c["name"], t)
