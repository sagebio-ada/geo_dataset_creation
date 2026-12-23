"""Map GSE267139 (syn78434439) and GSE195688 (syn78434293) to the NAM Hub 4.0.0 templates.

One-time mapping used on 2026-11-16; kept as a record of how the annotations now
on those datasets were derived. It is read-only. Inputs in INPUT_DIR:
  - <synId>.json: the dataset's pre-4.0.0 state, i.e. {"dataset": <annotations>,
    "files": {<fileId>: {"name", "ann": <annotations>, ...}}}
  - <GSE>_samples.json: per-sample GEO SOFT fields (title, organism, extract
    protocol, characteristics)
  - GSE267139.soft: the full GEO SOFT text, for GSM -> sample-code lookup
CURATOR_DIR holds the Curator JSON generated from nam-hub-models (`just gen-curator`).

Writes OUT_DIR/<GSE>/{file_annotations,dataset_annotations,individual,biospecimen}.csv.

Usage: python map_chondrocyte_geo_to_namhub.py INPUT_DIR CURATOR_DIR OUT_DIR
"""
import collections
import csv
import json
import re
import sys
from pathlib import Path

import jsonschema

INP = Path(sys.argv[1])
CUR = Path(sys.argv[2])
OUT = Path(sys.argv[3])
STUDY = "syn74568095"
schemas = {p.stem: json.loads(p.read_text()) for p in CUR.glob("*.json")}

LEVEL1_COMMON = {"StudyId": STUDY, "FileFormat": "fastq", "LibraryLayout": "paired-end"}
READ = {"1": "R1", "2": "R2"}


def jl(v):
    return json.dumps(v, ensure_ascii=False) if isinstance(v, list) else ("" if v is None else str(v))


def doi_link(doi):
    """Store DOIs as resolvable links; the doi slot is a URI."""
    if not doi:
        return doi
    doi = doi.strip()
    return doi if doi.startswith("http") else f"https://doi.org/{doi}"


def errors(template, inst):
    s = schemas.get(template)
    if s is None:
        return [f"template {template} does not exist"]
    return sorted({f"{'/'.join(map(str, e.path)) or '(root)'}: {e.message[:120]}"
                   for e in jsonschema.Draft7Validator(s).iter_errors(inst)})


# ── per-dataset sample interpretation ───────────────────────────────────────

H9 = {"CellLine": "WA09 (H9)", "CellosaurusId": "CVCL_9773"}


def gse267139(s):
    """scRNA-seq of H9-derived cartilage time course + 2 fetal femur samples."""
    t = s["title"]
    base = {"BiospecimenId": s["code"], "SampleTitle": t}
    if t.startswith("E59"):
        epi = "epiphysis" in t
        return {**base, "IndividualId": "GSE267139-fetal-E59", "BiospecimenType": "primary cells",
                "Tissue": ["distal epiphysis of femur" if epi else "epiphyseal plate"],
                "CellType": [], "AgeAtCollection": 59, "AgeUnit": "days post-conception"}
    m = re.match(r"Human PSC-derived cartilage treated with (.+?)(?:_\d)?$", t)
    cond = m.group(1).replace(" followed by ", ", then ")
    weeks = sum(int(w) for w in re.findall(r"(\d+) weeks", cond))
    return {**base, "IndividualId": "WA09", "BiospecimenType": "in vitro differentiated cells",
            "Tissue": ["cartilage tissue"], "CellType": ["chondrocyte"], **H9,
            "CultureCondition": cond, "CultureDuration": weeks, "CultureDurationUnit": "weeks"}


def gse195688(s):
    t = s["title"]
    m = re.search(r"\[(.+)\]", t)
    if s["org"] == "Mus musculus":
        site = "distal" if "Distal" in t else "proximal"
        return {"BiospecimenId": f"Col10a1-mCherry-{site}-femur-E15.5", "SampleTitle": t,
                "IndividualId": f"Col10a1-mCherry-E15.5-pool-{site}", "BiospecimenType": "tissue",
                "Tissue": ["epiphyseal plate"], "CellType": [], "AgeAtCollection": 15.5,
                "AgeUnit": "days post-conception"}
    code = m.group(1)
    if "In-vivo" in t:
        return {"BiospecimenId": code, "SampleTitle": t, "IndividualId": "28743",
                "BiospecimenType": "primary cells",
                "Tissue": ["epiphysis" if "epiphyseal" in t else "epiphyseal plate"],
                "CellType": ["chondrocyte"]}
    agent = "BMP4" if "BMP" in t else "TGFB3"
    wk = re.search(r"-(\d+)w[BT]", code)
    out = {"BiospecimenId": code, "SampleTitle": t, "IndividualId": "WA09",
           "BiospecimenType": "in vitro differentiated cells", "Tissue": ["cartilage tissue"],
           "CellType": ["chondrocyte"], **H9, "CultureCondition": agent}
    if wk:
        out.update({"CultureDuration": int(wk.group(1)), "CultureDurationUnit": "weeks"})
    return out


DATASETS = {
    "GSE267139": {"syn": "syn78434439", "interp": gse267139},
    "GSE195688": {"syn": "syn78434293", "interp": gse195688},
}


def sample_codes_267139(samples):
    for s in samples:
        s["code"] = None
    soft = (INP / "GSE267139.soft").read_text(errors="replace")
    for s in samples:
        m = re.search(rf"/{s['gsm']}_(.+?)_(?:barcodes|features|matrix)", soft)
        s["code"] = m.group(1) if m else s["gsm"]


def file_row(acc, f, smeta, bios):
    a = f["ann"]
    g = lambda k: (a.get(k) or [""])[0]
    assay = g("assay")
    run, read = re.match(r"(SRR\d+)_(\d)\.fastq\.gz", f["name"]).groups()
    sc = acc == "GSE267139"
    if sc:
        template, proposed = "SingleCellRNASeqLevel1", None
        row_assay, src = "single-cell RNA-seq", "single cell"
        prep = "10x Chromium Single Cell 3' Gene Expression, version not reported"
        prep_note = "10x Chromium Single Cell Gene Expression (GEO)"
    elif assay == "RNA-seq":
        template, proposed = "BulkRNASeqLevel1", None
        row_assay, src = "RNA-seq", "bulk cells"
        prep_note = next((p for p in smeta["extract"] if re.search(r"NEBNext|Tru-?Seq|Kap", p)), "").strip()
        prep = ("NEBNext Ultra II RNA" if "NEBNext" in prep_note else
                "Illumina TruSeq" if re.search(r"Tru-?Seq", prep_note) else
                "KAPA" if "Kap" in prep_note else "Other")
    else:
        template, proposed = "BulkATACSeqLevel1", None
        row_assay, src, prep = "ATAC-seq", "bulk cells", "ATAC-seq (Buenrostro et al.)"
        prep_note = "PCR amplification and barcoding following Buenrostro et al., 2015 (GEO)"
    platform = g("platform")
    row = {**LEVEL1_COMMON, "Filename": f["name"], "Md5": g("md5"), "Assay": row_assay,
           "BiospecimenId": [bios["BiospecimenId"]], "NucleicAcidSource": src,
           "LibraryPreparationMethod": prep, "ReadIndicator": READ[read],
           "SequencingPlatform": platform}
    return template, proposed, row, {"run": run, "prep_note": prep_note}


def main():
    report = []
    for acc, cfg in DATASETS.items():
        syn = cfg["syn"]
        d = json.load(open(INP / f"{syn}.json"))
        samples = json.load(open(INP / f"{acc}_samples.json"))
        if acc == "GSE267139":
            sample_codes_267139(samples)
        by_gsm = {s["gsm"]: s for s in samples}
        bios = {s["gsm"]: cfg["interp"](s) for s in samples}
        out = OUT / acc
        out.mkdir(parents=True, exist_ok=True)

        # records
        species = {s["gsm"]: s["org"] for s in samples}
        inds = {}
        for gsm, b in bios.items():
            i = b["IndividualId"]
            if i == "WA09":
                rec = {"Sex": "Female", "_kind": "donor of the WA09 (H9) hESC line"}
            elif "mCherry" in i:
                rec = {"Sex": "Unknown", "Genotype": "Col10a1-mCherry reporter",
                       "_kind": "pooled E15.5 mouse embryos"}
            else:
                rec = {"Sex": "Unknown", "_kind": "human fetal donor"}
            inds.setdefault(i, {"StudyId": STUDY, "IndividualId": i, "Species": species[gsm], **rec})
        with open(out / "individual.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, ["StudyId", "IndividualId", "Species", "Sex", "Strain", "Genotype", "_kind"])
            w.writeheader(); w.writerows(inds.values())
        BCOLS = ["StudyId", "GSM", "BiospecimenId", "IndividualId", "BiospecimenType", "Tissue",
                 "CellType", "CellLine", "CellosaurusId", "CultureCondition", "CultureDuration",
                 "CultureDurationUnit", "AgeAtCollection", "AgeUnit", "SampleTitle"]
        brow = [{"StudyId": STUDY, "GSM": gsm, **b} for gsm, b in bios.items()]
        with open(out / "biospecimen.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, BCOLS, extrasaction="ignore")
            w.writeheader()
            w.writerows({k: jl(v) for k, v in r.items()} for r in brow)

        # files
        rows, errs = [], collections.Counter()
        for sid, f in sorted(d["files"].items(), key=lambda x: x[1]["name"]):
            gsm = f["ann"]["sample_id"][0]
            template, proposed, row, extra = file_row(acc, f, by_gsm[gsm], bios[gsm])
            e = errors(template, row)
            for x in e:
                errs[(template, x)] += 1
            rows.append({"syn_id": sid, "template": proposed or template,
                         "validated_against": template, **{k: jl(v) for k, v in row.items()},
                         "run": extra["run"], "library_prep_reported": extra["prep_note"],
                         "validation_errors": " | ".join(e),
                         "old_keys_to_remove": ";".join(sorted(f["ann"]))})
        cols = ["syn_id", "template", "validated_against", "StudyId", "Filename", "Md5", "Assay",
                "FileFormat", "BiospecimenId", "NucleicAcidSource", "LibraryPreparationMethod",
                "library_prep_reported", "ReadIndicator", "LibraryLayout", "SequencingPlatform",
                "run", "validation_errors", "old_keys_to_remove"]
        with open(out / "file_annotations.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(rows)

        # records validation
        rec_errs = collections.Counter()
        for i in inds.values():
            for x in errors("Individual", {k: v for k, v in i.items() if not k.startswith("_") and v}):
                rec_errs[("Individual", x)] += 1
        for b in brow:
            inst = {k: v for k, v in b.items() if k != "GSM" and v not in (None, "", [])}
            for x in errors("Biospecimen", inst):
                rec_errs[("Biospecimen", x)] += 1

        # dataset
        cur = {k: [x for x in v if x != ""] for k, v in d["dataset"].items()}
        cv = lambda k: (cur.get(k) or [None])[0]
        human_only = all(s["org"] == "Homo sapiens" for s in samples)
        mt = sorted({r["Assay"] for r in rows})  # union of file-level Assay
        ds = {"Title": cv("title"), "Description": cv("description"), "AlternateName": [acc],
              "StudyId": STUDY, "Creator": cur["creator"], "Funder": ["NCATS"],
              "AccessType": "Open", "DataStatus": "data fully available", "AnnotationStatus": "annotation not started", "License": "UNKNOWN",
              "DataType": cur["dataType"], "MeasurementTechnique": mt,
              "Species": sorted({s["org"] for s in samples}),
              "Format": sorted({r["FileFormat"] for r in rows}),
              "DiseaseFocus": ["Musculoskeletal disorders"],
              "AgeGroup": ["Prenatal"],
              "IndividualCount": len(inds), "SpecimenCount": len(samples),
              "Keywords": cur.get("keywords"), "Subject": cur.get("subject"),
              "YearProcessed": int(cv("yearProcessed")), "Hosting": "external-download",
              "Repository": "GEO", "ExternalRepositoryUri": f"geo:{acc}",
              "Citation": cv("citation"), "Doi": doi_link(cv("doi"))}
        ds = {k: v for k, v in ds.items() if v not in (None, [], "")}
        ds_errs = errors("NAMPortalDataset", ds)
        notes = {
            "Funder": "Studies table (syn75404711): study syn74568095 is NCATS-funded (UM1TR006047)",
            "AccessType": "Public GEO series", "DataStatus": "Public on GEO; files linked from ENA", "AnnotationStatus": "Calculated: files are uploaded, but no Curator task covers the dataset folder yet (the study's only tasks are Landscape tasks)", "License": "No license stated on GEO",
            "MeasurementTechnique": "Calculated from the Assay of every file; was " + ", ".join(cur.get("measurementTechnique", [])),
            "DiseaseFocus": "Study's disease area in the Studies table (syn75404711)",
            "AgeGroup": "Fetal and embryonic donors; the WA09 line's donor has no age group",
            "IndividualCount": f"Was {cv('individualCount')} (one per GSM); now distinct individuals: " + ", ".join(inds),
            "Hosting": "Files are ExternalFileHandles pointing at ENA FASTQs",
            "Format": "Calculated from the FileFormat of every file in the dataset",
            "Doi": "Stored as a https://doi.org/ link because the Doi field is a URI", "Citation": "",
        }
        drows = []
        sch = schemas["NAMPortalDataset"]
        for k in sch["properties"]:
            ck = k[0].lower() + k[1:]
            drows.append({"field": k, "required": "yes" if k in sch["required"] else "",
                          "value": jl(ds.get(k)), "current_key": ck if ck in cur else "",
                          "current_value": jl(cur[ck][0] if len(cur.get(ck, [])) == 1 else cur.get(ck) or ""),
                          "note": notes.get(k, "")})
        for ck in sorted(cur):
            if ck[0].upper() + ck[1:] not in sch["properties"] and cur[ck]:
                drows.append({"field": "(removed)", "required": "", "value": "", "current_key": ck,
                              "current_value": jl(cur[ck][0] if len(cur[ck]) == 1 else cur[ck]),
                              "note": {"downloadType": "Not in schema; Hosting replaces it",
                                       "conditionsOfAccess": "\"No restriction\" repeats AccessType"}.get(ck, "Not in schema")})
        with open(out / "dataset_annotations.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, list(drows[0])); w.writeheader(); w.writerows(drows)

        report.append({"acc": acc, "syn": syn, "files": len(rows),
                       "templates": collections.Counter(r["template"] for r in rows),
                       "file_errors": errs, "record_errors": rec_errs, "dataset_errors": ds_errs,
                       "individuals": inds, "n_bios": len(brow),
                       "old_keys": collections.Counter(k for f in d["files"].values() for k in f["ann"])})
    json.dump([{**r, "templates": dict(r["templates"]),
                "file_errors": [[*k, v] for k, v in r["file_errors"].items()],
                "record_errors": [[*k, v] for k, v in r["record_errors"].items()],
                "old_keys": dict(r["old_keys"])} for r in report],
              open(OUT / "mapping_report.json", "w"), indent=1, default=str)
    for r in report:
        print("=====", r["acc"], r["syn"], r["files"], "files", dict(r["templates"]))
        print(" individuals:", {k: v["_kind"] for k, v in r["individuals"].items()}, " biospecimens:", r["n_bios"])
        print(" file errors:"); [print("   ", v, "x", t, e) for (t, e), v in r["file_errors"].items()]
        print(" record errors:"); [print("   ", v, "x", t, e) for (t, e), v in r["record_errors"].items()]
        print(" dataset errors:", r["dataset_errors"])


main()
