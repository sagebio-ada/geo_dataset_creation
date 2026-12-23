"""map_gse274451_to_namhub.py

Map GSE274451 (CCHMC pediatric IBD multiome, Synapse folder syn78404761) to
the draft NAMHub templates in sagebio-ada/nam-hub-models PR #18:

  Files    SingleCellATACSeqLevel2      44 x  GSM*_atac_fragments.tsv.gz
           SingleCellATACSeqLevel3and4  snATAC Seurat object, ATAC DESeq2 results
           SingleCellRNASeqLevel3and4   RNA DESeq2 results
           MultiomeLevel3and4   multiome Seurat object
           SupportingFile       readme.txt, metadata_donor_sample.xlsx
  Records  Individual (34 donors), IBDDiagnosis (34), Treatment (34),
           Biospecimen (44 + 1 parent for the ADL0004-R replicate pair)

GEO SOFT metadata is the source of truth for sample fields.  Treatment comes
from the study's donor/sample spreadsheet (Table S4, in the dataset), which is
also cross-checked against GEO.  Every row is validated against the
Curator JSON schemas generated from the PR branch (`just gen-curator`).

READ-ONLY: nothing is written to Synapse.  Output goes to --out as CSVs plus a
validation report, for review before any annotations are applied.

Usage
-----
  python3 scripts/map_gse274451_to_namhub.py \\
      --curator-dir ../nam-hub-models/project/curator \\
      --token <GEO reviewer token> --study-id <NAMHub study ID> --out mapping/
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

import jsonschema
import requests
import synapseclient

sys.path.insert(0, str(Path(__file__).resolve().parent))
from upload_private_geo_dataset import DONOR_ID_REGEX, GEO_SOFT_URL  # noqa: E402

ACCESSION = "GSE274451"
FOLDER = "syn78404761"

# --- Facts from the GEO sample records (identical for all 44 samples) -------
# !Sample_instrument_model = Illumina NovaSeq 6000
# !Sample_data_processing  = Cell Ranger ARC 2.0.0, 10x pre-built hg38 2020-A;
#                            downstream QC/analysis in R 4.2.3 with Seurat v5
SEQ = {
    "SequencingPlatform": "Illumina NovaSeq 6000",
    # Not stated in GEO; 10x Multiome libraries are sequenced paired-end.
    "LibraryLayout": "paired-end",
    "GenomicReference": "GRCh38",
}
CELLRANGER = {
    "WorkflowName": "Cell Ranger ARC",
    "WorkflowVersion": "2.0.0",
    "WorkflowLink": "https://www.10xgenomics.com/support/software/cell-ranger-arc",
}
SEURAT = {"WorkflowName": "Seurat", "WorkflowVersion": "5"}  # GEO says "Seurat v5" only
DESEQ2 = {"WorkflowName": "DESeq2", "WorkflowVersion": "Not reported"}

# --- GEO value -> schema value --------------------------------------------
DIAGNOSIS = {"Crohn's disease": "Crohn's disease", "Ulcerative colitis": "Ulcerative colitis"}
TISSUE = {"Terminal Ileum": "terminal ileum", "Rectum": "rectum"}
ENDOSCOPIC = {"non-inflamed": "not inflamed", "inflamed": "inflamed"}
SEX = {"Male": "Male", "Female": "Female"}
AILD = {"None": ["No"], "AIH": ["Autoimmune hepatitis"],
        "PSC": ["Primary sclerosing cholangitis"], "unknown": ["Not reported"]}
RESPONSE = {"Yes": "Responder", "No": "Non-responder"}
# From the GEO extraction protocol.
RESPONSE_CRITERIA = ("Endoscopic remission: SES-CD 0-2 (Crohn's disease) or "
                     "Mayo endoscopic score 0 (ulcerative colitis)")
TNFI = {"Adalimumab", "Infliximab"}
XLSX = "GSE274451_IBD_multiome_metadata_donor_sample.xlsx"


def read_donor_sheet(path: str) -> dict[str, dict]:
    """Donor rows from sheet '(A) Donor Metadata' of the Table S4 spreadsheet."""
    import openpyxl
    rows = list(openpyxl.load_workbook(path, read_only=True)["(A) Donor Metadata"]
                .iter_rows(values_only=True))
    header = [str(h).strip() for h in rows[0]]
    return {r[0]: dict(zip(header, r)) for r in rows[1:] if r[0]}


def fetch_samples(token: str) -> list[dict]:
    """Parse every GSM block of the series' SOFT text into a dict."""
    r = requests.get(GEO_SOFT_URL, params={
        "acc": ACCESSION, "targ": "gsm", "form": "text", "view": "full", "token": token,
    }, timeout=60)
    r.raise_for_status()
    samples = []
    for block in r.text.split("^SAMPLE = ")[1:]:
        s: dict = {"gsm": block.split("\n", 1)[0].strip()}
        for line in block.splitlines():
            if line.startswith("!Sample_title"):
                s["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1"):
                k, _, v = line.split("=", 1)[1].strip().partition(":")
                s[k.strip().lower()] = v.strip()
        samples.append(s)
    return samples


def build(samples: list[dict], files: dict[str, dict], study_id: str, donors: dict[str, dict]):
    """Return (file_rows, individuals, diagnoses, treatments, biospecimens, warnings)."""
    individuals, diagnoses, treatments, biospecimens, warnings = {}, {}, {}, [], []
    for s in samples:
        bid = s["title"].removeprefix("Multiome ").strip()     # ADL0001-TI
        donor = re.search(DONOR_ID_REGEX, s["title"]).group(1)  # ADL0001
        s["biospecimen_id"] = bid
        individuals[donor] = {
            "StudyId": study_id, "IndividualId": donor, "Species": "Homo sapiens",
            "Sex": SEX[s["sex"]], "Ethnicity": s["ethnicity"],
            "ReportedAncestry": s["reported ancestry"],
        }
        diagnoses[donor] = {
            "StudyId": study_id, "IndividualId": donor,
            "Diagnosis": DIAGNOSIS[s["disease"]], "Aild": AILD[s["aild"]],
        }
        d = donors[donor]
        # Cross-check GEO against the spreadsheet
        checks = [("sex", s["sex"], d["Sex"]),
                  ("disease", s["disease"][0] + ("D" if s["disease"].startswith("C") else "C"), d["Disease"]),
                  ("age", int(s["age"].replace("yo", "")), d["Age  (yrs)"]),
                  ("aild", {"None": "No", "AIH": "Yes", "PSC": "Yes", "unknown": "U"}[s["aild"]], d["AILD"])]
        warnings += [f"{bid}: GEO {k}={g!r} vs spreadsheet {x!r}" for k, g, x in checks if g != x]
        t = {"StudyId": study_id, "IndividualId": donor,
             "TherapeuticAgent": d["Therapeutic"],
             "TherapeuticResponse": RESPONSE[d["Therapeutic Response"]],
             "TherapeuticResponseCriteria": RESPONSE_CRITERIA}
        if d["Therapeutic"] in TNFI and isinstance(d.get("Most Recent TNFi Level"), (int, float)):
            t["TherapeuticDrugLevel"] = float(d["Most Recent TNFi Level"])
            t["TherapeuticDrugLevelUnit"] = "ug/mL"
        treatments[donor] = t
        biospecimens.append({
            "StudyId": study_id, "BiospecimenId": bid, "IndividualId": donor,
            "BiospecimenType": "tissue",  # endoscopic biopsies
            "Tissue": [TISSUE[s["tissue"]]],
            "AgeAtCollection": float(s["age"].replace("yo", "").strip()), "AgeUnit": "years",
            "EndoscopicStatus": ENDOSCOPIC[s["endoscopic status"]],
            "SampleTitle": s["title"], "_GSM": s["gsm"],
        })

    # Replicate libraries (e.g. ADL0004-R-1, -R-2: same biopsy collection,
    # separate nuclei preparations) become children of one parent biospecimen.
    replicate_group = {}
    for b in list(biospecimens):
        if m := re.fullmatch(r"(.+-(?:TI|R))-\d+", b["BiospecimenId"]):
            parent = m.group(1)
            b["ParentBiospecimenId"] = [parent]
            replicate_group[b["BiospecimenId"]] = parent
            if parent not in {x["BiospecimenId"] for x in biospecimens}:
                biospecimens.append({k: v for k, v in b.items()
                                     if k not in ("SampleTitle", "_GSM", "ParentBiospecimenId")}
                                    | {"BiospecimenId": parent})

    all_bids = sorted(b["BiospecimenId"] for b in biospecimens if b.get("_GSM"))
    by_gsm = {s["gsm"]: s for s in samples}
    fragment_ids = sorted(f["id"] for n, f in files.items() if n.endswith("_atac_fragments.tsv.gz"))

    rows = []
    for name, f in sorted(files.items()):
        base = {"StudyId": study_id, "Filename": name, "Md5": f["md5"], **SEQ}
        if m := re.match(r"(GSM\d+)_.*_atac_fragments\.tsv\.gz$", name):
            tmpl, ann = "SingleCellATACSeqLevel2", {
                **base, **CELLRANGER, "Assay": "single-nucleus ATAC-seq", "FileFormat": "tsv",
                "BiospecimenId": [by_gsm[m.group(1)]["biospecimen_id"]],
            }
            if grp := replicate_group.get(by_gsm[m.group(1)]["biospecimen_id"]):
                ann["TechnicalReplicateGroup"] = grp
        elif name.endswith("_multiome_Seurat_object.rds"):
            tmpl, ann = "MultiomeLevel3and4", {
                **base, **SEURAT, "FileFormat": "Seurat Object",
                "Assay": ["single-nucleus RNA-seq", "single-nucleus ATAC-seq"],
                "BiospecimenId": all_bids, "ParentFileId": fragment_ids,
            }
        elif name.endswith("_snATAC_Seurat_object.rds"):
            tmpl, ann = "SingleCellATACSeqLevel3and4", {
                **base, **SEURAT, "FileFormat": "Seurat Object", "Assay": "single-nucleus ATAC-seq",
                "BiospecimenId": all_bids, "ParentFileId": fragment_ids,
            }
        elif "DESeq2" in name and "_ATAC_" in name:
            tmpl, ann = "SingleCellATACSeqLevel3and4", {
                **base, **DESEQ2, "FileFormat": "tsv", "Assay": "single-nucleus ATAC-seq",
                "BiospecimenId": all_bids,
            }
        elif "DESeq2" in name and "_RNA_" in name:
            # A DE results table isn't a matrix, so MatrixType is left unset.
            tmpl, ann = "SingleCellRNASeqLevel3and4", {
                **base, **DESEQ2, "FileFormat": "tsv", "Assay": "single-nucleus RNA-seq",
                "BiospecimenId": all_bids,
            }
        elif name.endswith("_readme.txt"):
            tmpl, ann = "SupportingFile", {
                "StudyId": study_id, "Filename": name, "Md5": f["md5"],
                "FileFormat": "txt", "SupportingFileType": "README",
            }
        elif name == XLSX:
            tmpl, ann = "SupportingFile", {
                "StudyId": study_id, "Filename": name, "Md5": f["md5"],
                "FileFormat": "excel", "SupportingFileType": "Sample or clinical metadata table",
            }
        else:
            tmpl, ann = None, {}
        rows.append({"syn_id": f["id"], "filename": name, "template": tmpl, "annotations": ann})
    return (rows, list(individuals.values()), list(diagnoses.values()),
            list(treatments.values()), biospecimens, warnings)


def validate(curator_dir: Path, template: str, record: dict) -> list[str]:
    schema = json.loads((curator_dir / f"{template}.json").read_text())
    v = jsonschema.Draft7Validator(schema)
    clean = {k: val for k, val in record.items() if not k.startswith("_")}
    return [f"{'/'.join(map(str, e.path)) or '(record)'}: {e.message[:160]}"
            for e in v.iter_errors(clean)]


def write_csv(path: Path, rows: list[dict]) -> None:
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: json.dumps(v) if isinstance(v, (list, dict)) else v for k, v in r.items()})


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--curator-dir", required=True, type=Path)
    ap.add_argument("--token", required=True, help="GEO reviewer token")
    ap.add_argument("--study-id", default="TBD", help="NAMHub Studies table ID for this study")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    syn = synapseclient.login(silent=True)
    files = {}
    for c in syn.getChildren(FOLDER, includeTypes=["file"]):
        e = syn.get(c["id"], downloadFile=False)
        files[e.name] = {"id": e.id, "md5": e._file_handle["contentMd5"]}

    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        donors = read_donor_sheet(syn.get(files[XLSX]["id"], downloadLocation=tmp).path)
    rows, inds, dxs, txs, bios, warnings = build(fetch_samples(args.token), files, args.study_id, donors)

    report = [f"GEO vs spreadsheet mismatches: {len(warnings)}"] + [f"  {w}" for w in warnings]
    for tmpl, recs, key in [("Individual", inds, "IndividualId"),
                            ("IBDDiagnosis", dxs, "IndividualId"),
                            ("Treatment", txs, "IndividualId"),
                            ("Biospecimen", bios, "BiospecimenId")]:
        errs = {r[key]: validate(args.curator_dir, tmpl, r) for r in recs}
        bad = {k: e for k, e in errs.items() if e}
        report.append(f"{tmpl}: {len(recs)} records, {len(bad)} invalid")
        report += [f"  {k}: {e}" for k, e in bad.items()]
    for r in rows:
        r["errors"] = validate(args.curator_dir, r["template"], r["annotations"]) if r["template"] else []
    for tmpl in sorted({r["template"] for r in rows if r["template"]}):
        rs = [r for r in rows if r["template"] == tmpl]
        bad = [r for r in rs if r["errors"]]
        report.append(f"{tmpl}: {len(rs)} files, {len(bad)} invalid")
        report += [f"  {r['filename']}: {r['errors']}" for r in bad]
    untemplated = [r["filename"] for r in rows if not r["template"]]
    report.append(f"No template: {untemplated}")

    write_csv(args.out / "individual.csv", inds)
    write_csv(args.out / "ibd_diagnosis.csv", dxs)
    write_csv(args.out / "treatment.csv", txs)
    write_csv(args.out / "biospecimen.csv", bios)
    write_csv(args.out / "file_annotations.csv",
              [{"syn_id": r["syn_id"], "template": r["template"], **r["annotations"]} for r in rows])
    (args.out / "validation_report.txt").write_text("\n".join(report) + "\n")
    print("\n".join(report))
    print(f"\nWrote CSVs and validation_report.txt to {args.out}")


if __name__ == "__main__":
    main()
