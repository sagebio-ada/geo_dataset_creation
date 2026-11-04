from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import pandas as pd
import yaml

from geo_synapse.ena import map_assay

_ASSAY_TO_DATA_TYPE: Dict[str, str] = {
    # Transcriptomics → gene expression
    "RNA-seq": "gene expression",
    "single-cell RNA-seq": "gene expression",
    "single-nucleus RNA-seq": "gene expression",
    "miRNA-seq": "gene expression",
    "lncRNA-seq": "gene expression",
    "ISO-seq": "gene expression",
    "ribo-seq": "gene expression",
    "shRNA-seq": "gene expression",
    "spatial transcriptomics": "gene expression",
    "RNA array": "gene expression",
    "miRNA array": "gene expression",
    # Chromatin / epigenomics → chromatin activity
    "ATAC-seq": "chromatin activity",
    "single cell ATAC-seq": "chromatin activity",
    "ChIP-seq": "chromatin activity",
    "HI-C": "chromatin activity",
    "CUT&RUN": "chromatin activity",
    "NOMe-seq": "chromatin activity",
    "bisulfite sequencing": "chromatin activity",
    "methylation array": "chromatin activity",
    "scCGI-seq": "chromatin activity",
    # DNA sequencing → genomic variants
    "whole genome sequencing": "genomic variants",
    "whole exome sequencing": "genomic variants",
    "next generation targeted sequencing": "genomic variants",
    "SNP array": "genomic variants",
    "T cell receptor repertoire sequencing": "nucleic acid sequence record",
    # Protein / immunoassay
    "immunoassay": "immunoassay",
    "ELISA": "immunoassay",
    "sandwich ELISA": "immunoassay",
    "proximity extension assay": "immunoassay",
    "RPPA": "proteomics",
    "mass spectrometry": "proteomics",
    "liquid chromatography/mass spectrometry": "proteomics",
    "liquid chromatography/tandem mass spectrometry": "proteomics",
    "ultra high-performance liquid chromatography/tandem mass spectrometry": "proteomics",
    "label free mass spectrometry": "proteomics",
    # Imaging
    "Fluorescence In Situ Hybridization": "image",
    "flow cytometry": "image",
    "fluorescence microscopy assay": "image",
    "confocal microscopy": "image",
    "immunofluorescence": "image",
    "immunohistochemistry": "image",
    "histology": "image",
    "immunocytochemistry": "image",
    # Computational
    "in silico synthesis": "network",
}

# MC2-vocabulary → PortalDataset schema enum translations applied at ingest time.
_MT_TRANSLATION_MAP: Dict[str, str] = {
    # RNA-seq variants
    "RNA Sequencing": "RNA-seq", "RNA-Seq": "RNA-seq", "mRNA Sequencing": "RNA-seq",
    "10-cell RNA Sequencing": "RNA-seq", "3' RNA-seq": "RNA-seq", "ncRNA-Seq": "RNA-seq",
    "Targeted Transcriptome Sequencing": "RNA-seq", "PlateSeq": "RNA-seq",
    "Tuba-Seq": "RNA-seq", "RIP-Seq": "RNA-seq", "RIP": "RNA-seq",
    "eCLIP-Seq": "RNA-seq", "DRIP-seq": "RNA-seq", "Barcode-Seq": "RNA-seq",
    "Global Run-On Sequencing": "RNA-seq", "Precision Run-On Sequencing": "RNA-seq",
    "Cross-Linking Immunoprecipitation High-throughput Sequencing": "RNA-seq",
    "Transcription profiling by NanoString": "RNA-seq", "Nm-seq": "RNA-seq",
    # Single-cell RNA
    "Single Cell RNA-Sequencing": "single-cell RNA-seq", "scNT-Seq": "single-cell RNA-seq",
    "MULTI-Seq": "single-cell RNA-seq", "CITE-seq": "single-cell RNA-seq",
    "10x Multiome": "single-cell RNA-seq", "Single Cell DNA Sequencing": "single-cell RNA-seq",
    # Single-nucleus RNA
    "Single Nucleus RNA-Sequencing": "single-nucleus RNA-seq", "snRNA-seq": "single-nucleus RNA-seq",
    # ATAC / chromatin
    "ATAC-Seq": "ATAC-seq", "snATAC-seq": "single cell ATAC-seq",
    "Single Cell ATAC-Seq": "single cell ATAC-seq",
    "CUT&Tag-Sequencing": "ChIP-seq", "Mint-ChIP": "ChIP-seq", "ChIP-Seq": "ChIP-seq",
    "MNase-Seq": "ChIP-seq", "HiChIP": "HI-C", "Hi-C": "HI-C",
    "ChIA-PET": "HI-C", "4C": "HI-C", "5C": "HI-C", "DNase-Hypersensitivity": "ATAC-seq",
    # Bisulfite / methylation
    "Bisulfite Sequencing": "bisulfite sequencing",
    "Whole Genome Bisulfite Sequencing": "bisulfite sequencing",
    "Reduced Representation Bisulfite Sequencing": "bisulfite sequencing",
    "MeDIP-Seq": "bisulfite sequencing", "MBD-Seq": "bisulfite sequencing",
    "Methyl Binding Domain Sequencing": "bisulfite sequencing",
    "Nano-hmC-Seal": "bisulfite sequencing",
    "DNA Methylation Array": "methylation array",
    # WGS / WES
    "Whole Exome Sequencing": "whole exome sequencing", "WXS": "whole exome sequencing",
    "Whole Genome Sequencing": "whole genome sequencing", "WGS": "whole genome sequencing",
    "Next Generation Sequencing": "next-generation sequencing",
    "DNA Sequencing": "Sanger sequencing",
    "Single Nucleotide Polymorphism Array": "SNP array",
    "cDNA Array": "RNA array", "Tiling Array": "array",
    "DNA Gene-Expression Microarray": "RNA array",
    "MicroRNA Sequencing": "miRNA-seq", "smRNA-seq": "miRNA-seq",
    "MicroRNA Expression Array": "miRNA array",
    # Other sequencing
    "Ribo-Seq": "ribo-seq", "shRNA": "shRNA-seq", "Gene Silencing": "shRNA-seq",
    "siRNA": "shRNA-seq", "RNAi Screen": "shRNA-seq",
    "TCR Sequencing": "T cell receptor repertoire sequencing",
    "Single-Cell TCR Sequencing": "T cell receptor repertoire sequencing",
    "Single-Cell BCR Sequencing": "T cell receptor repertoire sequencing",
    "scSLAM-seq": "single-cell RNA-seq",
    # Microscopy / imaging
    "Fluorescence Microscopy": "fluorescence microscopy assay",
    "Widefield Fluorescence Microscopy": "fluorescence microscopy assay",
    "Fluorescence Imaging": "fluorescence microscopy assay",
    "Imaging": "fluorescence microscopy assay",
    "Single-Molecule Localization Microscopy": "fluorescence microscopy assay",
    "TIRF Microscopy": "fluorescence microscopy assay",
    "Microscopy": "fluorescence microscopy assay",
    "Intravital Microscopy": "live imaging",
    "Confocal Microscopy": "confocal microscopy",
    "Electron Microscopy": "3D electron microscopy",
    "Scanning Electron Microscopy": "3D electron microscopy",
    "Transmission Electron Microscopy": "3D electron microscopy",
    "Atomic Force Microscopy": "atomic force microscopy",
    "Ultrasound Imaging": "high frequency ultrasound",
    # Staining / IHC
    "Immunohistochemistry Staining Method": "immunohistochemistry",
    "Immunofluorescent Staining Method": "immunofluorescence",
    "Multiplexed Immunofluorescence": "immunofluorescence",
    "Cyclic Immunofluorescence": "immunofluorescence",
    "Fluorescent Antibody Procedure": "immunofluorescence",
    "Hematoxylin and Eosin Staining Method": "histology",
    "Tissue Microarray": "histology",
    "FISH": "Fluorescence In Situ Hybridization",
    "In Situ Hybridization": "Fluorescence In Situ Hybridization",
    "smFISH": "Fluorescence In Situ Hybridization",
    "ImmunoFISH": "Fluorescence In Situ Hybridization",
    "Multiplexed Error-Robust Fluorescence In Situ Hybridization": "Fluorescence In Situ Hybridization",
    # Case corrections
    "Immunocytochemistry": "immunocytochemistry",
    "Traction Force Microscopy": "traction force microscopy",
    # Mass spec / proteomics
    "Mass Spectrometry": "mass spectrometry", "Tandem Mass Spectrometry": "mass spectrometry",
    "Mass Cytometry": "mass spectrometry", "Imaging Mass Cytometry": "mass spectrometry",
    "Proteomics Assay": "mass spectrometry",
    "Liquid Chromatography Mass Spectrometry": "liquid chromatography/mass spectrometry",
    "Liquid Chromatography/Tandem Mass Spectrometry": "liquid chromatography/tandem mass spectrometry",
    "UPLC-MSMS": "ultra high-performance liquid chromatography/tandem mass spectrometry",
    "Reverse Phase Protein Array": "RPPA",
    # Bench assays
    "Western Blotting": "western blot",
    "Flow Cytometry": "flow cytometry",
    "Fluorescence Activated Cell Sorting": "flow cytometry",
    "Magnetically Activated Cell Sorting": "flow cytometry",
    "RT-qPCR": "quantitative PCR", "qPCR": "quantitative PCR", "RT-PCR": "quantitative PCR",
    "PCR": "polymerase chain reaction", "ChIP-qPCR assay": "quantitative PCR",
    "Genotyping": "genotyping",
    "Immunoassay": "immunoassay",
    "Co-Immunoprecipitation": "immunoassay", "Immunoprecipitation": "immunoassay",
    "Pull-Down Assay": "immunoassay",
    "Single Cell Cytokine Detection Chip Assay": "immunoassay",
    "Ribosomal P Protein Antibody Measurement": "immunoassay",
    "ELISpot": "ELISA",
    # Spatial
    "NanoString Digital Spatial Profiling": "spatial transcriptomics",
    "Visium Spatial Gene Expression": "spatial transcriptomics",
    # Cell assays
    "High Throughput Screening": "high content screen",
    "Antitumor Drug Screening Assay": "compound screen",
    "Cell Viability Assay": "cell viability assay",
    "CellTiter-Glo Luminescent Cell Viability Assay": "cell viability assay",
    "Apoptosis Assay": "cell viability assay", "TUNEL assay": "cell viability assay",
    "Cell Cycle Assay": "cell viability assay",
    "Cell Proliferation Assay": "cell proliferation",
    "Wound-Healing Assay": "Migration Assay", "Transwell Assay": "Migration Assay",
    "Invasion Assay": "Migration Assay", "Chemotaxis Assay": "Migration Assay",
    "Phagocytosis Assay": "Migration Assay", "Angiogenesis Assay": "Migration Assay",
    "Macrophage Polarization Assay": "Migration Assay",
    "Luciferase Reporter Assay": "reporter gene assay",
    "Dual-Luciferase Reporter Assay": "reporter gene assay",
    "Size Exclusion Chromatography": "gel filtration chromatography",
    "Patient Derived Xenograft": "in vivo PDX viability",
    "Xenograft": "in vivo tumor growth", "Allograft": "in vivo tumor growth",
    "Murine Model": "in vivo tumor growth",
    "Metabolite Profiling Assay": "metabolic screening",
    "Proximity Ligation Assay": "proximity extension assay",
    # Clinical / computational
    "Clinical Study": "clinical data", "Epidemiological Method": "clinical data",
    "Survival Analysis": "survival",
    "Computational Modeling": "in silico synthesis", "Mathematical Modeling": "in silico synthesis",
    "Modeling": "in silico synthesis", "Data Integration": "in silico synthesis",
    "Gene Set Enrichment Analysis": "in silico synthesis",
    "Structural Variant Analysis": "in silico synthesis",
    "Artificial Intelligence": "in silico synthesis", "Computational Tool": "in silico synthesis",
}

# Values that describe experimental conditions or model systems rather than measurement
# techniques — drop them rather than carrying forward non-schema noise.
_MT_DROP_SET: frozenset = frozenset({
    "OTHER", "Pending Annotation", "Not Applicable",
    "CRISPR", "Viral Transduction", "Immunotherapy", "Synthesis",
    "Cell Culture", "3D Cell Culture", "Organoid", "Co-culture Assay",
    "Hydrogels", "Microfluidics", "Plasmid Construction",
    "Human Induced Pluripotent Stem Cell-derived Cardiomyocytes Culture",
    "Surface Plasmon Resonance",
})


def _normalize_mt(values: List[str]) -> List[str]:
    """Translate MC2 vocabulary to PortalDataset schema enum and drop non-technique values."""
    seen: set = set()
    result = []
    for v in values:
        if not v or not str(v).strip():
            continue
        translated = _MT_TRANSLATION_MAP.get(v, v)
        if translated in _MT_DROP_SET:
            continue
        if translated not in seen:
            seen.add(translated)
            result.append(translated)
    return result

_PORTAL_SCHEMA_ENUMS: Dict[str, List[str]] = {
    "diseaseFocus": [
        "22q-related schwannomatosis", "LZTR1-related schwannomatosis", "Multiple",
        "NF2-related schwannomatosis", "Neurofibromatosis type 1",
        "SMARCB1-related schwannomatosis", "Schwannomatosis-NEC", "Schwannomatosis-NOS",
    ],
    "manifestation": [
        "Atypical Neurofibroma",
        "Atypical Neurofibromatous Neoplasm with Uncertain Biologic Potential (ANNUBP)",
        "Behavioral", "Breast Cancer", "Cognition", "Cutaneous Neurofibroma", "Glioma",
        "High-Grade Glioma", "Juvenile Myelomonocytic Leukemia (JMML)", "Low-Grade Glioma",
        "Malignant Peripheral Nerve Sheath Tumor (MPNST)", "Melanoma", "Memory",
        "Meningioma", "Pain", "Plexiform Neurofibroma", "Quality of Life", "Schwannoma",
        "Spinal Meningioma (SMN)", "Vision Loss",
    ],
    "dataUseModifiers": [
        "Clinical Care Use", "Collaboration Required", "Disease Specific Research",
        "Ethics Approval Required", "General Research Use", "Genetic Studies Only",
        "Geographical Restriction", "Health or Medical or Biomedical Research",
        "Institution Specific Restriction", "No General Methods Research", "No Restriction",
        "Non-Commercial Use Only", "Not-for-Profit Non-Commercial Use Only",
        "Not-for-Profit Organisation Use Only", "Population Origins or Ancestry Research Only",
        "Population Origins or Ancestry Research Prohibited", "Project Specific Restriction",
        "Publication Moratorium", "Publication Required", "Research Specific Restrictions",
        "Return to Database or Resource", "Time Limit on Use", "User Specific Restriction",
    ],
    "funder": ["CTF", "GFF", "Independent", "NIH-NCI", "NTAP", "Other"],
    "ageGroup": ["Infant", "Child", "Adolescent", "Adult"],
    "license": [
        "CC-0", "CC0 1.0", "CC-BY", "CC-BY 4.0", "CC BY-NC", "CC BY-NC 4.0",
        "CC BY-NC-ND", "CC BY-NC-ND 4.0", "CC BY-SA", "CC BY-SA 4.0",
        "Public Domain", "UNKNOWN",
    ],
    "series": ["NF-OSI Processed Data", "None"],
}

_INTEGER_FIELDS = frozenset({"individualCount", "specimenCount", "yearProcessed"})

_AGE_GROUP_BREAKPOINTS = [(1, "Infant"), (11, "Child"), (17, "Adolescent")]

_MANIFESTATION_LOWER = {
    m.lower(): m for m in [
        "Atypical Neurofibroma",
        "Atypical Neurofibromatous Neoplasm with Uncertain Biologic Potential (ANNUBP)",
        "Behavioral", "Breast Cancer", "Cognition", "Cutaneous Neurofibroma", "Glioma",
        "High-Grade Glioma", "Juvenile Myelomonocytic Leukemia (JMML)", "Low-Grade Glioma",
        "Malignant Peripheral Nerve Sheath Tumor (MPNST)", "Melanoma", "Memory",
        "Meningioma", "Pain", "Plexiform Neurofibroma", "Quality of Life", "Schwannoma",
        "Spinal Meningioma (SMN)", "Vision Loss",
    ]
}


def _infer_extra_annotations(
    accession: str,
    is_public: bool,
    download_rows: Optional[Sequence[dict]],
) -> Dict[str, Any]:
    """Infer dataset-level annotations derivable from accession, access type, and per-file data."""
    extras: Dict[str, Any] = {}

    extras["alternateName"] = [accession]

    if is_public:
        extras["conditionsOfAccess"] = "No restriction"
    else:
        extras["conditionsOfAccess"] = "Controlled"

    if not download_rows:
        return extras

    # individualCount from unique BioSample accessions across all files.
    # Each unique SAMN = one biological individual; cell-line datasets naturally
    # resolve to 1 since all runs share the same BioSample record.
    individual_ids = {
        str(r.get("biosample_accession") or r.get("sample_id", "")).strip()
        for r in download_rows
        if str(r.get("biosample_accession") or r.get("sample_id", "")).strip()
    }
    if individual_ids:
        extras["individualCount"] = len(individual_ids)

    # ageGroup from uniform numeric age
    ages = {str(r.get("age", "")).strip() for r in download_rows if str(r.get("age", "")).strip()}
    if len(ages) == 1:
        try:
            age = float(next(iter(ages)))
            group = "Adult"
            for cutoff, label in _AGE_GROUP_BREAKPOINTS:
                if age <= cutoff:
                    group = label
                    break
            extras["ageGroup"] = [group]
        except ValueError:
            pass

    # manifestation from disease values matched against portal enum
    diseases = {str(r.get("disease", "")).strip() for r in download_rows if r.get("disease")}
    matched = sorted({_MANIFESTATION_LOWER[d.lower()] for d in diseases if d.lower() in _MANIFESTATION_LOWER})
    if matched:
        extras["manifestation"] = matched

    return extras


def auto_extract_portal_annotations(
    geo_accession: str,
    metadata_df: pd.DataFrame,
    series_meta: Dict[str, Any],
    download_rows: Optional[Sequence[dict]] = None,
) -> Dict[str, Any]:
    """Derive PortalDataset annotations from GEO sample metadata and series info."""
    annotations: Dict[str, Any] = {}

    if "organism" in metadata_df.columns:
        orgs = sorted({
            str(v).strip()
            for v in metadata_df["organism"].dropna()
            if str(v).strip()
        })
        if orgs:
            annotations["species"] = orgs
    if "species" not in annotations and download_rows:
        orgs = sorted({
            str(r.get("species", "")).strip()
            for r in download_rows
            if str(r.get("species", "")).strip()
        })
        if orgs:
            annotations["species"] = orgs
    if "species" not in annotations and series_meta.get("platform_organisms"):
        annotations["species"] = series_meta["platform_organisms"]

    lib_col = next(
        (c for c in metadata_df.columns if "library_strategy" in c.lower()), None
    )
    if lib_col:
        raw_strategies = {str(v).strip() for v in metadata_df[lib_col].dropna() if str(v).strip()}
        techniques = _normalize_mt(sorted({map_assay(v) or v for v in raw_strategies}))
        if techniques:
            annotations["measurementTechnique"] = techniques

    date_col = next(
        (c for c in metadata_df.columns if "submission_date" in c.lower()), None
    )
    if date_col:
        dates = metadata_df[date_col].dropna()
        if not dates.empty:
            try:
                annotations["yearProcessed"] = int(pd.to_datetime(dates.iloc[0]).year)
            except Exception:
                pass

    if series_meta.get("title"):
        annotations["title"] = series_meta["title"]
    if series_meta.get("summary"):
        summary = series_meta["summary"]
        annotations["description"] = summary[:497] + "..." if len(summary) > 500 else summary

    creators = series_meta.get("contributors") or series_meta.get("authors") or []
    if creators:
        annotations["creator"] = creators

    if series_meta.get("citations"):
        annotations["citation"] = series_meta["citations"][0]

    if series_meta.get("doi"):
        annotations["doi"] = series_meta["doi"]

    if series_meta.get("keywords"):
        annotations["keywords"] = sorted(set(series_meta["keywords"]))

    nsamples = series_meta.get("nsamples")
    if nsamples:
        annotations["specimenCount"] = int(nsamples)

    assays: set = set()
    if download_rows:
        assays = {str(r.get("assay", "")).strip() for r in download_rows if r.get("assay")}
    if not assays:
        raw_lib_col = next(
            (c for c in metadata_df.columns if c.lower() == "library_strategy"), None
        )
        if raw_lib_col:
            assays = {
                map_assay(str(v).strip())
                for v in metadata_df[raw_lib_col].dropna()
                if str(v).strip()
            }
            assays.discard("")
    # Translate assay names before lookup so the extended _ASSAY_TO_DATA_TYPE keys match.
    translated_assays = {_MT_TRANSLATION_MAP.get(a, a) for a in assays}
    # Also include already-normalized MT values if available.
    translated_assays |= set(annotations.get("measurementTechnique", []))
    data_types = sorted({_ASSAY_TO_DATA_TYPE[a] for a in translated_assays if a in _ASSAY_TO_DATA_TYPE})
    if data_types:
        annotations["dataType"] = data_types

    annotations["externalRepositoryUri"] = [f"geo:{geo_accession}"]

    is_public = series_meta.get("is_public", False)
    for k, v in _infer_extra_annotations(geo_accession, is_public, download_rows).items():
        if k not in annotations:
            annotations[k] = v

    return annotations


def auto_extract_srp_annotations(
    srp_accession: str,
    study_meta: Dict[str, Any],
    download_rows: Optional[Sequence[dict]] = None,
) -> Dict[str, Any]:
    """Derive PortalDataset annotations from SRA study metadata and ENA download rows."""
    annotations: Dict[str, Any] = {}

    if download_rows:
        orgs = sorted({
            str(r.get("species", "")).strip()
            for r in download_rows
            if str(r.get("species", "")).strip()
        })
        if orgs:
            annotations["species"] = orgs

    strategies = study_meta.get("library_strategies") or []
    if strategies:
        normalized = _normalize_mt(strategies)
        if normalized:
            annotations["measurementTechnique"] = normalized

    if study_meta.get("title"):
        annotations["title"] = study_meta["title"]
    if study_meta.get("summary"):
        summary = study_meta["summary"]
        annotations["description"] = summary[:497] + "..." if len(summary) > 500 else summary

    creators = study_meta.get("contributors") or []
    if creators:
        annotations["creator"] = creators if isinstance(creators, list) else [creators]

    if study_meta.get("citations"):
        annotations["citation"] = study_meta["citations"][0]

    nsamples = study_meta.get("nsamples")
    if nsamples:
        annotations["specimenCount"] = int(nsamples)

    assays: set = set()
    if download_rows:
        assays = {str(r.get("assay", "")).strip() for r in download_rows if r.get("assay")}
    translated_assays = {_MT_TRANSLATION_MAP.get(a, a) for a in assays}
    translated_assays |= set(annotations.get("measurementTechnique", []))
    data_types = sorted({_ASSAY_TO_DATA_TYPE[a] for a in translated_assays if a in _ASSAY_TO_DATA_TYPE})
    if data_types:
        annotations["dataType"] = data_types

    if study_meta.get("first_public"):
        try:
            annotations["yearProcessed"] = int(str(study_meta["first_public"])[:4])
        except Exception:
            pass

    uri = [f"sra:{srp_accession}"]
    if study_meta.get("bioproject"):
        uri.append(f"bioproject:{study_meta['bioproject']}")
    annotations["externalRepositoryUri"] = uri

    is_public = study_meta.get("is_public", True)
    for k, v in _infer_extra_annotations(srp_accession, is_public, download_rows).items():
        if k not in annotations:
            annotations[k] = v

    return annotations


def fill_metadata_with_ai(
    series_meta: Dict[str, Any],
    existing_annotations: Dict[str, Any],
) -> Dict[str, Any]:
    """Use Claude to suggest values for empty PortalDataset fields."""
    import anthropic

    empty_fields = {
        k for k, v in existing_annotations.items()
        if v == "" or v == [""] or v == [] or v is None
    }
    if not empty_fields:
        return {}

    context_parts = []
    for key, label in (
        ("title", "Title"), ("summary", "Abstract"), ("citations", "Citation")
    ):
        val = series_meta.get(key)
        if val:
            context_parts.append(f"{label}: {val[0] if isinstance(val, list) else val}")
    for key, label in (("species", "Species"), ("measurementTechnique", "Assay"), ("dataType", "Data type")):
        val = existing_annotations.get(key)
        if val:
            context_parts.append(f"{label}: {val}")

    field_instructions: List[str] = []
    for field in sorted(empty_fields):
        if field in _PORTAL_SCHEMA_ENUMS:
            opts = _PORTAL_SCHEMA_ENUMS[field]
            field_instructions.append(
                f'- "{field}": select one or more from {json.dumps(opts)}, or null if not applicable'
            )
        elif field in ("keywords",):
            field_instructions.append(
                f'- "{field}": suggest 3–5 short descriptive terms as a JSON array, or null'
            )
        elif field in ("conditionsOfAccess",):
            field_instructions.append(
                f'- "{field}": describe any data access conditions as a short string, or null'
            )
        elif field in ("doi", "alternateName", "contributor", "countryOfOrigin",
                       "subject", "visualizeDataOn", "individualCount", "includedInDataCatalog"):
            field_instructions.append(
                f'- "{field}": suggest an appropriate value or null if unknown'
            )

    if not field_instructions:
        return {}

    prompt = f"""You are a biomedical data curator for the NF Data Portal (neurofibromatosis research).
Given the following study information, suggest values for each metadata field listed below.
Return ONLY a valid JSON object — no explanation, no markdown fences.
Use null for fields you cannot confidently fill.
For array fields, return a JSON array; for scalar fields, return a string.

Study context:
{chr(10).join(context_parts)}

Fields to fill:
{chr(10).join(field_instructions)}"""

    try:
        client = anthropic.Anthropic()
        message = client.messages.create(
            model="claude-sonnet-4-6",
            max_tokens=1024,
            messages=[{"role": "user", "content": prompt}],
        )
        raw = message.content[0].text.strip()
        if raw.startswith("```"):
            raw = raw.split("\n", 1)[1].rsplit("```", 1)[0].strip()
        suggestions = json.loads(raw)
    except Exception as e:
        print(f"Warning: AI metadata fill failed: {e}", file=sys.stderr)
        return {}

    result: Dict[str, Any] = {}
    for field, value in suggestions.items():
        if value is None or value == "" or value == []:
            continue
        if field in _PORTAL_SCHEMA_ENUMS:
            allowed = set(_PORTAL_SCHEMA_ENUMS[field])
            values = value if isinstance(value, list) else [value]
            valid = [v for v in values if v in allowed]
            if valid:
                result[field] = valid
        else:
            result[field] = value if isinstance(value, list) else [value]
    return result


def load_metadata_config(config_path: str) -> Dict[str, Any]:
    """Load JSON or YAML PortalDataset annotation overrides from a file."""
    path = Path(config_path)
    with open(path, encoding="utf-8") as f:
        if path.suffix.lower() in (".yaml", ".yml"):
            data = yaml.safe_load(f) or {}
        else:
            data = json.load(f)
    normalized: Dict[str, Any] = {}
    for key, value in data.items():
        if key.startswith("_"):
            continue
        if key == "description":
            normalized[key] = str(value)
        elif key in _INTEGER_FIELDS:
            try:
                normalized[key] = int(str(value).split("[")[0].strip().strip('"').strip("'"))
            except (ValueError, TypeError):
                pass
        elif isinstance(value, list):
            normalized[key] = value
        else:
            normalized[key] = [value]
    return normalized
