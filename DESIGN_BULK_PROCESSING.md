# GEO/SRA Dataset Indexing Pipeline — Design Document

**Author:** Aditya Nath · **Last updated:** July 2026 · **Repo:** `geo_dataset_creation`

---

## Context

The MC2 datasets table (`syn21897968`) catalogues 948 GEO studies and 9 SRA studies deposited by MC2-funded investigators. Before this pipeline those rows pointed only to external NCBI pages — no Synapse Dataset entities, no structured download links, no machine-readable metadata for downstream tools like the Croissant DAG.

This pipeline closes that gap: for each GEO/SRA accession in the table, it creates a Synapse Dataset entity containing one link entity per FASTQ file, applies metadata from multiple sources, and writes the entity ID back to the table so portal tooling can discover it.

| | |
|---|---|
| GEO/SRA rows in MC2 table | **957** |
| Parseable accessions (GSE / SRP) | **945** |
| Expected error rate (no raw ENA files) | **~24%** |
| MC2 center Synapse projects spanned | **20+** |

> **Scope:** Only rows with a `GSE*` or `SRP/ERP/DRP*` accession in their `externalLink` URL are handled. Rows with experiment-level SRX IDs, BioProject PRJNA IDs, or other repository types are skipped automatically.

---

## Architecture

```
geo_synapse/
  pipeline.py      Single-accession orchestrator — run_one()
  geo.py           GEO SOFT parsing via geofetch (series metadata)
  ena.py           ENA filereport API (FASTQ URLs, MD5s, library metadata)
  sra.py           SRA/ENA study metadata for SRP/ERP/DRP accessions
  biosample.py     NCBI BioSample efetch (per-sample attributes)
  mc2_table.py     MC2 table queries, accession parsing, curator metadata
  annotations.py   PortalDataset field derivation + optional AI assist
  synapse_ops.py   Synapse entity creation, annotation, dataset management
workflow.py        Single-accession CLI (wraps run_one())
bulk_workflow.py   Bulk MC2 table CLI
```

---

## Data flow (per accession)

```
MC2 table (syn21897968)
  └─ parse accession from externalLink
        │
        ├── GEO SOFT files          → title, description, organism, sample count
        ├── ENA filereport API      → FASTQ URLs, MD5s, assay, platform, library metadata
        ├── NCBI BioSample efetch   → tissue, disease, treatment, age, cell type
        └── MC2 curator table       → assay list, tumorType, organ
                │
                ▼
        Synapse File link entities  (one per FASTQ, annotated)
                │
                ▼
        Synapse Dataset entity      (PortalDataset annotations applied)
                │
                ▼
        MC2 table updated           (downloadSynId written back)
```

### Step-by-step

| # | Step | Detail |
|---|------|--------|
| 1 | Fetch series / study metadata | Resolves GSM → SRR run accessions. For SRP accessions, skips GEO and queries ENA directly. |
| 2 | Build download rows (ENA) | One row per FASTQ file; paired-end = two rows per run. Parallel HTTP with configurable worker count. |
| 3 | Enrich with BioSample | Batches BioSample accessions (SAMN/SAME/SRS…), efetch in groups of 100, merges per-row. |
| 4 | Fetch MC2 curator metadata | Queries `syn21897968` by accession LIKE match. Returns assay list, tumorType, and organ. |
| 5 | Write download links CSV | Serialises enriched rows. Lists are semicolon-delimited for CSV round-trip safety. |
| 6 | Create/update File link entities | One `File` entity per FASTQ URL. With `--skip-existing`, applies updated annotations to existing entities. |
| 7 | Apply PortalDataset annotations | Merges derived fields into the Dataset entity. Initialises all 29 PortalDataset fields as empty strings so they're visible for curation. |
| 8 | Write `downloadSynId` back | Updates `syn21897968` so the row won't be reprocessed. |

---

## Schema coverage

### Dataset entity — PortalDataset fields

| Source | Fields |
|--------|--------|
| Auto (GEO / ENA) | `title` `description` `species` `yearProcessed` `externalRepositoryUri` `license` `accessType` `studyId` `individualCount` `specimenCount` `keywords` `creator` `citation` `dataType` `subject` `alternateName` |
| Auto + curator merge | `measurementTechnique` (ENA library strategy ∪ MC2 curator assay list) |
| Curator-maintained | `diseaseFocus` `funder` |
| Manual / always empty | `conditionsOfAccess` `dataUseModifiers` `visualizeDataOn` `doi` `countryOfOrigin` `series` `includedInDataCatalog` `manifestation` `contributor` `ageGroup` |

`measurementTechnique` is auto-filled from ENA library strategy and then merged with the curator assay list from `syn21897968` — the union of both is stored as a list.

### File entities — per-FASTQ annotations

| Source | Fields |
|--------|--------|
| ENA filereport | `assay` `platform` `runType` `readCount` `baseCount` `fileSize` `md5` `experimentAccession` `enaSampleAccession` `libraryPreparationMethod` `librarySource` |
| NCBI BioSample | `specimenID` `individualID` `biosampleAccession` `tissue` `diagnosis` `treatment` `age` `developmentalStage` `cellLine` `cellType` `cellSubtype` `sampleDescription` |
| MC2 curator table | `tumorType` `organ` |
| Fixed | `fileFormat=fastq` `resourceType=experimentalData` `dataSubtype=raw` |

- `specimenID` ← BioSample accession (SAMN…/SAME…/SRS…)
- `individualID` ← GEO sample ID (GSM…), falling back to ENA run accession for SRA-only datasets

---

## Bulk processing — current state

A 50-accession dry run was performed against the 945 parseable rows. The primary failure mode is GEO series that contain only processed/derived files with no raw FASTQs in ENA.

| Outcome | Est. count | Est. % |
|---------|-----------|--------|
| Successfully resolved download links | ~720 | 76% |
| No ENA download links (processed-only GEO) | ~220 | 23% |
| No metadata returned (embargoed / invalid GSE) | ~5 | 1% |

*Counts extrapolated from 50-row sample. Actual totals will vary.*

### Bulk workflow steps (per row)

1. Parse GSE/SRP accession from `externalLink` markdown cell
2. Walk `datasetId` entity hierarchy to find parent Synapse project
3. Find or create `Datasets/` folder in that project
4. Create `{accession}_links` folder under `Datasets/`
5. Create new Synapse Dataset entity named `{accession}`
6. Run full pipeline (`run_one()`)
7. Write new Dataset synID back to `downloadSynId` column

---

## Open issues before full run

| # | Status | Issue |
|---|--------|-------|
| 1 | **Blocker** | DatasetCollection step not built in `bulk_workflow.py` — after creating each Dataset entity, add it to the MC2 DatasetCollection in `syn21498902` (required for Croissant metadata generation) |
| 2 | **Blocker** | `downloadSynId` not written to manifest `syn53478774` — the portal table is truncated on each sync, so the ID is lost unless it also goes into the durable manifest |
| 3 | Prereq | "No download links" outcome should log as `no_raw_data`, not as an error |
| 4 | Prereq | Confirm `Datasets/` folder placement is acceptable across all 20+ MC2 center projects before running at scale |
| 5 | Todo | Make `geo_synapse` pip-installable (`pyproject.toml`) for use as a dependency in mc2-center-dcc |
| 6 | Todo | Decide DatasetCollection scope: GEO/SRA datasets only, or all Synapse-native MC2 datasets too? |

---

## Integration roadmap

### Phase 1 — One-time backlog (this repo)

- Resolve open issues #1–4
- Add DatasetCollection step to `bulk_workflow.py`
- Add `set_manifest_download_synid()` to write `downloadSynId` to `syn53478774`
- Run `bulk_workflow.py` against all 945 parseable rows
- Verify `downloadSynId` written correctly in both table and manifest
- Backfill the 8 already-indexed datasets into the DatasetCollection

### Phase 2 — Ongoing new GEO deposits (mc2-center-dcc)

**Prerequisites to resolve:**
- Can `downloadSynId` be added to `syn53478774` without a schema change request?
- Do the GitHub Action credentials have write access to `syn53478774`?
- Should `geo_dataset_creation` be a pip dependency or called as a subprocess?

**Changes needed in mc2-center-dcc:**
- Update `sync_datasets.py` to pass `downloadSynId` through (manifest → portal table)
- Create `portal_tables/index_geo_datasets.py` — queries for unprocessed rows, runs indexing, adds to DatasetCollection
- Add indexing step to `.github/workflows/sync-to-portal.yml` (runs after `sync_datasets.py`)

---

## Key Synapse IDs

| ID | Description |
|----|-------------|
| `syn21897968` | MC2 portal datasets table (truncated each sync) |
| `syn53478774` | Dataset manifest — source of truth, durable |
| `syn21498902` | "Cancer Complexity Knowledge Portal - Database" (DatasetCollection home) |
| `syn21918972` | Grant information table |
