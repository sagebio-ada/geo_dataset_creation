# GEO → Synapse Dataset Workflow

End-to-end pipeline that ingests a public GEO accession and produces a fully
annotated Synapse dataset with external link entities pointing to ENA/SRA
FASTQ files.

## What it does

1. Fetches GEO sample metadata via geofetch
2. Resolves ENA download links (FASTQ URLs, MD5s, file sizes, sequencing metadata) for every sample
3. Creates Synapse external-link `File` entities in a specified folder, with file-level MC2 annotations
4. Adds the entities to a Synapse `Dataset`
5. Auto-populates all 29 NF PortalDataset annotation fields on the dataset (title, description, species, assay, citation, creator, dataType, studyId, accessType, …) and initialises any remaining fields as empty placeholders
6. Grants public access if the GEO series is publicly available

## Setup

```bash
pip install -r requirements.txt
```

Requires a Synapse account with write access to the target project. Log in once with:

```bash
synapse login
```

For `--nadia` AI metadata filling, set `ANTHROPIC_API_KEY` in your environment.

## Main workflow

```bash
python workflow.py \
  --geo-accession GSE277269 \
  --folder-synid syn72003100 \
  --dataset-synid syn71549268 \
  --outdir runs/GSE277269 \
  --replace
```

### Options

| Flag | Description |
|------|-------------|
| `--geo-accession` | GEO series accession (e.g. `GSE277269`) |
| `--folder-synid` | Synapse folder to store link entities |
| `--dataset-synid` | Synapse dataset to receive the entities |
| `--outdir` | Directory for intermediate CSVs (default: `.`) |
| `--workers` | Parallel workers for ENA lookups and entity creation (default: `12`) |
| `--timeout` | HTTP timeout in seconds (default: `30`) |
| `--replace` | Remove and delete all existing dataset items before adding new ones |
| `--skip-existing` | Skip entity creation if an entity with the same name already exists in the folder |
| `--dry-run` | Resolve links and write CSVs without making any Synapse changes |
| `--nadia` | Use Claude AI to suggest values for empty PortalDataset fields (requires `ANTHROPIC_API_KEY`) |
| `--metadata-config` | Path to a JSON or YAML file with PortalDataset annotation overrides |

## Metadata config

Supply manual overrides for any PortalDataset field via `--metadata-config`:

```bash
python workflow.py \
  --geo-accession GSE277269 \
  --folder-synid syn72003100 \
  --dataset-synid syn71549268 \
  --metadata-config examples/portal_metadata_config.json
```

See [`examples/portal_metadata_config.json`](examples/portal_metadata_config.json) for the full list of fields with descriptions.

## Standalone scripts

Each pipeline stage can also be run independently from the `scripts/` directory.

**Extract GEO metadata to CSV:**
```bash
python scripts/extract_geo_metadata.py --geo-accession GSE277269 --outdir runs/GSE277269
```

**Resolve ENA download links:**
```bash
python scripts/create_download_links.py --input runs/GSE277269/GSE277269_metadata_combined.csv --out links.csv
```

**Create Synapse link entities from a CSV:**
```bash
python scripts/create_link_entities.py --input links.csv --folder-synid syn72003100
```

**Add entities from a results CSV to a dataset:**
```bash
python scripts/add_to_dataset.py --input created_link_entities.csv --dataset-synid syn71549268
```

## Package structure

```
geo_synapse/          importable package
  geo.py              GEO SOFT parsing, NCBI eutils, PubMed citation
  ena.py              ENA filereport, download link building, value mappings
  annotations.py      PortalDataset annotation logic, AI fill, config loading
  synapse_ops.py      Entity creation, dataset management, ACL, CSV I/O
scripts/              Standalone CLI wrappers
workflow.py           Main end-to-end pipeline
examples/             Example metadata config
runs/                 Output directory (git-ignored)
```

## Output files

For each run, `--outdir` receives:

| File | Contents |
|------|----------|
| `{GSE}_metadata_combined.csv` | Raw geofetch sample metadata |
| `{GSE}_sample_sources.csv` | Detected GSM/SRR/experiment accessions |
| `{GSE}_download_links.csv` | Resolved ENA links with full file metadata |
| `{GSE}_created_link_entities.csv` | Synapse entity creation results |
| `{GSE}_created_entity_ids.txt` | Synapse IDs of newly created entities |
| `{GSE}_deleted_entity_ids.txt` | Synapse IDs deleted by `--replace` |
| `{GSE}_download_errors.txt` | ENA lookup failures (if any) |
