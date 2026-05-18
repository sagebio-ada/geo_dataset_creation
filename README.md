# GEO to Synapse Dataset Workflow (Dataset Version Fix)

This package contains a workflow and corresponding scripts that:
1. Access the geo metadata of a GSE accession
2. Using all sample (GSM accession #s) in the metadata, finds all SRA links associated with the samples
3. Creates link entities in Synapse corresponding to each SRA link found (saves these link entities to a folder specified as an input)
4. Associates those link entities to a dataset entity in synapse (this dataset entity is also specified as an input)

All requirements for this package are in the requirements.txt

For this process (run via CLI)
1. Create a dataset entity on Synapse, and use the synid of this dataset entity as the --dataset-synid input
2. Create a folder ( ideally in the same Synapse project where the dataset was created) and use the synid of the folder as the --folder-synid input
3. Use a GEO accession # as the --geo-accession input

## Main command

```bash
python geo_to_synapse_dataset_workflow.py \
  --geo-accession GSE264712 \
  --folder-synid syn73925140 \
  --dataset-synid syn71558887 \
  --outdir ~/Documents/outputs/GSE264712 \
  --workers 12 \
  --skip-existing
```

## Help for main command

[-h] --geo-accession GEO_ACCESSION --folder-synid FOLDER_SYNID --dataset-synid DATASET_SYNID [--outdir OUTDIR] [--timeout TIMEOUT]
                                          [--workers WORKERS] [--skip-existing]

Run GEO -> Synapse link-entity -> dataset workflow.

options:
  -h, --help            show this help message and exit
  --geo-accession GEO_ACCESSION
                        GEO accession, typically a GSE accession
  --folder-synid FOLDER_SYNID
                        Synapse folder synId for new link entities
  --dataset-synid DATASET_SYNID
                        Synapse dataset synId to receive newly created entities
  --outdir OUTDIR       Directory for all output files
  --timeout TIMEOUT     HTTP timeout in seconds per request (OPTIONAL)
  --workers WORKERS     Concurrent workers for link lookup and entity creation (OPTIONAL)
  --skip-existing       Skip creating an entity if the name already exists (OPTIONAL but recommended)

  ## Fix included

This package includes the previous workflow enhancements plus a fix for Synapse datasets that require every dataset item to include a non-null version number.
When adding newly created link entities to a dataset, the workflow now:

1. fetches each created entity from Synapse
2. reads its `versionNumber`
3. adds it to the dataset as:

```python
EntityRef(id=entity_id, version=version)
```

This resolves errors like:

- `EntityRef.__init__() missing 1 required positional argument: 'version'`
- `400 Client Error: Each dataset item must have a non-null version number`

