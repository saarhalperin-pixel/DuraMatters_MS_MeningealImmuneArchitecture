# Data processing

- `process_meningeal_cell_measurements.py` processes pseudonymous per-image
  QuPath exports, applies the reported filters, performs DBSCAN in micrometres
  and writes image- and cluster-level measurement tables.
- `aggregate_meningeal_cell_density.py` aggregates block-level measurements to
  donor-marker-region values using tissue-area weights and also retains donor
  medians for traceability.
- `combine_cortical_measurements.py` combines cortical QuPath outputs by an
  explicit `image_id` and joins only to a canonical public metadata table.

No loader repairs private filenames, guesses worksheet names, or infers donor
identity from acquisition conventions.

## Run with your own measurements

Run these examples from the package root after installing
`environment/requirements.txt`. The sample-metadata CSV has one row per
study image ID. Use `data/templates/sample_metadata_template.csv` as its
header. In the meningeal export directories, match each detection CSV to
its tissue annotation export using the same study image ID as the file stem.

```sh
python scripts/data_processing/process_meningeal_cell_measurements.py \
  --sample-metadata my_project/sample_metadata.csv \
  --detections-directory my_project/exports/detections \
  --annotations-directory my_project/exports/annotations \
  --output-directory my_results/meningeal

python scripts/data_processing/combine_cortical_measurements.py \
  --input-directory my_project/exports/cortical_cells \
  --sample-metadata my_project/sample_metadata.csv \
  --output-file my_results/cortical_cells.csv
```

Use a fresh meningeal output directory and check the logs for skipped or
failed images. The meningeal processor writes image- and cluster-level
tables under `measurement_tables/`. The Figure 2 donor-aggregation script
expects a block-level input table. For the paper's replay, use the supplied
block-level workbook. Use the same schema, tissue-area units and region
flags if preparing a block table for another cohort. For PLP, run the
cortical combiner on `exports/cortical_plp/` and use a separate output CSV.

## Summarize meningeal images by tissue block

The meningeal block workbook uses the median across replicate images within
each block, marker and tissue preparation for the shared measurement columns.
The metadata specifies the retained block keys and curated region flags.
For a new cohort, supply those keys, donor labels and the anatomical flags
for your data. The script also reports the number of matching images.

```sh
python scripts/data_processing/summarize_meningeal_blocks.py \
  --images data/processed/meningeal_image_level_measurements_github.xlsx \
  --block-metadata data/processed/meningeal_block_level_measurements_github.xlsx \
  --output my_results/meningeal/block_summary.csv

python scripts/data_processing/aggregate_meningeal_cell_density.py \
  --input my_results/meningeal/block_summary.csv \
  --output-prefix my_results/meningeal/donor_summary
```

For Figure 2, use the area-weighted donor summaries. For Figure 3, sum the
block counts and divide by summed analyzed tissue area within each donor,
region, marker and clustering setting. See the separate Figure 4 replay for
the aggregation rules for selected size and trail-like outcomes.
