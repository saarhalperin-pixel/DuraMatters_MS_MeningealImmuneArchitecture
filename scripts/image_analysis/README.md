# Image-analysis assets

This folder contains only scripts, classifier JSON files and threshold
information. It intentionally excludes `.qpproj` files, backups, raw images,
project caches, measurement exports and internal image mappings.

## Meningeal DAB-IHC

`meningeal/detect_classify_export_cells.groovy` performs the manual-ROI,
Cellpose, filtering, tissue-classifier, object-classifier and export sequence.
The object classifier and all privacy-safe tissue-classifier variants used
across staining/image conditions are included as standalone JSON files.
The confirmed segmentation model is Cellpose `cyto3`.

The script reads `tissue_classifier_map.csv` with columns
`source_image_name,image_id,classifier_name`. Only a pseudonymous template is
provided. The completed local mapping must not be published.

## Cortical NeuN and MHC-II

`cortical_neun_mhcii/detect_neun_mhcii_cells.groovy` retains the executed Cy3
and Cy5 positive-cell-detection parameters and exports pseudonymous tables.
The optional tissue-detection classifier/helper is supplied separately from
the cell-detection script so anatomical ROI review remains explicit.

## Cortical PLP

`cortical_plp/calibrate_and_measure_plp.groovy` contains both deliberate
calibration and quantification modes. Quantification reads the three frozen
final classifiers, applies separate GM/WM PLP thresholds, measures the high-AF
mask and subtracts high-AF-positive area in area space.

See `cortical_plp/THRESHOLDS.md` for the production settings.

## Run the workflows on your own images

Use a local QuPath 0.6 project. Install the supplied classifier JSON files
in the appropriate pixel- or object-classifier directory for the project.
Copy the applicable blank template from `data/templates/` to the project
root and remove `_template` from its filename. Map each acquisition
name to a study image ID you assign. Keep completed mappings local. Use
the same study image IDs in the Python sample-metadata table.

- **Meningeal DAB-IHC.** Install the BIOP Cellpose extension and make
  `cyto3` available to it. Select a reviewed parent ROI before running the
  script. The released script checks the scanner calibration against
  0.2736 µm/pixel. Validate calibration and classifiers on your own images
  before adapting these settings. The script writes detection and tissue
  annotation CSVs to `exports/detections/` and `exports/annotations/`.
- **Cortical NeuN/MHC-II.** Use reviewed cortical annotations and
  `cortical_image_map.csv`. The script writes CSVs to
  `exports/cortical_cells/`.
- **Cortical PLP.** Use `plp_image_map.csv` and the three supplied final
  classifiers. In `QUANTIFY` mode, the script writes CSVs to
  `exports/cortical_plp/`. Use a separate copy of your project when
  recalibrating on a new batch because `CALIBRATE` updates classifier JSONs.

See [data processing](../data_processing/README.md) for the Python commands.
The [CD45 classification module](cd45/README.md) measures staining features
and classifies already detected cells. The [PDPN module](pdpn_mask_refinement/README.md)
refines staining masks within accepted outlines. Neither module supplies the
upstream nucleus detection or initial profile segmentation. The CD45 and
CD31/PDPN statistical replays start from the supplied measured values. See
Methods and Supplementary Note N6 for their image-analysis methods.
