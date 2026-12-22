# CD45 staining classification

This module classifies already detected cells from DAB-stained images. It contains the staining thresholds and native-pixel feature calculation used for the CD45 analysis accompanying the CD31/PDPN measurements. It does not detect nuclei, define usable tissue, filter artifacts or apply manual review decisions. Those steps must precede or accompany classification; a negative cell is not an excluded detection.

## Measurement inputs

`classify` takes three measurements: `nuclear_DAB_mean`, `nuclear_brown_fraction` and `ring_contrast`. The nuclear mean comes from the existing QuPath nucleus measurement. Nuclear DAB is an image feature and does not imply nuclear CD45 expression.

`measure_pixels` calculates the remaining features from native RGB pixels, nucleus and original cell masks, pixel width and height in micrometres, the image's saved stain matrix and RGB white reference. The masks and pixels must share a grid. The columns of the 3 × 3 stain matrix correspond to hematoxylin, DAB and the residual stain vector. Staining is sampled within 1.2 µm of the nucleus, clipped to the original cell territory. Local background is the median DAB optical density 2–5 µm outside this sampling region. The returned `native_nuclear_DAB_mean` is diagnostic; classification retains the original QuPath `nuclear_DAB_mean`.

The classifier requires a nuclear DAB mean of at least 0.05 and at least 5% brown nuclear pixels. Brown pixels have DAB optical density of at least 0.07 and greater DAB than hematoxylin optical density. A nuclear DAB mean of at least 0.14 is positive without a contrast requirement. Lower values require ring contrast of at least 0.01. Missing required measurements produce a pending result, never an assumed negative. Validate these thresholds on your own images and controls.

## Run on your measurements

Install the package's NumPy and SciPy dependencies. Use a CSV with `image_id`, `cell_id`, `nuclear_DAB_mean`, `nuclear_brown_fraction` and `ring_contrast`; empty measurement cells are allowed. Use study codes in the identifiers and keep specimen mappings private.

```sh
python scripts/image_analysis/cd45/classify_cd45.py --input cells.csv --output classifications.csv
```

The command creates a new classification table and refuses to overwrite an existing file. It does not modify the input. Review cell validity and tissue membership separately. Apply any manual phenotype decisions by matching both image and cell identifiers. The final study classifications also incorporated that review; automatic classifications alone are not the final positive-cell counts.
