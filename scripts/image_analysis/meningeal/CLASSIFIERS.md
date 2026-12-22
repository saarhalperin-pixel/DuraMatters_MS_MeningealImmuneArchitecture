# Meningeal classifiers

## Object classifier

`meningeal_dab_cell_classifier.json` is the frozen QuPath OpenCV random-trees
object classifier used to label DAB-positive and DAB-negative cell detections.
It expects the QuPath morphology, hematoxylin and DAB measurements listed in
the serialized classifier. The public Groovy script calls it by the neutral
filename `meningeal_dab_cell_classifier`.

## Tissue classifiers

The `classifiers/tissue/` directory contains the privacy-safe tissue-detection
threshold variants used across image/staining conditions. The appropriate
variant is selected per image through the project-local mapping file. The
mapping is not included because original acquisition names are private; use
`data/templates/tissue_classifier_map_template.csv` with pseudonymous `image_id`
values.

Classifier JSONs contain no whole-slide pixels or donor metadata.
