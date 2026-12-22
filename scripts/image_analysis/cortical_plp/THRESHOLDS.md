# Cortical PLP classifier thresholds

## Final production classifiers

All three classifiers use the FITC channel and QuPath input resolution
0.3450052445 µm/pixel.

| Classifier | Gaussian sigma | Threshold | Role |
|---|---:|---:|---|
| `PLP_thresh_GM` | 0.5 | 67.465 | PLP-positive area in grey matter |
| `PLP_thresh_WM` | 0.5 | 70.085 | PLP-positive area in white matter |
| `AF_high_FITC` | 0.5 | 131.380 | high-autofluorescence area mask |

The high-AF threshold is above both PLP thresholds. The quantification script
subtracts high-AF-positive area from PLP-positive area, with a lower bound of
zero, before normalizing to ROI area.

## Tissue annotation

The optional cortical tissue-detection classifier uses FITC, Gaussian sigma 4,
threshold 40 and approximately 5.52 µm/pixel input resolution.
