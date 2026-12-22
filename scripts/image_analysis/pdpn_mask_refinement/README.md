# PDPN mask refinement

This module refines an accepted PDPN staining envelope on a calibrated DAB optical-density image. It implements the pixel-support step described in Supplementary Note N6. It starts with a DAB image, a boolean tissue mask and a boolean mask of the accepted outlines, all on the same pixel grid. It does not generate those inputs or calculate profile counts, lengths or donor summaries.

Install NumPy and SciPy. Pass a two-dimensional floating-point DAB array and two boolean arrays to `refine_mask`. Supply the calibrated pixel size in micrometres and the two contrast and ridge thresholds. The study used a 2.5 µm grid. To calibrate thresholds for another dataset, calculate `signals` on each matching no-primary control. For each signal, take the 99.5th percentile of the pixels within the usable tissue of each control and use the highest control percentile. Pass those values to the refinement function.

The output is a boolean mask. The function keeps pixels within the accepted envelope that exceed both thresholds. It excludes connected components smaller than four pixels and does not fill gaps. No microscopy data or original specimen identifiers are distributed with this module.

For a command-line run, save the three input arrays as `.npy` files. Pass the measured calibration and control thresholds to the script. The shell variables below stand for those three measured values.

```sh
python refine_pdpn_mask.py --dab dab.npy --tissue tissue.npy --envelope accepted.npy \
  --pixel-um "$PIXEL_UM" --contrast-threshold "$CONTRAST" --ridge-threshold "$RIDGE" \
  --output positive_mask.npy
```
