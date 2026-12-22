# Pipeline overview

The workflow is separated by scientific responsibility so that image analysis,
data transformation, statistical inference remain explicit.

1. **Meningeal image analysis.** The QuPath script validates the scanner
   calibration (`0.2736 µm/pixel`), runs Cellpose with the confirmed `cyto3`
   model in a reviewed ROI, applies artifact filters, assigns tissue using an
   explicit local classifier map, applies the bundled object classifier and
   exports measurements.
2. **Cortical image analysis.** Separate QuPath workflows quantify NeuN/MHC-II
   positive cells and PLP-positive area. The PLP workflow applies fixed GM/WM
   thresholds and subtracts high-intensity autofluorescence-positive area in
   area space.
3. **Meningeal processing.** The Python processor standardizes QuPath exports,
   computes cell density, applies both reported DBSCAN settings and derives
   cluster-level morphometry, including spine length and tortuosity.
4. **Aggregation.** The released meningeal block table uses within-block
   medians of image measurements. Donor pooling and selected-aggregate
   outcomes use the analysis-specific rules documented in Methods. See
   the [data-processing guide](../scripts/data_processing/README.md) for commands.
5. **Statistics.** Figure-specific modules perform the donor-level group
   comparisons, effect sizes and cortex–meninges correlations without hiding
   distinct biological units or multiple-testing families in one monolithic
   script.

The locked figure-specific code and README files document the analysis lineage.
For the submitted manuscript, the released Source Data and extended
statistical-output workbooks define the reported numerical values.
