# Released numerical data

`source_data/` contains the figure-level Source Data and extended
statistical-output workbooks. `processed/` contains the privacy-clean numerical
inputs needed to understand or repeat the processing and statistical workflow.
`templates/` contains generic mappings for use with another QuPath project.

`processed/figure7b_paired_correlations_github.csv` is the privacy-clean
paired-long donor input corresponding to the complete Figure 7b correlation
matrix.

The data release does not contain raw microscopy images, clinical narratives,
scanner filenames or private identifier crosswalks. Each workbook contains a
README or contents sheet describing its rows, fields, units, missingness and
analysis level.

The nine controlled workbooks and the Figure 7b paired-long CSV must be used
without deleting rows. Optional QC and sensitivity scripts write separate
outputs and do not modify these files.
