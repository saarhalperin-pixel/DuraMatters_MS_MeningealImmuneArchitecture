# Figure 4d/f and Supplementary Figure S6

Run `python analyze_vascular_associations.py --output results`. Install `requirements.txt` first. Use `--inputs` to select your own input folder with the same table schemas.

The two donor measurement files supply vascular measurements and matched CD45 measurements. The comparison and summary settings files specify the endpoints, groups, regions and test methods; they contain no expected results. Outputs include regional vascular comparisons with Holm correction, within-group correlations with Holm correction, median percentile-bootstrap intervals and mean BCa intervals. Donor ordering and random seeds are retained for reproducibility. The analysis starts from measurements; it does not perform image segmentation.
