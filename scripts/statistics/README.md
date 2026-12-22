# Figure-specific statistics

The statistical scripts are separated by figure because the biological unit,
metric and correction family differ.

- Figure 2: donor-level two-sided Mann–Whitney U, Kruskal–Wallis, pairwise Holm
  adjustment and Cliff's delta.
- Figure 3: donor-level aggregate-density comparisons for both reported DBSCAN
  settings, with pairwise Holm adjustment after eligible Kruskal–Wallis tests.
- Figure 4: top-25 aggregate size, the reported complementary top-5 analysis,
  and trail-like aggregate metrics using primary L120 plus L80/L150
  sensitivity thresholds, with two-sided donor-level Mann–Whitney U and
  Cliff's delta.
- Figure 5: paired-compartment Spearman correlations using two-sided exhaustive
  permutation P values where sample size permits.
- Figure 7: asymptotic and two-sided permutation Spearman P values, BH-FDR for
  the primary matrix/family where specified, and separately labelled Holm
  adjustments for the panel 7c family.
- Supplementary Figure S1: block-level pairwise Mann–Whitney U and linear
  mixed-effects sensitivity models with donor as a random intercept.
- Supplementary Figure S4f: MHC-II density comparisons with Holm adjustment across the four individual region and compartment combinations. The five pooled displays are descriptive because donors can contribute repeated measurements.

`statistical_utils.py` contains the shared implementations. Numerical source
tables—not plotting code—are the public contract.

During final artwork assembly, the Figure 4 trail panels were swapped:
final Figure 4b is trail-like aggregate density and final Figure 4c is
trail-like aggregate length. Earlier source-workbook or script labels may use
the construction order 4b length/4c density.

From the package root, replay the Figure 2 tests using the included workbook:

```sh
python scripts/statistics/figure2_cell_density_statistics.py   --input data/source_data/source_data_github.xlsx
```

The script reads the tissue-area-weighted donor densities from the
`Fig2_donor_level_data` sheet. The output reports the tests and summaries
from those inputs. It does not regenerate the plotted artwork.
