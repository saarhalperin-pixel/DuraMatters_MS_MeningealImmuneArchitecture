# Data dictionary

Each workbook contains its own README/data-dictionary sheet. This file records
the conventions shared across the release.

## Identifiers

- `donor_code`, `block_id`, `image_id` and `cluster_id` are pseudonymous study
  identifiers.
- Original scanner filenames and the private identifier crosswalk are not
  included.
- Block identifiers correspond to anonymous archived tissue blocks and do not
  contain directly identifying donor information.

## Groups and markers

- `MS`: multiple sclerosis.
- `ND`: neurodegenerative disease control.
- `NND`: non-neurodegenerative control.
- Meningeal quantitative release tables retain the frozen-tissue markers used
  downstream: CD20, CD138, CD45 and CD68.

## Units

- Coordinates and linear morphometry: micrometres (`µm`).
- Object areas: square micrometres (`µm²`).
- Tissue areas: square millimetres (`mm²`).
- Cell and aggregate densities: counts per `mm²`.
- PLP readout: autofluorescence-corrected positive-area fraction.
- Tortuosity and GM/WM ratios: dimensionless.

## Statistical convention

The donor is the primary biological unit unless a sheet explicitly identifies
a block-level sensitivity analysis. Unqualified Spearman P values are
asymptotic two-sided values; exact permutation P values are explicitly named.
Multiplicity-adjusted values state the correction method and family.

## Missingness

Blank/NA geometry fields can occur for retained legacy cluster rows with too
few non-collinear points for a polygon or skeleton measurement. Their presence
and downstream sensitivity checks are documented in the cluster workbook and
QC scripts; they are not silently deleted.
