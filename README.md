# Dura Matters: meningeal immune architecture

## Associated manuscript

- **Article title:** Dura matters: B-cell aggregation characterizes the human dura in multiple sclerosis
- **Journal:** Acta Neuropathologica
- **Authors:** Tom S. Halperin, Maarten E. Witte, Bert A. ’t Hart, Thanh-Nam Le, Matilde Villa, Giulia Bergamaschi, Geert J. Schenk, Helga E. de Vries, Carla Rodriguez-Mogeda
- **Corresponding author:** Helga E. de Vries (he.devries@amsterdamumc.nl), Molecular Cell Biology and Immunology, Amsterdam UMC location Vrije Universiteit Amsterdam, De Boelelaan 1117, Amsterdam, The Netherlands.
- **Corresponding author:** Geert J. Schenk (g.schenk@amsterdamumc.nl), Anatomy and Neurosciences, Amsterdam UMC location Vrije Universiteit Amsterdam, De Boelelaan 1117, Amsterdam, The Netherlands.


Online Resource 4 contains Python and QuPath Groovy code, classifiers,
analysis settings and coded numerical inputs supporting the manuscript.

## Installation

Use Python 3.11 or newer. From this folder:

~~~sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r environment/requirements.txt
~~~

QuPath scripts run within QuPath, using the extensions and classifiers
described in [Image analysis](scripts/image_analysis/README.md).

## Analysis workflow

| Step | Files and instructions |
|---|---|
| 1. Detect and classify meningeal cells in QuPath | [Main Groovy script](scripts/image_analysis/meningeal/detect_classify_export_cells.groovy) and [classifiers](scripts/image_analysis/meningeal/CLASSIFIERS.md) |
| 2. Filter exported detections and run DBSCAN | [Post-detection Python pipeline](scripts/data_processing/process_meningeal_cell_measurements.py) |
| 3. Summarize blocks and donors | [Data-processing instructions](scripts/data_processing/README.md) |
| Quantify cortical NeuN, MHC-II and PLP | [QuPath scripts and setup](scripts/image_analysis/README.md) |
| Classify CD45 staining and refine PDPN masks | [CD45](scripts/image_analysis/cd45/README.md); [PDPN](scripts/image_analysis/pdpn_mask_refinement/README.md) |
| Calculate figure-specific tests and correlations | [Statistical analyses](scripts/statistics/README.md) |
| Calculate Figure 4a–c aggregate size, trail density and length | [Figure 4a–c](analyses/figure4_abc/README.txt) |
| Calculate Figure 4d,f vascular comparisons and CD45 correlations | [Figure 4d,f](analyses/figure4_df/README.md) |
| Calculate cluster and cell counts for Supplementary Figure S5d–g | [Figure S5](analyses/supplement_s5/README.md) |

The Source Data and statistical-output workbooks are in data/source_data/.
Image-, block-, cluster- and donor-level inputs are in data/processed/.
Metadata templates for other datasets are in data/templates/.
See the [data dictionary](docs/data_dictionary.md) for column definitions.

## Run the published analyses

These commands start from the included measurements. Run from this folder
and use new output locations.

~~~sh
python scripts/statistics/figure2_cell_density_statistics.py --input data/source_data/source_data_github.xlsx
python analyses/figure4_abc/analyze_aggregate_morphology.py --output results/figure4_abc
python analyses/figure4_df/analyze_vascular_associations.py --output results/figure4_df
python analyses/adjusted_models/fit_adjusted_models.py --output results/adjusted_models
python analyses/supplement_s6_correlations/analyze_immune_vascular_correlations.py --output results/figure_s6
python analyses/supplement_s5/calculate_cluster_counts.py --output s5_cluster_counts.csv
~~~

The adjusted-model script calculates the MS–non-MS estimates and confidence
intervals for five outcomes, accounting for sampled block count and combined
CD31/PDPN length. The S6 script calculates original-series immune–vascular
correlations. Each analysis has its own input measurements.

Use --help for input and output options in the other figure-specific scripts.
Figures 4b and 4c report trail density and trail length, respectively;
some source labels retain their earlier order.

## Scope and settings

The meningeal pipeline uses DBSCAN settings of ε = 150 µm with a minimum of
5 cells and ε = 75 µm with a minimum of 10 cells. Coordinates are in
micrometres. Figure 4 uses a primary trail-length threshold of 120 µm, with
80 and 150 µm sensitivity analyses. Figure-specific scripts retain the
reported test methods, correction families and random seeds.

Image analysis requires microscopy images and the specified QuPath setup.
The supplied cohort analyses start from processed measurements. The CD45
module classifies detected cells; the PDPN module refines accepted masks.
Neither alone constitutes the full detection or segmentation workflow.
Raw images are subject to the access conditions described in the manuscript.
Numerical inputs preserve the published inclusion and aggregation rules.

## Licence and citation

See LICENSE and CITATION.cff. Unless otherwise stated, materials are provided
under CC BY 4.0. Cite the manuscript and identify modifications.
MANIFEST.tsv and SHA256SUMS provide a file inventory and integrity checks.
