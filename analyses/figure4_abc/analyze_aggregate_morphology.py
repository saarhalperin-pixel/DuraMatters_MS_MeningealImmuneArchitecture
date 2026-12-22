#!/usr/bin/env python3
# Copyright (c) 2026 The Dura Matters authors
# SPDX-License-Identifier: CC-BY-4.0
#
# This file is part of the Dura Matters reproducibility package.
# If you reuse or adapt it, cite the associated Dura Matters manuscript,
# identify the reused material, and indicate whether changes were made.
#
# This software is provided "as is", without warranties or conditions of any
# kind. It is intended for research and reproducibility, not clinical or
# diagnostic use. Users are responsible for validating the code for their
# intended application.
# See the package-level LICENSE and README.md for full licensing and
# attribution information.

"""Calculate Figure 4a-c summaries from image measurements and cluster tables."""
from pathlib import Path
import argparse
import importlib.util
import pandas as pd

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--inputs', type=Path, default=ROOT / 'inputs')
parser.add_argument('--output', required=True, type=Path)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=False)
spec = importlib.util.spec_from_file_location('analysis', ROOT.parents[1] / 'scripts/statistics/figure4_aggregate_architecture_statistics.py')
analysis = importlib.util.module_from_spec(spec)
spec.loader.exec_module(analysis)
# CSV exports can represent boolean flags as either strings or numeric floats.
analysis.as_bool = lambda s: s.fillna('').astype(str).str.strip().str.lower().isin(['true', '1', '1.0', 'yes', 'y'])
metadata = analysis.expand_regions(analysis.prepare_metadata(args.inputs / 'image_measurements.csv', 'measurements'))
if metadata.duplicated(['image_name', 'marker', 'Region_Display']).any():
    raise ValueError('Duplicate image, marker and region keys')
donors, tests = [], []
for setting in ['eps150_min5', 'eps75_min10']:
    clusters = pd.read_csv(args.inputs / f'clusters_{setting}.csv', float_precision='round_trip').rename(columns={
        'image_ID': 'image_name', 'original_cluster_label': 'cluster_id',
        'cluster_cell_count': 'cell_count', 'spine_length_um': 'spine_length'})
    clusters.marker = clusters.marker.str.upper()
    if clusters.duplicated(['image_name', 'marker', 'cluster_id']).any():
        raise ValueError('Duplicate cluster identifiers within an image and marker')
    if not set(clusters.image_name).issubset(set(metadata.image_name)):
        raise ValueError('Cluster images missing from image measurements')
    if setting == 'eps150_min5':
        image_size = analysis.compute_image_cluster_size(clusters, setting)
        size, _ = analysis.summarise_cluster_size(metadata, image_size, 'cells_mean_top25', setting, 'Aggregate size')
        size.to_csv(args.output / 'panel_a_donors.csv', index=False)
    for threshold in [80., 120., 150.]:
        length, density, statistics = analysis.summarise_trails(clusters, metadata, setting, threshold)
        donors.append(density)
        tests.append(statistics)
        if setting == 'eps150_min5' and threshold == 120:
            density.to_csv(args.output / 'panel_b_donors.csv', index=False)
            length.to_csv(args.output / 'panel_c_donors.csv', index=False)
pd.concat(donors, ignore_index=True).to_csv(args.output / 'All_density_donors.csv', index=False)
pd.concat(tests, ignore_index=True).to_csv(args.output / 'All_trail_statistics.csv', index=False)
