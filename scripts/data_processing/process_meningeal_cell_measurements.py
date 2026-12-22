#!/usr/bin/env python3
# -*- coding: utf-8 -*-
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

"""
Meningeal cell measurement processing

Purpose
- Analytical processing of QuPath-derived cell detections and tissue annotations.
- Uses a documented, de-identified sample metadata table for linkage and
  grouping.

Scope
- Inputs: per-image detection and tissue-annotation CSV exports,
  and `sample_metadata.csv`, whose documented identifiers must match exactly.
- Outputs: cleaned measurement tables and per-image DBSCAN/aggregate metrics.

Reproducibility notes
- Input directories and output paths are supplied explicitly on the command line.
- Source-system acquisition names are not inferred, repaired, or exported.
"""

import argparse
import warnings
from scipy.spatial import ConvexHull
from sklearn.cluster import DBSCAN
from pathlib import Path
import os
import pandas as pd
import numpy as np
warnings.filterwarnings(action='ignore', category=FutureWarning)


class MeningealCellMeasurementProcessor:
    REQUIRED_METADATA_COLUMNS = {
        'image_id',
        'block_id',
        'donor_id',
        'donor_group',
        'marker',
        'experiment_type',
        'block_type',
        'region',
        'sub_region_1',
        'sub_region_2',
    }

    ALLOWED_DONOR_GROUPS = {'MS', 'ND', 'NND'}

    def __init__(
        self,
        sample_metadata_file,
        detections_directory='detections',
        annotations_directory='annotations',
        output_directory='measurement_outputs',
    ):
        """Initialize the measurement processor with manuscript settings."""
        self.config = {
            # List of DBSCAN parameter combinations: diffuse or large-scale clusters (higher value);compact or tight-scale clusters (lower value)
            'dbscan_params': [
                {'eps_value': 150, 'min_samples': 5},
                {'eps_value': 75, 'min_samples': 10},
            ],
            'min_points_for_spine': 8,  # Minimum number of points for spine analysis
            # Maximum nucleus diameter in um (major axis): ,
            'nucleus_max_diameter_max': 30,
            'nucleus_area_max': 149,  # Maximum nucleus area in µm²
            'nucleus_solidity_min': 0.75,  # Minimum nucleus solidity
            'cell_area_max': 240,  # Maximum cell area in µm²
            'cell_area_min': 12,
            'cell_max_diameter_min': 6,
            'nucleus_cell_area_ratio_max': 0.801,
            # 'hematoxylin_nucleus_std_dev_max':,
            'hematoxylin_nucleus_std_dev_min': 0.02,
            'hematoxylin_cytoplasm_std_dev_max': 0.12,
            'hematoxylin_membrane_mean_max': 0.25,
            'hematoxylin_membrane_std_dev_max': 0.2,
            'hematoxylin_cell_mean_max': 0.55,
            'hematoxylin_cell_std_dev_max': 0.3,
            'hematoxylin_cell_std_dev_min': 0.045
        }

        # Explicit project-independent paths
        self.image_data_dir = Path(detections_directory).expanduser().resolve()
        self.annotation_data_dir = Path(annotations_directory).expanduser().resolve()
        self.sample_metadata_file = Path(sample_metadata_file).expanduser().resolve()
        self.error_logs = pd.DataFrame(columns=['image_name', 'error_message'])
        self.image_with_no_clusters = pd.DataFrame(
            columns=['image_name', 'dbscan_params'])

        # Create output directories
        self.base_dir = Path(output_directory).expanduser().resolve()
        self.cleaned_data_dir = self.base_dir / "filtered_cell_measurements"
        self.stats_dir = self.base_dir / "measurement_tables"
        self.outlier_dir = self.base_dir / "excluded_cell_measurements"
        self.create_directories()

        self.load_sample_metadata()

    def create_directories(self):
        """Create necessary output directories"""
        for dir_path in [self.base_dir, self.cleaned_data_dir, self.stats_dir, self.outlier_dir]:
            Path(dir_path).mkdir(parents=True, exist_ok=True)

    def load_sample_metadata(self):
        """Load and validate the canonical, de-identified sample metadata CSV.

        Metadata identifiers must already be harmonized. The pipeline requires
        the documented columns and exact identifiers rather than inferring
        metadata from filenames.
        """
        if self.sample_metadata_file.suffix.lower() != '.csv':
            raise ValueError(
                'Sample metadata must be provided as a CSV file; Excel workbook '
                'tabs are intentionally unsupported.'
            )
        if not self.sample_metadata_file.is_file():
            raise FileNotFoundError(
                f'Sample metadata file not found: {self.sample_metadata_file}'
            )

        metadata = pd.read_csv(self.sample_metadata_file, dtype=str)
        missing = self.REQUIRED_METADATA_COLUMNS.difference(metadata.columns)
        if missing:
            raise ValueError(
                f'Sample metadata is missing required columns: {sorted(missing)}'
            )
        required_columns = sorted(self.REQUIRED_METADATA_COLUMNS)
        if metadata[required_columns].isna().any().any():
            incomplete = sorted(
                metadata[required_columns].columns[
                    metadata[required_columns].isna().any()
                ].tolist()
            )
            raise ValueError(
                f'Sample metadata contains missing required values: {incomplete}'
            )
        if not metadata['image_id'].is_unique:
            duplicates = sorted(
                metadata.loc[metadata['image_id'].duplicated(False), 'image_id']
                .astype(str)
                .unique()
                .tolist()
            )
            raise ValueError(f'image_id must be unique; duplicates: {duplicates}')

        unexpected_groups = sorted(
            set(metadata['donor_group']) - self.ALLOWED_DONOR_GROUPS
        )
        if unexpected_groups:
            raise ValueError(
                'Unexpected donor_group values. Expected MS, ND, or NND; '
                f'found: {unexpected_groups}'
            )

        # Internal aliases preserve the established analysis-function names.
        self.sample_metadata = metadata.rename(
            columns={'image_id': 'image_name', 'donor_id': 'donor_code'}
        )

    @staticmethod
    def format_column_name(df):
        """
        Standardize column names in DataFrame
        Args:
            df (pd.DataFrame): Input DataFrame
        Returns:
            pd.DataFrame: DataFrame with standardized column names
        """
        # Rename columns from QuPath 0.6.0 to be consistent with QuPath 0.5.1
        name_patterns = {'Nucleus: Hematoxylin': 'Hematoxylin: Nucleus',
                         'Cytoplasm: Hematoxylin': 'Hematoxylin: Cytoplasm',
                         'Membrane: Hematoxylin': 'Hematoxylin: Membrane',
                         'Cell: Hematoxylin': 'Hematoxylin: Cell',
                         'Nucleus: DAB': 'DAB: Nucleus',
                         'Cytoplasm: DAB': 'DAB: Cytoplasm',
                         'Membrane: DAB': 'DAB: Membrane',
                         'Cell: DAB': 'DAB: Cell'}
        df.columns = df.columns.str.replace(
            '|'.join(name_patterns.keys()), lambda x: name_patterns[x.group()], regex=True)

        # Standardize column names
        df.columns = (
            df.columns
            .str.strip()
            .str.lower()
            .str.replace(' ', '_')
            .str.replace('.', '_')
            .str.replace('/', '_')
            .str.replace('^', '')
            .str.replace('µ', 'u')
            .str.replace(':', '')
        )

        columns_mapping = {
            'image': 'image_name',
        }
        df.rename(columns=columns_mapping, inplace=True)

        return df

    @staticmethod
    def add_cell_is_column(df):
        """
        Add cell_is column based on classification and marker
        Args:
            df (pd.DataFrame): Input DataFrame
        Returns:
            pd.DataFrame: DataFrame with added cell_is column
        """
        df['cell_is'] = df.apply(
            lambda row: str(row['marker']) +
            '+' if row['classification'] == 'positive' else str(
                row['marker']) + '-',
            axis=1
        )
        return df

    def load_data(self, data_file, annotation_file=None):
        """
        Load data from various input files
        Args:
            data_file (str): Path to main data file
            annotation_file (str, optional): Path to annotation file
            Metadata are loaded once from the canonical sample metadata CSV.
        """
        self.data_filename = Path(data_file).stem
        annotation_file = annotation_file or Path(data_file).stem
        # Load main data
        data_path = self.image_data_dir / data_file
        if not data_path.is_file():
            raise FileNotFoundError(f'Detection file not found: {data_path}')
        self.data = pd.read_csv(data_path, sep='\t')
        if self.data.shape[1] == 1:  # Try comma separator if tab doesn't work
            self.data = pd.read_csv(data_path, sep=',')
        self.data = self.format_column_name(self.data)
        # QuPath exports may embed the original scanner image name. Public
        # identity comes only from the controlled pseudonymous export filename.
        self.data['image_name'] = Path(data_file).stem

        # Load annotation data if provided
        annotation_txt = self.annotation_data_dir / f'{annotation_file}.txt'
        annotation_csv = self.annotation_data_dir / f'{annotation_file}.csv'
        if annotation_txt.exists():
            self.annotation_data = pd.read_csv(
                annotation_txt, sep='\t')
        elif annotation_csv.exists():
            self.annotation_data = pd.read_csv(
                annotation_csv, sep='\t')
            if self.annotation_data.shape[1] == 1:
                self.annotation_data = pd.read_csv(
                    annotation_csv)
        else:
            raise FileNotFoundError(
                f'Annotation export not found for image_id={Path(data_file).stem!r}'
            )
        if self.annotation_data.empty:
            raise ValueError(
                f'Empty annotation export for image_id={Path(data_file).stem!r}'
            )
        self.annotation_data = self.annotation_data[
            (self.annotation_data['Classification'].str.lower() == 'tissue') & (
                self.annotation_data['ROI'].str.lower() == 'geometry')
        ].drop_duplicates(subset=['Centroid X µm', 'Centroid Y µm', 'Area µm^2'])
        if self.annotation_data.empty:
            raise ValueError(
                f'No tissue geometry found in annotation export for {Path(data_file).stem!r}'
            )
        self.annotation_data = pd.DataFrame({
            'image_name': [Path(data_file).stem],
            'area_um2': [self.annotation_data['Area µm^2'].sum()],
            'perimeter_um': [self.annotation_data['Perimeter µm'].sum()],
        })

        # Every detection file must map to one explicit metadata row.
        expected_image_id = Path(data_file).stem
        if expected_image_id not in set(self.sample_metadata['image_name']):
            raise ValueError(
                f'No sample_metadata.csv row matches image_id={expected_image_id!r}'
            )

    def clean_data(self):
        """Clean and preprocess the data"""
        # Apply morphological filters
        clean_data = self.data[
            (self.data['nucleus_max_diameter_um'] < self.config['nucleus_max_diameter_max']) &
            (self.data['nucleus_area_um2'] < self.config['nucleus_area_max']) &
            ~self.data['nucleus_circularity'].isna() &
            (self.data['nucleus_solidity'] > self.config['nucleus_solidity_min']) &

            (self.data['cell_max_diameter_um'] > self.config['cell_max_diameter_min']) &
            (self.data['cell_area_um2'] < self.config['cell_area_max']) &
            (self.data['cell_area_um2'] > self.config['cell_area_min']) &
            ~self.data['cell_circularity'].isna() &

            (self.data['nucleus_cell_area_ratio'] < self.config['nucleus_cell_area_ratio_max']) &

            (self.data['hematoxylin_nucleus_std_dev_'] > self.config['hematoxylin_nucleus_std_dev_min']) &
            (self.data['hematoxylin_cytoplasm_std_dev_'] < self.config['hematoxylin_cytoplasm_std_dev_max']) &
            (self.data['hematoxylin_membrane_mean'] < self.config['hematoxylin_membrane_mean_max']) &
            (self.data['hematoxylin_membrane_std_dev_'] < self.config['hematoxylin_membrane_std_dev_max']) &
            (self.data['hematoxylin_cell_mean'] < self.config['hematoxylin_cell_mean_max']) &
            (self.data['hematoxylin_cell_std_dev_'] < self.config['hematoxylin_cell_std_dev_max']) &
            (self.data['hematoxylin_cell_std_dev_'] >
             self.config['hematoxylin_cell_std_dev_min'])
        ].copy()

        # Save dropped outliers
        if clean_data.shape[0] < self.data.shape[0]:
            self.outliers = self.data[~self.data.object_id.isin(
                clean_data.object_id.to_list())]
        else:
            self.outliers = pd.DataFrame()

        # Merge with canonical sample metadata.
        if hasattr(self, 'sample_metadata'):
            expected_image_id = Path(self.data_filename).stem
            if 'image_name' not in clean_data.columns:
                clean_data['image_name'] = expected_image_id
            observed_ids = set(clean_data['image_name'].dropna().astype(str))
            if observed_ids != {expected_image_id}:
                raise ValueError(
                    'Detection image identifiers must exactly match the detection '
                    f'filename and sample metadata. Expected {expected_image_id!r}; '
                    f'found {sorted(observed_ids)}'
                )
            clean_data = clean_data.merge(
                self.sample_metadata,
                on='image_name',
                how='left',
                validate='many_to_one',
            )
            if clean_data['donor_code'].isna().any():
                raise ValueError(
                    f'Incomplete metadata merge for image_id={expected_image_id!r}'
                )

        # Merge with annotations if available
        if self.annotation_data is not None:
            clean_data = pd.merge(
                clean_data,
                self.annotation_data,
                on='image_name',
                how='left',
                validate='many_to_one',
            )

        # Add derived columns
        clean_data['nucleus_elongation'] = clean_data['nucleus_min_diameter_um'] / \
            clean_data['nucleus_max_diameter_um']
        clean_data['cell_elongation'] = clean_data['cell_min_diameter_um'] / \
            clean_data['cell_max_diameter_um']

        # Add cell type classification
        if 'classification' in clean_data.columns:
            clean_data = self.add_cell_is_column(clean_data)

        self.cleaned_data = clean_data

        return clean_data

    def calculate_basic_statistics(self):
        """Calculate basic cell statistics"""
        positive_cells = self.cleaned_data[self.cleaned_data['classification'] == 'positive']
        negative_cells = self.cleaned_data[self.cleaned_data['classification'] == 'negative']

        # Calculate areas and densities
        tissue_area_um2 = self.annotation_data['area_um2'].iloc[0]

        tissue_area_mm2 = tissue_area_um2 / 1e6

        self.stats = {
            'total_cells_detected': len(self.cleaned_data),
            'marker': self.cleaned_data['marker'].iloc[0] if 'marker' in self.cleaned_data.columns else None,
            'positive_cells_nr': len(positive_cells),
            'negative_cells_nr': len(negative_cells),
            'positive_cells_proportion': len(positive_cells) / len(self.cleaned_data),
            'negative_cells_proportion': len(negative_cells) / len(self.cleaned_data),
            'tissue_area_mm2': tissue_area_mm2,
            'cellularity_mm2': len(self.cleaned_data) / tissue_area_mm2,
            'positive_density_mm2': len(positive_cells) / tissue_area_mm2,
            'rel_positive_density_mm2': len(positive_cells) / (len(self.cleaned_data) / tissue_area_mm2),
            'negative_density_mm2': len(negative_cells) / tissue_area_mm2,
            'rel_negative_density_mm2': len(negative_cells) / (len(self.cleaned_data) / tissue_area_mm2)
        }

        return self.stats

    def perform_cluster_analysis(self):
        """Perform DBSCAN clustering on positive cells with multiple parameter sets"""
        positive_cells = self.cleaned_data[self.cleaned_data['classification'] == 'positive']
        coordinates = positive_cells[['centroid_x_um', 'centroid_y_um']].values

        # Initialize dictionaries to store results for each parameter set
        self.clustered_cells_dict = {}
        self.cluster_stats_dict = {}
        self.cluster_summary_stats_dict = {}

        # Perform clustering for each parameter combination
        for params in self.config['dbscan_params']:
            eps = params['eps_value']
            min_samples = params['min_samples']
            param_key = f"eps{eps}_min{min_samples}"

            # Perform DBSCAN clustering
            dbscan = DBSCAN(
                eps=eps,
                min_samples=min_samples
            ).fit(coordinates)

            # Create copy of positive cells with cluster labels
            clustered_cells = positive_cells.copy()
            clustered_cells['cluster'] = dbscan.labels_

            # Store results
            self.clustered_cells_dict[param_key] = clustered_cells

            # Calculate cluster statistics for this parameter set
            cluster_stats, cluster_summary_stats = self.calculate_cluster_statistics(
                clustered_cells, dbscan.labels_)

            # Add parameter information to summary stats
            cluster_stats['eps_value'] = eps
            cluster_stats['min_samples'] = min_samples
            cluster_summary_stats.columns = [
                f"{col}_{param_key}" for col in cluster_summary_stats.columns]

            self.cluster_stats_dict[param_key] = cluster_stats
            self.cluster_summary_stats_dict[param_key] = cluster_summary_stats

        return self.cluster_stats_dict, self.cluster_summary_stats_dict

    def calculate_path_length(self, points):
        """Calculate the established convex-hull path length in micrometres."""
        if len(points) < self.config['min_points_for_spine']:
            return 0

        points = np.asarray(points)
        hull = ConvexHull(points)
        hull_points = points[hull.vertices]
        return float(np.linalg.norm(np.diff(hull_points, axis=0), axis=1).sum())

    @staticmethod
    def calculate_convex_hull_area(points):
        """ Calculate the area of a convex hull from a set of points """
        if len(points) < 3:
            return 0
        hull = ConvexHull(points)
        return hull.volume

    @staticmethod
    def calculate_tortuosity_index(points):
        """Calculate the independent Source Data tortuosity index.

        Points are ordered by repeatedly selecting the nearest unvisited point.
        Tortuosity is the ordered path length divided by the straight-line
        distance between the first and last ordered points.
        """
        points = np.asarray(points)
        if len(points) < 2:
            return np.nan

        remaining = points.copy()
        path = [remaining[0]]
        remaining = np.delete(remaining, 0, axis=0)
        while len(remaining) > 0:
            distances = np.linalg.norm(remaining - path[-1], axis=1)
            next_index = int(np.argmin(distances))
            path.append(remaining[next_index])
            remaining = np.delete(remaining, next_index, axis=0)

        ordered_points = np.asarray(path)
        path_length = np.linalg.norm(
            np.diff(ordered_points, axis=0), axis=1
        ).sum()
        direct_distance = np.linalg.norm(
            ordered_points[0] - ordered_points[-1]
        )
        if direct_distance == 0:
            return np.nan
        return float(path_length / direct_distance)

    def calculate_cluster_statistics(self, cells_data, labels):
        """
        Calculate enhanced statistics for each cluster including spine analysis
        Args:
            cells_data (pd.DataFrame): DataFrame containing cell data
            labels (np.array): Cluster labels from DBSCAN
        Returns:
            pd.DataFrame: DataFrame with cluster statistics
        """

        # Calculate area, cell count, and spine characteristics for each cluster
        cluster_stats = []
        unique_clusters = set(labels[labels != -1])  # Exclude noise points

        # If no clusters found, return empty statistics
        if len(unique_clusters) == 0:
            cluster_stats = pd.DataFrame(columns=[
                'cluster_id', 'cell_count', 'area_um2', 'density_um2',
                'spine_length', 'tortuosity_index'
            ])
            summary_cols = ['nr_clusters_of_positive_cells',
                            'density_positive_cells_clusters', 'mean_count_per_cluster', 'mean_cluster_area']
            for top_nr in [5, 10, 25]:
                summary_cols += [
                    f'mean_count_top{top_nr}_clusters_by_count',
                    f'mean_area_top{top_nr}_clusters_by_area',
                    f'nr_top{top_nr}_spines',
                    f'density_top{top_nr}_spines',
                    f'mean_count_top{top_nr}_longest_trails',
                    f'mean_area_top{top_nr}_longest_trails'
                ]
            summary_stats = pd.DataFrame(columns=summary_cols)
            summary_stats['nr_clusters_of_positive_cells'] = [0]
            return cluster_stats, summary_stats

        # Calculate statistics for each cluster
        for cluster_id in unique_clusters:
            cluster_cells = cells_data[cells_data['cluster'] == cluster_id]
            cluster_points = cluster_cells[[
                'centroid_x_um', 'centroid_y_um']].values

            area = self.calculate_convex_hull_area(cluster_points)
            count = len(cluster_points)
            spine_length = self.calculate_path_length(cluster_points)
            tortuosity_index = self.calculate_tortuosity_index(cluster_points)

            cluster_stats.append({
                'cluster_id': cluster_id,
                'cell_count': count,
                'area_um2': area,
                'density_um2': count / area if area > 0 else 0,
                'spine_length': spine_length,
                'tortuosity_index': tortuosity_index,
            })

        # Calculate summary statistics
        nr_clusters = len(unique_clusters)
        tissue_area_mm2 = self.stats['tissue_area_mm2']
        total_cells_detected = self.stats['total_cells_detected']

        # Sort clusters by area and cell count
        clusters_by_area = sorted(
            cluster_stats, key=lambda x: x['area_um2'], reverse=True)
        clusters_by_count = sorted(
            cluster_stats, key=lambda x: x['cell_count'], reverse=True)

        # Compute summary statistics
        summary_stats = {
            'nr_clusters_of_positive_cells': nr_clusters,
            'density_positive_cells_clusters': nr_clusters / tissue_area_mm2,
            'nr_clusters_total_cells_ratio': nr_clusters / total_cells_detected,
            'mean_count_per_cluster': np.mean([stat['cell_count'] for stat in cluster_stats]),
            'mean_cluster_area': np.mean([stat['area_um2'] for stat in cluster_stats])
        }

        # Calculate statistics of top clusters
        for top_nr in [5, 10, 25]:
            top_by_area = clusters_by_area[:top_nr] if len(
                clusters_by_area) >= top_nr else clusters_by_area
            top_by_count = clusters_by_count[:top_nr] if len(
                clusters_by_count) >= top_nr else clusters_by_count

            # Calculate spine-related statistics for top clusters
            clusters_by_spine_length = sorted(
                cluster_stats, key=lambda x: x['spine_length'], reverse=True)
            top_spine_lengths = clusters_by_spine_length[:top_nr] if len(
                clusters_by_spine_length) >= top_nr else clusters_by_spine_length

            summary_stats.update({
                f'mean_count_top{top_nr}_clusters_by_count': np.mean([stat['cell_count'] for stat in top_by_count]),
                f'mean_area_top{top_nr}_clusters_by_area': np.mean([stat['area_um2'] for stat in top_by_area]),
                f'nr_top{top_nr}_spines': len(top_spine_lengths),
                f'density_top{top_nr}_spines': len(top_spine_lengths) / tissue_area_mm2,
                f'mean_count_top{top_nr}_longest_trails': np.mean([stat['cell_count'] for stat in top_spine_lengths]),
                f'mean_area_top{top_nr}_longest_trails': np.mean([stat['area_um2'] for stat in top_spine_lengths])
            })

        return pd.DataFrame(cluster_stats), pd.DataFrame([summary_stats])

    def _merge_stats_files(self, current_stats, new_stats):
        """Replace this image's rows and attach its canonical metadata."""
        new_stats = new_stats.copy()
        new_stats['image_name'] = self.data_filename
        metadata_row = self.sample_metadata.loc[
            self.sample_metadata['image_name'] == self.data_filename
        ].iloc[0]
        for column, value in metadata_row.items():
            if column not in new_stats.columns:
                new_stats[column] = value

        if 'image_name' in current_stats.columns:
            current_stats = current_stats[current_stats['image_name']
                                          != new_stats['image_name'].values[0]]
        combined_stats = pd.concat(
            [current_stats, new_stats], ignore_index=True)
        combined_stats = combined_stats[[
            'image_name'] + [col for col in combined_stats.columns if col != 'image_name']]
        return combined_stats

    @staticmethod
    def _format_decimal(data, decimals=4):
        """Format decimal values for display."""
        numeric_cols = data.select_dtypes(include=np.number).columns
        data[numeric_cols] = data[numeric_cols].map(
            lambda x: f'{x:.{decimals}f}' if np.isreal(x) else x)
        return data

    def save_results(self):
        """Save analysis results to files"""
        # Save one canonical image-level measurement table.
        stats_file = os.path.join(
            self.stats_dir,
            'meningeal_image_measurements.csv',
        )
        current_stats = pd.read_csv(stats_file) if os.path.exists(
            stats_file) else pd.DataFrame()
        new_stats = pd.DataFrame([self.stats])
        new_stats['image_name'] = self.data_filename

        # Create empty list to store all parameter combinations
        all_cluster_summaries = []

        # Combine cluster summary stats for all parameter combinations
        for param_key, summary_stats in self.cluster_summary_stats_dict.items():
            param_summary = summary_stats.copy()
            all_cluster_summaries.append(param_summary)

        # Concatenate all parameter combinations
        combined_cluster_summaries = pd.concat(all_cluster_summaries, axis=1)

        # Merge with basic stats
        new_stats = pd.concat([new_stats, combined_cluster_summaries], axis=1)

        # Merge with canonical sample metadata.
        new_stats = pd.merge(
            new_stats,
            self.sample_metadata[[
                'image_name']+[col for col in self.sample_metadata.columns if col not in new_stats.columns]],
            on='image_name',
            how='inner'
        )

        # Merge with existing statistics
        combined_stats = self._merge_stats_files(current_stats, new_stats)
        combined_stats = self._format_decimal(combined_stats)
        # Order columns
        column_order = [
            'image_name', 'block_id', 'donor_code', 'donor_group', 'marker',
            'experiment_type', 'block_type', 'region', 'sub_region_1',
            'sub_region_2'
        ]
        combined_stats = combined_stats[column_order + [
            col for col in combined_stats.columns if col not in column_order]]
        # Save combined statistics
        combined_stats.to_csv(stats_file, index=False)

        # Save DBSCAN cluster statistics for each parameter combination
        for param_key, cluster_stats in self.cluster_stats_dict.items():
            if cluster_stats.empty:
                self.image_with_no_clusters = pd.concat([self.image_with_no_clusters,
                                                         pd.DataFrame({'image_name': [self.data_filename], 'dbscan_params': [param_key]})],
                                                        ignore_index=True)
                continue
            cluster_stats_file = os.path.join(
                self.stats_dir,
                f'meningeal_cluster_measurements_{param_key}.csv',
            )
            current_cluster_stats = pd.read_csv(cluster_stats_file) if os.path.exists(
                cluster_stats_file) else pd.DataFrame()
            new_cluster_stats = cluster_stats
            combined_cluster_stats = self._merge_stats_files(
                current_cluster_stats, new_cluster_stats)
            self._format_decimal(combined_cluster_stats).to_csv(
                cluster_stats_file, index=False)

        # Save the retained cell-level measurements.
        self.cleaned_data.to_csv(
            os.path.join(self.cleaned_data_dir,
                         f'{self.data_filename}_filtered_cell_measurements.csv'),
            index=False
        )

        # Save dropped outliers
        if not self.outliers.empty:
            self.outliers.to_csv(
                os.path.join(self.outlier_dir,
                             f'{self.data_filename}_excluded_cell_measurements.csv'),
                index=False
            )

    def process_all_images(self):
        """Process every canonical detection export in stable filename order."""
        for data_path in sorted(self.image_data_dir.glob('*.csv')):
            filename = data_path.name
            annotation_id = data_path.stem
            if not (
                (self.annotation_data_dir / f'{annotation_id}.txt').exists()
                or (self.annotation_data_dir / f'{annotation_id}.csv').exists()
            ):
                print(f"Warning: Annotation file not found for {filename}")
                continue

            try:
                self.process_image(filename, annotation_id)
            except Exception as exc:
                print(f"Error processing {filename}: {exc}")
                self.error_logs = pd.concat(
                    [
                        self.error_logs,
                        pd.DataFrame({
                            'image_name': [filename],
                            'error_message': [str(exc)],
                        }),
                    ],
                    ignore_index=True,
                )

        if not self.error_logs.empty:
            self.error_logs.to_csv(
                self.base_dir / 'error_logs.csv',
                index=False,
            )
        if not self.image_with_no_clusters.empty:
            self.image_with_no_clusters.to_csv(
                self.base_dir / 'images_without_clusters.csv',
                index=False,
            )

    def process_image(self, data_file, annotation_file=None):
        """Generate cleaned and aggregate measurements for one image."""
        print(f"Processing {Path(data_file).stem}...")
        self.load_data(data_file, annotation_file)
        self.clean_data()
        self.calculate_basic_statistics()
        self.perform_cluster_analysis()
        self.save_results()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Process canonical meningeal cell measurements.'
    )
    parser.add_argument(
        '--sample-metadata',
        required=True,
        help='Canonical de-identified sample_metadata.csv.',
    )
    parser.add_argument(
        '--detections-directory',
        default='detections',
        help='Directory containing per-image detection CSV files.',
    )
    parser.add_argument(
        '--annotations-directory',
        default='annotations',
        help='Directory containing per-image tissue annotation exports.',
    )
    parser.add_argument(
        '--output-directory',
        default='measurement_outputs',
        help='Directory for cleaned and aggregate measurement tables.',
    )
    args = parser.parse_args()

    processor = MeningealCellMeasurementProcessor(
        sample_metadata_file=args.sample_metadata,
        detections_directory=args.detections_directory,
        annotations_directory=args.annotations_directory,
        output_directory=args.output_directory,
    )
    processor.process_all_images()
    print("Measurement processing completed successfully.")
