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

"""
Figure 4 immune-aggregate architecture statistics.

This script builds donor-level source tables and statistical summaries for the
Figure 4 aggregate morphometry analyses. It uses image-level metadata and
cluster-level DBSCAN outputs to quantify:

1. aggregate size, expressed as immune-positive cells per aggregate;
2. trail-like aggregate density, expressed as trails per mm2;
3. trail-like aggregate length, expressed in micrometres.

The analysis uses donor-level values as the primary biological unit. Two-group
comparisons use two-sided Mann-Whitney U tests, and effect sizes are reported as
Cliff's delta.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

FROZEN_MARKERS = ["CD20", "CD45", "CD68", "CD138"]
MARKER_ORDER = ["CD20", "CD45", "CD68", "CD138"]
REGION_ORDER = [
    "Leptomeninges",
    "Dura (all)",
    "Midline dura",
    "Superior sagittal sinus",
    "Sinus-associated",
    "Falx",
    "AG-associated",
    "Tentorium",
    "Hemispheric dura",
]
MAIN_TRAIL_DENSITY_REGIONS = [
    "Dura (all)",
    "Midline dura",
    "Hemispheric dura",
    "Superior sagittal sinus",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build Figure 4 source-data and statistics tables."
    )
    parser.add_argument(
        "--basic",
        required=True,
        help="Public image-level measurement workbook or CSV.",
    )
    parser.add_argument(
        "--basic-sheet",
        default="measurements",
        help="Image-level worksheet name; ignored for CSV input.",
    )
    parser.add_argument(
        "--clusters-eps150",
        required=True,
        help="Public cluster-level workbook or CSV containing eps150/min5 rows.",
    )
    parser.add_argument(
        "--clusters-eps150-sheet",
        default="eps150_min5",
        help="Worksheet for eps150/min5; ignored for CSV input.",
    )
    parser.add_argument(
        "--clusters-eps75",
        required=True,
        help="Public cluster-level workbook or CSV containing eps75/min10 rows.",
    )
    parser.add_argument(
        "--clusters-eps75-sheet",
        default="eps75_min10",
        help="Worksheet for eps75/min10; ignored for CSV input.",
    )
    parser.add_argument(
        "--output",
        default="figure4_aggregate_architecture_statistics.xlsx",
        help="Output Excel workbook.",
    )
    return parser.parse_args()


def require_columns(df: pd.DataFrame, columns: Iterable[str], table_name: str) -> None:
    missing = [column for column in columns if column not in df.columns]
    if missing:
        raise ValueError(f"{table_name} is missing required columns: {missing}")


def normalise_text(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.strip().str.lower()


def as_bool(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series.fillna(False)
    return normalise_text(series).isin(["true", "1", "yes", "y"])


def weighted_mean(values: Iterable[float], weights: Iterable[float]) -> float:
    values_array = np.asarray(values, dtype=float)
    weights_array = np.asarray(weights, dtype=float)
    valid = ~np.isnan(values_array) & ~np.isnan(weights_array)
    if valid.sum() == 0:
        return np.nan
    values_array = values_array[valid]
    weights_array = weights_array[valid]
    weight_sum = weights_array.sum()
    if weight_sum <= 0:
        return np.nan
    return float(np.sum(values_array * weights_array) / weight_sum)


def cliffs_delta(ms_values: Iterable[float], control_values: Iterable[float]) -> float:
    ms = np.asarray(list(ms_values), dtype=float)
    controls = np.asarray(list(control_values), dtype=float)
    if len(ms) == 0 or len(controls) == 0:
        return np.nan
    greater = 0
    lower = 0
    for value in ms:
        greater += np.sum(value > controls)
        lower += np.sum(value < controls)
    return float((greater - lower) / (len(ms) * len(controls)))


def cliffs_delta_category(delta: float) -> str:
    if pd.isna(delta):
        return "not calculated"
    magnitude = abs(delta)
    if magnitude < 0.147:
        return "negligible"
    if magnitude < 0.33:
        return "small"
    if magnitude < 0.474:
        return "medium"
    return "large"


def mann_whitney(ms_values: Iterable[float], control_values: Iterable[float]) -> tuple[float, float]:
    ms = np.asarray(list(ms_values), dtype=float)
    controls = np.asarray(list(control_values), dtype=float)
    if len(ms) < 3 or len(controls) < 3:
        return np.nan, np.nan
    result = mannwhitneyu(ms, controls, alternative="two-sided")
    return float(result.statistic), float(result.pvalue)


def assign_donor_groups(series: pd.Series) -> pd.DataFrame:
    group_3 = series.fillna("").astype(str).str.strip()
    group_lower = group_3.str.lower()
    is_ms = group_lower.isin(["ms", "multiple sclerosis"]) | group_lower.str.contains(
        "multiple sclerosis", na=False
    )
    group_2 = np.where(is_ms, "MS", "non-MS")
    return pd.DataFrame({"Donor_Group_3": group_3, "Donor_Group_2": group_2})


def build_region_flags(metadata: pd.DataFrame) -> pd.DataFrame:
    require_columns(
        metadata,
        ["block_type", "region", "sub-region_1", "sub-region_2"],
        "basic metadata",
    )
    anatomical_text = (
        metadata[["region", "sub-region_1", "sub-region_2"]]
        .fillna("")
        .astype(str)
        .agg(" | ".join, axis=1)
        .str.lower()
    )
    block_type = normalise_text(metadata["block_type"])
    peri_sinusal = normalise_text(metadata.get("peri-sinusal", pd.Series("", index=metadata.index)))

    is_leptomeninges = block_type.eq("leptomeninges") | anatomical_text.str.contains(
        "leptomeninges", na=False
    )
    is_dura = block_type.isin(["dura", "dura mater"])
    is_sss = anatomical_text.str.contains("superior sagittal sinus|sss", na=False, regex=True)
    is_falx = anatomical_text.str.contains("falx", na=False)
    is_midline = is_sss | is_falx
    is_sinus_associated = peri_sinusal.eq("yes")
    is_ag = anatomical_text.str.contains("arachnoid granulation", na=False)
    is_tentorium = anatomical_text.str.contains("tentorium", na=False)
    is_hemispheric = anatomical_text.str.contains("hemispheric", na=False)

    return pd.DataFrame(
        {
            "is_leptomeninges": is_leptomeninges,
            "is_dura": is_dura,
            "is_midline": is_midline,
            "is_sss": is_sss,
            "is_sinus_associated": is_sinus_associated,
            "is_falx": is_falx,
            "is_ag": is_ag,
            "is_tentorium": is_tentorium,
            "is_hemispheric": is_hemispheric,
        },
        index=metadata.index,
    )


def expand_regions(metadata: pd.DataFrame) -> pd.DataFrame:
    region_flags = [
        ("Leptomeninges", "is_leptomeninges"),
        ("Dura (all)", "is_dura"),
        ("Midline dura", "is_midline"),
        ("Superior sagittal sinus", "is_sss"),
        ("Sinus-associated", "is_sinus_associated"),
        ("Falx", "is_falx"),
        ("AG-associated", "is_ag"),
        ("Tentorium", "is_tentorium"),
        ("Hemispheric dura", "is_hemispheric"),
    ]
    rows = []
    for index, row in metadata.iterrows():
        for region_label, flag_column in region_flags:
            if bool(row.get(flag_column, False)):
                rows.append((index, region_label))
    if not rows:
        return metadata.iloc[0:0].copy()
    expanded = metadata.loc[[index for index, _ in rows]].copy()
    expanded["Region_Display"] = [region_label for _, region_label in rows]
    return expanded


def read_table(path: Path, sheet_name: str | int = 0) -> pd.DataFrame:
    if path.suffix.lower() in {".xlsx", ".xls"}:
        return pd.read_excel(path, sheet_name=sheet_name, engine="openpyxl")
    return pd.read_csv(path)


def prepare_metadata(basic_path: Path, sheet_name: str) -> pd.DataFrame:
    basic = read_table(basic_path, sheet_name)
    basic = basic.rename(
        columns={
            "image_ID": "image_name",
            "image_id": "image_name",
            "sub_region_1": "sub-region_1",
            "sub_region_2": "sub-region_2",
        }
    )
    require_columns(
        basic,
        [
            "image_name",
            "marker",
            "donor_code",
            "donor_group",
            "block_id",
            "block_type",
            "region",
            "sub-region_1",
            "sub-region_2",
            "experiment_type",
            "tissue_area_mm2",
        ],
        "basic metadata",
    )

    basic = basic.copy()
    basic["marker"] = basic["marker"].astype(str).str.strip().str.upper()
    basic["experiment_type"] = normalise_text(basic["experiment_type"])
    frozen = basic[
        basic["experiment_type"].eq("frozen") & basic["marker"].isin(FROZEN_MARKERS)
    ].copy()
    groups = assign_donor_groups(frozen["donor_group"])
    frozen["Donor_Group_3"] = groups["Donor_Group_3"].values
    frozen["Donor_Group_2"] = groups["Donor_Group_2"]
    frozen["tissue_area_mm2"] = pd.to_numeric(frozen["tissue_area_mm2"], errors="coerce")

    region_flags = build_region_flags(frozen)
    return pd.concat(
        [frozen.reset_index(drop=True), region_flags.reset_index(drop=True)],
        axis=1,
    )


def read_cluster_table(path: Path, sheet_name: str) -> pd.DataFrame:
    clusters = read_table(path, sheet_name)
    clusters = clusters.rename(
        columns={
            "image_ID": "image_name",
            "image_id": "image_name",
            "cluster_ID": "cluster_id",
            "cluster_cell_count": "cell_count",
        }
    )
    require_columns(clusters, ["image_name", "marker", "cluster_id", "cell_count"], str(path))
    clusters = clusters.copy()
    clusters["marker"] = clusters["marker"].astype(str).str.strip().str.upper()
    clusters["cell_count"] = pd.to_numeric(clusters["cell_count"], errors="coerce")
    if "spine_length" not in clusters.columns and "spine_length_um" in clusters.columns:
        clusters = clusters.rename(columns={"spine_length_um": "spine_length"})
    return clusters


def attach_cluster_region_flags(
    metadata: pd.DataFrame,
    cluster_tables: Iterable[pd.DataFrame],
) -> pd.DataFrame:
    """Use public cluster flags where available, retaining text-derived fallbacks."""
    flag_columns = [
        "is_leptomeninges", "is_dura", "is_midline", "is_sss",
        "is_sinus_associated", "is_falx", "is_ag", "is_tentorium",
        "is_hemispheric",
    ]
    available = []
    for table in cluster_tables:
        columns = ["image_name", "marker"] + [
            column for column in flag_columns if column in table.columns
        ]
        if len(columns) > 2:
            available.append(table[columns].copy())
    if not available:
        return metadata

    reference = pd.concat(available, ignore_index=True)
    for column in flag_columns:
        if column in reference.columns:
            reference[column] = as_bool(reference[column])
    reference = (
        reference.groupby(["image_name", "marker"], dropna=False)[
            [column for column in flag_columns if column in reference.columns]
        ]
        .max()
        .reset_index()
    )
    merged = metadata.merge(
        reference,
        on=["image_name", "marker"],
        how="left",
        suffixes=("", "_cluster"),
        validate="one_to_one",
    )
    for column in flag_columns:
        cluster_column = f"{column}_cluster"
        if cluster_column in merged.columns:
            has_reference = merged[cluster_column].notna()
            merged.loc[has_reference, column] = as_bool(
                merged.loc[has_reference, cluster_column]
            )
            merged = merged.drop(columns=cluster_column)
    return merged


def compute_image_cluster_size(clusters: pd.DataFrame, setting_label: str) -> pd.DataFrame:
    clusters = clusters[clusters["marker"].isin(FROZEN_MARKERS)].copy()

    def summarise_image(image_clusters: pd.DataFrame) -> pd.Series:
        cell_counts = (
            image_clusters["cell_count"].dropna().sort_values(ascending=False).to_numpy()
        )
        if len(cell_counts) == 0:
            return pd.Series(
                {
                    "N_Clusters": 0,
                    "cells_mean_top25": np.nan,
                    "cells_mean_top5": np.nan,
                    "cells_max_top25": np.nan,
                }
            )
        top25 = cell_counts[:25]
        top5 = cell_counts[:5]
        return pd.Series(
            {
                "N_Clusters": len(cell_counts),
                "cells_mean_top25": float(np.mean(top25)),
                "cells_mean_top5": float(np.mean(top5)),
                "cells_max_top25": float(np.max(top25)),
            }
        )

    image_table = (
        clusters.groupby(["image_name", "marker"], dropna=False)
        .apply(summarise_image)
        .reset_index()
    )
    image_table["DBSCAN_Setting"] = setting_label
    return image_table


def summarise_cluster_size(
    metadata: pd.DataFrame,
    image_metrics: pd.DataFrame,
    value_column: str,
    setting_label: str,
    metric_label: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    image_columns = ["image_name", "marker", "N_Clusters", value_column]
    merged = metadata.merge(image_metrics[image_columns], on=["image_name", "marker"], how="left")
    merged["DBSCAN_Setting"] = setting_label
    merged["Metric"] = metric_label
    merged["N_Clusters"] = merged["N_Clusters"].fillna(0).astype(int)
    merged["Value"] = merged[value_column]

    block_group = [
        "donor_code",
        "Donor_Group_3",
        "Donor_Group_2",
        "marker",
        "block_id",
        "Region_Display",
        "DBSCAN_Setting",
        "Metric",
    ]

    def summarise_block(block: pd.DataFrame) -> pd.Series:
        return pd.Series(
            {
                "block_area_mm2": float(np.nansum(block["tissue_area_mm2"])),
                "Value_block_weighted_mean": weighted_mean(
                    block["Value"], block["tissue_area_mm2"]
                ),
                "N_Clusters_sum_images": int(np.nansum(block["N_Clusters"])),
                "N_Images": int(len(block)),
                "N_Images_withClusters": int(np.sum(block["N_Clusters"] > 0)),
            }
        )

    block_table = merged.groupby(block_group, dropna=False).apply(summarise_block).reset_index()

    donor_group = [
        "donor_code",
        "Donor_Group_3",
        "Donor_Group_2",
        "marker",
        "Region_Display",
        "DBSCAN_Setting",
        "Metric",
    ]

    def summarise_donor(donor_blocks: pd.DataFrame) -> pd.Series:
        non_missing = donor_blocks.dropna(subset=["Value_block_weighted_mean"])
        donor_value = (
            weighted_mean(non_missing["Value_block_weighted_mean"], non_missing["block_area_mm2"])
            if len(non_missing) > 0
            else np.nan
        )
        return pd.Series(
            {
                "donor_area_mm2": float(np.nansum(donor_blocks["block_area_mm2"])),
                "Value": donor_value,
                "N_Clusters_sum_blocks": int(np.nansum(donor_blocks["N_Clusters_sum_images"])),
                "N_Blocks": int(len(donor_blocks)),
                "N_Blocks_withValue": int(len(non_missing)),
            }
        )

    donor_table = block_table.groupby(donor_group, dropna=False).apply(summarise_donor).reset_index()
    stats_table = compute_group_statistics(donor_table, "Value")
    return donor_table, stats_table


def remove_cluster_metadata_columns(clusters: pd.DataFrame) -> pd.DataFrame:
    columns_to_remove = [
        "donor_code",
        "donor_group",
        "group_2",
        "group_3",
        "sex",
        "age",
        "clinical_diagnosis",
        "block_id",
        "block_type",
        "region",
        "sub-region_1",
        "sub-region_2",
        "peri-sinusal",
        "experiment_type",
        "slide_name",
        "is_falx",
        "is_sss",
        "is_midline",
        "is_tentorium",
        "is_hemispheric",
        "is_ag",
        "is_sinus_associated",
        "is_leptomeninges",
        "is_dura",
    ]
    return clusters.drop(columns=[c for c in columns_to_remove if c in clusters.columns], errors="ignore")


def summarise_trails(
    clusters_raw: pd.DataFrame,
    metadata: pd.DataFrame,
    setting_label: str,
    length_threshold_um: float = 120.0,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    require_columns(clusters_raw, ["spine_length", "is_spine_like"], "cluster table")
    clusters = remove_cluster_metadata_columns(clusters_raw).copy()
    # Cluster labels are unique within each image, not across images.
    clusters["cluster_id"] = list(zip(clusters["image_name"], clusters["marker"], clusters["cluster_id"]))
    clusters = clusters[clusters["marker"].isin(FROZEN_MARKERS)].copy()
    clusters["spine_length"] = pd.to_numeric(clusters["spine_length"], errors="coerce")
    clusters["trail_like"] = as_bool(clusters["is_spine_like"]) & (
        clusters["spine_length"].fillna(0) >= length_threshold_um
    )

    meta_columns = [
        "image_name",
        "donor_code",
        "Donor_Group_3",
        "Donor_Group_2",
        "marker",
        "block_id",
        "tissue_area_mm2",
        "Region_Display",
    ]
    image_regions = metadata[meta_columns].copy()
    clusters = clusters.merge(image_regions, on=["image_name", "marker"], how="left")

    block_keys = [
        "donor_code",
        "Donor_Group_3",
        "Donor_Group_2",
        "marker",
        "block_id",
        "Region_Display",
    ]
    block_area = (
        image_regions.groupby(block_keys, dropna=False)
        .agg(block_area_mm2=("tissue_area_mm2", "sum"))
        .reset_index()
    )
    trail_counts = (
        clusters[clusters["trail_like"]]
        .groupby(block_keys, dropna=False)
        .agg(trail_like_clusters_sum=("cluster_id", "nunique"))
        .reset_index()
    )
    block_table = block_area.merge(trail_counts, on=block_keys, how="left")
    block_table["trail_like_clusters_sum"] = (
        block_table["trail_like_clusters_sum"].fillna(0).astype(int)
    )

    trail_clusters = clusters[clusters["trail_like"]].sort_values(
        ["donor_code", "block_id", "marker", "Region_Display", "spine_length"],
        ascending=[True, True, True, True, False],
    )
    trail_clusters["rank_in_block"] = (
        trail_clusters.groupby(["donor_code", "block_id", "marker", "Region_Display"], dropna=False)
        .cumcount()
        .add(1)
    )
    top_trails = trail_clusters[trail_clusters["rank_in_block"] <= 25]
    block_length = (
        top_trails.groupby(block_keys, dropna=False)
        .agg(
            trail_length_top25_median_um=("spine_length", "median"),
            trail_length_top25_mean_um=("spine_length", "mean"),
            trail_length_top25_max_um=("spine_length", "max"),
            n_trails_in_top25=("spine_length", "size"),
        )
        .reset_index()
    )
    block_table = block_table.merge(block_length, on=block_keys, how="left")

    donor_density = (
        block_table.groupby(
            ["donor_code", "Donor_Group_3", "Donor_Group_2", "marker", "Region_Display"],
            dropna=False,
        )
        .agg(
            donor_area_mm2=("block_area_mm2", "sum"),
            trail_like_clusters_sum=("trail_like_clusters_sum", "sum"),
        )
        .reset_index()
    )
    donor_density["Value"] = np.where(
        donor_density["donor_area_mm2"] > 0,
        donor_density["trail_like_clusters_sum"] / donor_density["donor_area_mm2"],
        np.nan,
    )
    donor_density["Metric"] = "Trail-like aggregate density per mm2"
    donor_density["DBSCAN_Setting"] = setting_label
    donor_density["Trail_Length_Threshold_um"] = length_threshold_um

    def donor_length_summary(donor_blocks: pd.DataFrame, column: str) -> float:
        non_missing = donor_blocks.dropna(subset=[column])
        if len(non_missing) == 0:
            return np.nan
        return weighted_mean(non_missing[column], non_missing["block_area_mm2"])

    donor_length = (
        block_table.groupby(
            ["donor_code", "Donor_Group_3", "Donor_Group_2", "marker", "Region_Display"],
            dropna=False,
        )
        .apply(
            lambda donor_blocks: pd.Series(
                {
                    "donor_area_mm2": float(np.nansum(donor_blocks["block_area_mm2"])),
                    "trail_like_clusters_sum": int(np.nansum(donor_blocks["trail_like_clusters_sum"])),
                    "trail_length_top25_median_um": donor_length_summary(
                        donor_blocks, "trail_length_top25_median_um"
                    ),
                    "trail_length_top25_mean_um": donor_length_summary(
                        donor_blocks, "trail_length_top25_mean_um"
                    ),
                    "trail_length_top25_max_um": donor_length_summary(
                        donor_blocks, "trail_length_top25_max_um"
                    ),
                }
            )
        )
        .reset_index()
    )
    donor_length["Metric"] = "Trail-like aggregate length among qualifying trails"
    donor_length["DBSCAN_Setting"] = setting_label
    donor_length["Trail_Length_Threshold_um"] = length_threshold_um

    density_stats = compute_group_statistics(
        donor_density[donor_density["Region_Display"].isin(MAIN_TRAIL_DENSITY_REGIONS)],
        "Value",
        metric_column_name="trail_like_density_per_mm2",
    )
    density_stats["Metric"] = "Trail-like aggregate density per mm2"
    density_stats["Trail_Length_Threshold_um"] = length_threshold_um
    density_stats["DBSCAN_Setting"] = setting_label

    length_stats = []
    for value_column, metric_name in [
        ("trail_length_top25_median_um", "Trail length, median of up to 25 longest trails"),
        ("trail_length_top25_mean_um", "Trail length, mean of up to 25 longest trails"),
        ("trail_length_top25_max_um", "Trail length, maximum among up to 25 longest trails"),
    ]:
        stats = compute_group_statistics(
            donor_length,
            value_column,
            metric_column_name=value_column,
        )
        stats["Metric"] = metric_name
        stats["Trail_Length_Threshold_um"] = length_threshold_um
        stats["DBSCAN_Setting"] = setting_label
        length_stats.append(stats)

    stats_table = pd.concat([density_stats, *length_stats], ignore_index=True)
    return donor_length, donor_density, stats_table


def compute_group_statistics(
    donor_table: pd.DataFrame,
    value_column: str,
    metric_column_name: str | None = None,
) -> pd.DataFrame:
    metric_column_name = metric_column_name or value_column
    rows = []
    group_columns = ["marker", "Region_Display"]
    if "DBSCAN_Setting" in donor_table.columns:
        group_columns.append("DBSCAN_Setting")
    if "Metric" in donor_table.columns:
        group_columns.append("Metric")

    for group_values, subset in donor_table.groupby(group_columns, dropna=False):
        if not isinstance(group_values, tuple):
            group_values = (group_values,)
        row = dict(zip(group_columns, group_values))
        ms_values = subset.loc[subset["Donor_Group_2"].eq("MS"), value_column].dropna().to_numpy()
        control_values = subset.loc[
            subset["Donor_Group_2"].eq("non-MS"), value_column
        ].dropna().to_numpy()
        statistic, p_value = mann_whitney(ms_values, control_values)
        delta = cliffs_delta(ms_values, control_values) if len(ms_values) and len(control_values) else np.nan
        row.update(
            {
                "metric_column": metric_column_name,
                "n_MS": len(ms_values),
                "n_nonMS": len(control_values),
                "median_MS": np.nanmedian(ms_values) if len(ms_values) else np.nan,
                "median_nonMS": np.nanmedian(control_values) if len(control_values) else np.nan,
                "mean_MS": np.nanmean(ms_values) if len(ms_values) else np.nan,
                "mean_nonMS": np.nanmean(control_values) if len(control_values) else np.nan,
                "U": statistic,
                "p_MW": p_value,
                "cliffs_delta": delta,
                "cliffs_delta_category": cliffs_delta_category(delta),
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def format_for_output(df: pd.DataFrame) -> pd.DataFrame:
    output = df.copy()
    if "marker" in output.columns:
        output["marker"] = pd.Categorical(output["marker"], MARKER_ORDER, ordered=True)
    if "Region_Display" in output.columns:
        output["Region_Display"] = pd.Categorical(
            output["Region_Display"], REGION_ORDER, ordered=True
        )
    sort_columns = [
        column
        for column in ["DBSCAN_Setting", "Metric", "marker", "Region_Display", "Donor_Group_2", "donor_code"]
        if column in output.columns
    ]
    if sort_columns:
        output = output.sort_values(sort_columns)
    return output


def write_readme(writer: pd.ExcelWriter, args: argparse.Namespace) -> None:
    readme = pd.DataFrame(
        [
            ["Input image measurements", str(args.basic)],
            ["Input clusters, broader scale", str(args.clusters_eps150)],
            ["Input clusters, compact scale", str(args.clusters_eps75)],
            ["Primary unit of inference", "Donor-level marker-region values"],
            ["Region assignment", "Boolean region flags derived from block_type, anatomical region fields, and peri-sinusal annotation"],
            ["Aggregation", "Image-level values were summarized at block level and then aggregated to donor level using tissue-area weights"],
            ["Aggregate-size summary", "Mean cell count among up to 25 largest aggregates, plus the reported complementary top-5 analysis"],
            ["Trail-like definition", "Cluster marked as spine-like and exceeding the stated length threshold; primary threshold is 120 um"],
            ["Trail-density zero handling", "Donors without qualifying trails retain zero density"],
            ["Trail-length zero handling", "Trail length is conditional on at least one qualifying trail; donors without qualifying trails are NA"],
            ["Statistical test", "Two-sided Mann-Whitney U test for MS versus non-MS donor-level comparisons"],
            ["Effect size", "Cliff's delta with standard magnitude category"],
        ],
        columns=["Item", "Description"],
    )
    readme.to_excel(writer, sheet_name="0_README", index=False)


def main() -> None:
    args = parse_args()
    basic_path = Path(args.basic)
    clusters_eps150_path = Path(args.clusters_eps150)
    clusters_eps75_path = Path(args.clusters_eps75)
    output_path = Path(args.output)

    metadata = prepare_metadata(basic_path, args.basic_sheet)
    clusters_eps150 = read_cluster_table(
        clusters_eps150_path, args.clusters_eps150_sheet
    )
    clusters_eps75 = read_cluster_table(
        clusters_eps75_path, args.clusters_eps75_sheet
    )
    metadata = attach_cluster_region_flags(
        metadata, [clusters_eps150, clusters_eps75]
    )
    metadata = expand_regions(metadata)

    image_eps150 = compute_image_cluster_size(clusters_eps150, "eps150_min5")
    image_eps75 = compute_image_cluster_size(clusters_eps75, "eps75_min10")

    aggregate_size_outputs = []
    aggregate_size_stats = []
    size_metrics = [
        ("cells_mean_top25", "Aggregate size, mean cells among up to 25 largest aggregates"),
        ("cells_mean_top5", "Aggregate size, mean cells among up to 5 largest aggregates"),
    ]
    for setting_label, image_table in [("eps150_min5", image_eps150), ("eps75_min10", image_eps75)]:
        for value_column, metric_label in size_metrics:
            donor_table, stats_table = summarise_cluster_size(
                metadata, image_table, value_column, setting_label, metric_label
            )
            aggregate_size_outputs.append(donor_table)
            aggregate_size_stats.append(stats_table)

    trail_outputs = []
    trail_stats_outputs = []
    for setting_label, cluster_table in [
        ("eps150_min5", clusters_eps150),
        ("eps75_min10", clusters_eps75),
    ]:
        # L120 is the reported primary definition. L80 and L150 are retained
        # as the prespecified lower/upper sensitivity thresholds.
        for threshold in [80.0, 120.0, 150.0]:
            donor_length, donor_density, stats_table = summarise_trails(
                cluster_table, metadata, setting_label, threshold
            )
            trail_outputs.append((setting_label, threshold, donor_length, donor_density))
            trail_stats_outputs.append(stats_table)

    with pd.ExcelWriter(output_path, engine="openpyxl") as writer:
        write_readme(writer, args)

        for donor_table in aggregate_size_outputs:
            metric = donor_table["Metric"].iloc[0]
            setting = donor_table["DBSCAN_Setting"].iloc[0]
            suffix = "top5mean" if "top 5" in metric.lower() else "top25mean"
            sheet_name = f"4A_{setting}_{suffix}"[:31]
            format_for_output(donor_table).to_excel(writer, sheet_name=sheet_name, index=False)

        all_size_stats = pd.concat(aggregate_size_stats, ignore_index=True)
        format_for_output(all_size_stats).to_excel(writer, sheet_name="4A_STATS", index=False)

        for setting, threshold, donor_length, donor_density in trail_outputs:
            threshold_label = f"L{int(threshold)}"
            length_sheet = f"4B_{setting}_{threshold_label}_length"[:31]
            density_sheet = f"4C_{setting}_{threshold_label}_density"[:31]
            format_for_output(donor_length).to_excel(writer, sheet_name=length_sheet, index=False)
            format_for_output(donor_density).to_excel(writer, sheet_name=density_sheet, index=False)

        all_trail_stats = pd.concat(trail_stats_outputs, ignore_index=True)
        format_for_output(all_trail_stats).to_excel(writer, sheet_name="4BC_STATS", index=False)

    print(f"Wrote {output_path}")


if __name__ == "__main__":
    main()
