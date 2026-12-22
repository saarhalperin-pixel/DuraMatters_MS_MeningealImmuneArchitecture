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
Reproducible analysis pipeline for Figure 3 cluster-density analyses.

The pipeline loads donor-level immune aggregate data, recomputes aggregate density
as clusters per mm2, generates plotting tables, and performs donor-level
statistical testing for MS versus non-MS and MS/ND/NND comparisons.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
from scipy import stats

from statistical_utils import holm_adjust


@dataclass(frozen=True)
class Config:
    input_file: str
    input_sheet: str = "Fig3_donor_level_data"
    output_dir: str = "figure3_cluster_density_outputs"
    settings: tuple[str, ...] = ("eps150_min5", "eps75_min10")
    main_regions: tuple[str, ...] = ("dura", "midline", "hemi", "lepto")
    main_markers: tuple[str, ...] = ("cd20", "cd138")
    heatmap_regions: tuple[str, ...] = ("lepto", "dura", "sinus", "midline", "sss", "falx", "hemi", "tent")
    heatmap_markers: tuple[str, ...] = ("cd20", "cd138", "cd45", "cd68")
    mwu_method: str = "asymptotic"
DENSITY_COL = "cluster_density_mm2"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Recompute Figure 3 donor-level cluster-density statistics."
    )
    parser.add_argument(
        "--input",
        required=True,
        help="CSV or Excel file containing the Figure 3 donor-level table.",
    )
    parser.add_argument(
        "--sheet",
        default="Fig3_donor_level_data",
        help="Excel worksheet name; ignored for CSV input.",
    )
    parser.add_argument(
        "--output-dir",
        default="figure3_cluster_density_outputs",
        help="Directory for numerical outputs.",
    )
    return parser.parse_args()


def normalize_region(value: str) -> str:
    text = str(value).strip().lower()
    if "all regions" in text or text == "dura":
        return "dura"
    if "midline" in text:
        return "midline"
    if "hemesspheric" in text or "hemispheric" in text:
        return "hemi"
    if "leptomening" in text:
        return "lepto"
    if "superior sagittal" in text:
        return "sss"
    if "sinus" in text:
        return "sinus"
    if "falx" in text:
        return "falx"
    if "tentorium" in text:
        return "tent"
    if "arachnoid granulation" in text:
        return "ag"
    return text


def cliffs_delta(x: Iterable[float], y: Iterable[float]) -> float:
    x = np.asarray(list(x), dtype=float)
    y = np.asarray(list(y), dtype=float)
    if len(x) == 0 or len(y) == 0:
        return np.nan
    greater = (x[:, None] > y[None, :]).sum()
    lower = (x[:, None] < y[None, :]).sum()
    return float((greater - lower) / (len(x) * len(y)))


def cliffs_delta_label(delta: float) -> str:
    if pd.isna(delta):
        return "NA"
    value = abs(delta)
    if value < 0.147:
        return "negligible"
    if value < 0.33:
        return "small"
    if value < 0.474:
        return "medium"
    return "large"


def load_data(config: Config) -> pd.DataFrame:
    if config.input_file.lower().endswith((".xlsx", ".xls")):
        data = pd.read_excel(config.input_file, sheet_name=config.input_sheet)
    else:
        data = pd.read_csv(config.input_file)

    duplicate_density_cols = [c for c in data.columns if c.startswith("cluster_density_mm2_recomputed.")]
    if duplicate_density_cols:
        data = data.drop(columns=duplicate_density_cols)

    required = [
        "donor_code", "donor_group_short", "donor_group2", "marker",
        "dbscan_setting", "region_key", "tissue_area_mm2_sum", "clusters_sum"
    ]
    missing = [c for c in required if c not in data.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    for column in ["donor_code", "donor_group_short", "donor_group2", "marker", "dbscan_setting", "region_key"]:
        data[column] = data[column].astype(str).str.strip()
    for column in ["marker", "dbscan_setting", "region_key"]:
        data[column] = data[column].str.lower()
    data["region_label_original"] = data["region_key"]
    data["region_key"] = data["region_key"].map(normalize_region)

    data["tissue_area_mm2_sum"] = pd.to_numeric(data["tissue_area_mm2_sum"], errors="coerce")
    data["clusters_sum"] = pd.to_numeric(data["clusters_sum"], errors="coerce")
    data[DENSITY_COL] = np.where(
        data["tissue_area_mm2_sum"].notna()
        & (data["tissue_area_mm2_sum"] > 0)
        & data["clusters_sum"].notna(),
        data["clusters_sum"] / data["tissue_area_mm2_sum"],
        np.nan,
    )
    return data


def filter_data(data: pd.DataFrame, setting: str, markers: tuple[str, ...], regions: tuple[str, ...]) -> pd.DataFrame:
    filtered = data[
        (data["dbscan_setting"] == setting)
        & data["marker"].isin(markers)
        & data["region_key"].isin(regions)
    ].copy()
    return filtered.dropna(subset=[DENSITY_COL])


def summarize_group_means(data: pd.DataFrame, setting: str, markers: tuple[str, ...], regions: tuple[str, ...]) -> pd.DataFrame:
    filtered = filter_data(data, setting, markers, regions)
    summary = (
        filtered.groupby(["dbscan_setting", "marker", "region_key", "donor_group_short"], as_index=False)
        .agg(n=(DENSITY_COL, "size"), mean=(DENSITY_COL, "mean"), median=(DENSITY_COL, "median"))
    )
    return summary


def ms_vs_nonms_tests(data: pd.DataFrame, setting: str, markers: tuple[str, ...], regions: tuple[str, ...], config: Config) -> pd.DataFrame:
    filtered = filter_data(data, setting, markers, regions)
    rows = []
    for marker in markers:
        for region in regions:
            subset = filtered[(filtered["marker"] == marker) & (filtered["region_key"] == region)]
            ms = subset.loc[subset["donor_group2"] == "MS", DENSITY_COL].to_numpy(float)
            non_ms = subset.loc[subset["donor_group2"] == "non-MS", DENSITY_COL].to_numpy(float)
            if len(ms) >= 3 and len(non_ms) >= 3:
                test = stats.mannwhitneyu(ms, non_ms, alternative="two-sided", method=config.mwu_method)
                p_value = float(test.pvalue)
                statistic = float(test.statistic)
                delta = cliffs_delta(ms, non_ms)
            else:
                p_value = statistic = delta = np.nan
            rows.append({
                "dbscan_setting": setting,
                "marker": marker,
                "region_key": region,
                "n_MS": len(ms),
                "n_nonMS": len(non_ms),
                "mean_MS": np.mean(ms) if len(ms) else np.nan,
                "mean_nonMS": np.mean(non_ms) if len(non_ms) else np.nan,
                "median_MS": np.median(ms) if len(ms) else np.nan,
                "median_nonMS": np.median(non_ms) if len(non_ms) else np.nan,
                "MWU_U": statistic,
                "MWU_p_two_sided": p_value,
                "MWU_method": config.mwu_method,
                "Cliffs_delta": delta,
                "Cliffs_delta_label": cliffs_delta_label(delta),
            })
    return pd.DataFrame(rows)


def kruskal_wallis_tests(data: pd.DataFrame, setting: str, markers: tuple[str, ...], regions: tuple[str, ...], config: Config) -> pd.DataFrame:
    filtered = filter_data(data, setting, markers, regions)
    rows = []
    for marker in markers:
        for region in regions:
            subset = filtered[(filtered["marker"] == marker) & (filtered["region_key"] == region)]
            groups = {
                group: subset.loc[subset["donor_group_short"] == group, DENSITY_COL].to_numpy(float)
                for group in ("MS", "ND", "NND")
            }
            eligible = all(len(values) >= 3 for values in groups.values())
            if eligible:
                test = stats.kruskal(groups["MS"], groups["ND"], groups["NND"], nan_policy="omit")
                h_value = float(test.statistic)
                p_value = float(test.pvalue)
            else:
                h_value = p_value = np.nan
            rows.append({
                "dbscan_setting": setting,
                "marker": marker,
                "region_key": region,
                "n_MS": len(groups["MS"]),
                "n_ND": len(groups["ND"]),
                "n_NND": len(groups["NND"]),
                "mean_MS": np.mean(groups["MS"]) if len(groups["MS"]) else np.nan,
                "mean_ND": np.mean(groups["ND"]) if len(groups["ND"]) else np.nan,
                "mean_NND": np.mean(groups["NND"]) if len(groups["NND"]) else np.nan,
                "median_MS": np.median(groups["MS"]) if len(groups["MS"]) else np.nan,
                "median_ND": np.median(groups["ND"]) if len(groups["ND"]) else np.nan,
                "median_NND": np.median(groups["NND"]) if len(groups["NND"]) else np.nan,
                "KW_H": h_value,
                "KW_p": p_value,
            })
    return pd.DataFrame(rows)


def pairwise_after_significant_kw(data: pd.DataFrame, kw_results: pd.DataFrame, setting: str, config: Config) -> pd.DataFrame:
    filtered = filter_data(data, setting, config.heatmap_markers, config.heatmap_regions)
    rows = []
    significant = kw_results[(kw_results["dbscan_setting"] == setting) & (kw_results["KW_p"] < 0.05)].copy()
    for _, kw_row in significant.iterrows():
        marker = kw_row["marker"]
        region = kw_row["region_key"]
        subset = filtered[(filtered["marker"] == marker) & (filtered["region_key"] == region)]
        groups = {
            group: subset.loc[subset["donor_group_short"] == group, DENSITY_COL].to_numpy(float)
            for group in ("MS", "ND", "NND")
        }
        comparisons = [("MS", "ND"), ("MS", "NND"), ("ND", "NND")]
        raw_rows = []
        for group_a, group_b in comparisons:
            test = stats.mannwhitneyu(groups[group_a], groups[group_b], alternative="two-sided", method=config.mwu_method)
            delta = cliffs_delta(groups[group_a], groups[group_b])
            raw_rows.append({
                "dbscan_setting": setting,
                "marker": marker,
                "region_key": region,
                "comparison": f"{group_a} vs {group_b}",
                "MWU_U": float(test.statistic),
                "p_raw": float(test.pvalue),
                "Cliffs_delta": delta,
                "Cliffs_delta_label": cliffs_delta_label(delta),
            })
        adjusted = holm_adjust([row["p_raw"] for row in raw_rows])
        for row, p_adjusted in zip(raw_rows, adjusted):
            row["p_holm"] = float(p_adjusted)
            rows.append(row)
    return pd.DataFrame(rows)


def export_outputs(data: pd.DataFrame, config: Config) -> None:
    output_dir = Path(config.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    all_ms_nonms = []
    all_kw = []

    for setting in config.settings:
        main_long = filter_data(data, setting, config.main_markers, config.main_regions)
        main_long.to_csv(output_dir / f"figure3_main_source_values_{setting}.csv", index=False)

        main_stats = ms_vs_nonms_tests(data, setting, config.main_markers, config.main_regions, config)
        main_stats.to_csv(output_dir / f"figure3_ms_vs_nonms_{setting}.csv", index=False)

        heatmap_means = summarize_group_means(data, setting, config.heatmap_markers, config.heatmap_regions)
        heatmap_means.to_csv(output_dir / f"figure3_group_means_{setting}.csv", index=False)

        heatmap_ms_nonms = ms_vs_nonms_tests(data, setting, config.heatmap_markers, config.heatmap_regions, config)
        heatmap_kw = kruskal_wallis_tests(data, setting, config.heatmap_markers, config.heatmap_regions, config)
        pairwise = pairwise_after_significant_kw(data, heatmap_kw, setting, config)

        heatmap_ms_nonms.to_csv(output_dir / f"figure3_all_regions_ms_vs_nonms_{setting}.csv", index=False)
        heatmap_kw.to_csv(output_dir / f"figure3_kruskal_wallis_{setting}.csv", index=False)
        pairwise.to_csv(output_dir / f"figure3_pairwise_holm_{setting}.csv", index=False)

        all_ms_nonms.append(heatmap_ms_nonms)
        all_kw.append(heatmap_kw)

    ms_nonms = pd.concat(all_ms_nonms, ignore_index=True)
    kw = pd.concat(all_kw, ignore_index=True)
    ms_nonms.to_csv(output_dir / "figure3_all_regions_ms_vs_nonms.csv", index=False)
    kw.to_csv(output_dir / "figure3_kruskal_wallis.csv", index=False)


def main() -> None:
    args = parse_args()
    config = Config(
        input_file=args.input,
        input_sheet=args.sheet,
        output_dir=args.output_dir,
    )
    data = load_data(config)
    export_outputs(data, config)
    print(f"Figure 3 cluster-density outputs written to: {config.output_dir}")


if __name__ == "__main__":
    main()
