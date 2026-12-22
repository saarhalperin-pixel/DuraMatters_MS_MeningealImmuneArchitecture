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
Figure 2 donor-level immune-cell density aggregation
====================================================

This script builds the donor-level long-format table used for Figure 2 from a
public block-level table. For each donor, marker and anatomical region, block-level
cell densities are summarized as area-weighted means using analyzable tissue
area as the weight. Median summaries are also exported for traceability.

Input
-----
A block-level CSV or Excel file containing donor, marker, tissue-processing,
tissue-area and region-flag columns.

Output
------
A donor-level long-format CSV and Excel table.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

FROZEN_MARKERS = {"CD20", "CD45", "CD68", "CD138"}

REGION_FLAGS = {
    "dura": "is_dura",
    "lepto": "is_leptomeninges",
    "sinus": "is_sinus_associated",
    "midline": "is_midline",
    "sss": "is_sss",
    "falx": "is_falx",
    "hemi": "is_hemispheric",
    "tent": "is_tentorium",
}

NON_METRIC_COLUMNS = {
    "image_name", "collapse_info", "block_id", "region", "sub-region_1",
    "sub-region_2", "subregion_1", "subregion_2", "donor_code",
    "donor_group", "donor_group_2", "marker", "experiment_type", "block_type",
}


def load_table(path: Path) -> pd.DataFrame:
    if path.suffix.lower() in {".xlsx", ".xls"}:
        return pd.read_excel(path, engine="openpyxl")
    return pd.read_csv(path)


def normalize_string_columns(df: pd.DataFrame, columns: Iterable[str]) -> pd.DataFrame:
    out = df.copy()
    for col in columns:
        if col in out.columns:
            out[col] = out[col].astype(str).str.strip()
    return out


def weighted_mean(values: np.ndarray, weights: np.ndarray) -> float:
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    valid = (~np.isnan(values)) & (~np.isnan(weights)) & (weights > 0)
    if valid.sum() == 0:
        return float("nan")
    return float((values[valid] * weights[valid]).sum() / weights[valid].sum())


def as_boolean(series: pd.Series) -> pd.Series:
    """Parse explicit spreadsheet/CSV boolean representations."""
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return (
        series.fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
        .isin({"true", "1", "yes", "y"})
    )


def apply_tissue_filters(df: pd.DataFrame) -> pd.DataFrame:
    exp = df["experiment_type"].astype(str).str.lower().str.strip()
    marker = df["marker"].astype(str).str.strip()
    frozen_mask = marker.isin(FROZEN_MARKERS) & exp.eq("frozen")
    return df.loc[frozen_mask].copy()


def create_region_rows(df: pd.DataFrame) -> pd.DataFrame:
    working = df.copy()
    for flag in REGION_FLAGS.values():
        if flag not in working.columns:
            working[flag] = False
        working[flag] = as_boolean(working[flag])

    rows = []
    for region_code, flag in REGION_FLAGS.items():
        region_df = working.loc[working[flag]].copy()
        region_df["region"] = region_code
        rows.append(region_df)

    if not rows:
        return working.iloc[0:0].copy()
    return pd.concat(rows, ignore_index=True)


def identify_metric_columns(df: pd.DataFrame) -> list[str]:
    metric_columns: list[str] = []
    for col in df.columns:
        if col in NON_METRIC_COLUMNS or col.startswith("is_") or col == "tissue_area_mm2":
            continue
        if pd.api.types.is_numeric_dtype(df[col]):
            metric_columns.append(col)
    return metric_columns


def build_donor_level_table(block_df: pd.DataFrame) -> pd.DataFrame:
    df = normalize_string_columns(
        block_df,
        ["marker", "experiment_type", "block_type", "donor_group", "donor_code"],
    )
    df = apply_tissue_filters(df)
    df["donor_group_2"] = np.where(df["donor_group"].eq("MS"), "MS", "non-MS")
    df_long = create_region_rows(df)

    if "tissue_area_mm2" not in df_long.columns:
        raise ValueError("Missing required column: tissue_area_mm2")

    metric_columns = identify_metric_columns(df_long)
    group_columns = ["donor_code", "donor_group", "donor_group_2", "marker", "experiment_type", "region"]

    group_summary = (
        df_long.groupby(group_columns, dropna=False)
        .agg(n_blocks=("block_id", "nunique"), total_tissue_area_mm2=("tissue_area_mm2", "sum"))
        .reset_index()
    )

    median_df = df_long.groupby(group_columns, dropna=False)[metric_columns].median(numeric_only=True).reset_index()
    median_df["aggregation_method"] = "median"
    median_df = median_df.merge(group_summary, on=group_columns, how="left")

    def summarize_weighted(group: pd.DataFrame) -> pd.Series:
        weights = group["tissue_area_mm2"].astype(float).values
        return pd.Series({col: weighted_mean(group[col].values, weights) for col in metric_columns})

    weighted_df = df_long.groupby(group_columns, dropna=False).apply(summarize_weighted).reset_index()
    weighted_df["aggregation_method"] = "weighted_mean"
    weighted_df = weighted_df.merge(group_summary, on=group_columns, how="left")

    return pd.concat([median_df, weighted_df], ignore_index=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="Build donor-level meningeal immune-cell density tables.")
    parser.add_argument("--input", required=True, help="Block-level CSV or Excel input table.")
    parser.add_argument("--output-prefix", required=True, help="Output path prefix without file extension.")
    args = parser.parse_args()

    input_path = Path(args.input)
    output_prefix = Path(args.output_prefix)

    block_df = load_table(input_path)
    donor_df = build_donor_level_table(block_df)

    output_csv = output_prefix.with_suffix(".csv")
    output_xlsx = output_prefix.with_suffix(".xlsx")

    donor_df.to_csv(output_csv, index=False)
    with pd.ExcelWriter(output_xlsx, engine="openpyxl") as writer:
        donor_df.to_excel(writer, index=False, sheet_name="donor_level_long")

    print(f"Wrote {output_csv}")
    print(f"Wrote {output_xlsx}")


if __name__ == "__main__":
    main()
