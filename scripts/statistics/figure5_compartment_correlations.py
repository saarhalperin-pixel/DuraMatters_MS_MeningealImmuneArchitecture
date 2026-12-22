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

"""Recompute the paired compartment correlations reported in Figure 5."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from scipy.stats import spearmanr

from statistical_utils import exact_spearman

MARKERS = {"CD20", "CD138", "CD45", "CD68"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Recompute Figure 5 Spearman correlations and reported tests."
    )
    parser.add_argument("--source-data", required=True, help="Public Source Data workbook.")
    parser.add_argument(
        "--output", default="figure5_compartment_correlations.csv"
    )
    return parser.parse_args()


def numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def correlation_rows(
    table: pd.DataFrame,
    *,
    panel: str,
    x_column: str,
    y_column: str,
    group_columns: list[str],
    subset_label: str,
    analysis: str = "permutation",
) -> list[dict]:
    rows = []
    working = table.copy()
    working[x_column] = numeric(working[x_column])
    working[y_column] = numeric(working[y_column])
    for keys, group in working.groupby(group_columns, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        result = dict(zip(group_columns, keys))
        pairs = group[[x_column, y_column]].dropna()
        n = len(pairs)
        if n < 5:
            rho, p_value, method = None, None, "not_calculated_below_minimum_n"
        elif analysis == "descriptive":
            rho = pairs[x_column].corr(pairs[y_column], method="spearman")
            p_value, method = None, None
        elif analysis == "asymptotic":
            test = spearmanr(pairs[x_column], pairs[y_column])
            rho, p_value, method = test.statistic, test.pvalue, "asymptotic_two_sided_scipy"
        else:
            n, rho, p_value, method = exact_spearman(pairs[x_column], pairs[y_column])
        result.update(
            {
                "panel": panel,
                "subset": subset_label,
                "x_variable": x_column,
                "y_variable": y_column,
                "n": n,
                "rho": rho,
                "p_value": p_value,
                "p_method": method,
            }
        )
        rows.append(result)
    return rows


def appended_table(raw: pd.DataFrame, marker: str, width: int) -> pd.DataFrame:
    first_column = raw.columns[0]
    header_rows = raw.index[raw[first_column].astype(str).eq(marker)].tolist()
    if not header_rows:
        return pd.DataFrame()
    start = header_rows[-1]
    headers = raw.loc[start].iloc[:width].astype(str).tolist()
    data = raw.loc[start + 1 :, raw.columns[:width]].copy()
    data.columns = headers
    return data.dropna(how="all")


def main() -> None:
    args = parse_args()
    workbook = Path(args.source_data)
    output_rows: list[dict] = []

    fig5a = pd.read_excel(workbook, sheet_name="Fig5a_cell_density")
    main_a = fig5a[fig5a["marker"].isin(MARKERS)].copy()
    output_rows += correlation_rows(
        main_a,
        panel="5a",
        x_column="Dura (all) cells/mm^2",
        y_column="Leptomeninges cells/mm^2",
        group_columns=["Donor group", "marker"],
        subset_label="marker_specific",
    )
    pooled_a = appended_table(fig5a, "donor_code", 4)
    if not pooled_a.empty:
        output_rows += correlation_rows(
            pooled_a,
            panel="5a",
            x_column="Dura (cells per mm^2)",
            y_column="Leptomeninges (cells per mm^2)",
            group_columns=["Donor group"],
            subset_label="pooled_CD20_CD138",
        )

    fig5b = pd.read_excel(workbook, sheet_name="Fig5b_aggregate_density")
    main_b = fig5b[fig5b["marker"].isin(MARKERS)].copy()
    output_rows += correlation_rows(
        main_b,
        panel="5b",
        x_column="Dura (all) clusters/mm^2",
        y_column="Leptomeninges clusters/mm^2",
        group_columns=["Donor group", "marker", "dbscan_scale"],
        subset_label="marker_specific",
    )
    pooled_b = appended_table(fig5b, "donor_code", 4)
    if not pooled_b.empty:
        output_rows += correlation_rows(
            pooled_b,
            panel="5b",
            x_column="Dura (aggregates per mm^2)",
            y_column="Leptomeninges (aggregates per mm^2)",
            group_columns=["Donor group"],
            subset_label="pooled_CD20_CD138",
        )

    fig5c = pd.read_excel(workbook, sheet_name="Fig5c_falx_sss_cell_density")
    main_c = fig5c[fig5c["marker"].isin(MARKERS)].copy()
    output_rows += correlation_rows(
        main_c,
        panel="5c",
        x_column="Falx cells/mm^2",
        y_column="SSS cells/mm^2",
        group_columns=["Donor group", "marker"],
        subset_label="marker_specific",
    )
    pooled_c = appended_table(fig5c, "donor_code", 4)
    output_rows += correlation_rows(
        main_c[main_c["marker"].isin({"CD20", "CD138"})],
        panel="5c",
        x_column="Falx cells/mm^2",
        y_column="SSS cells/mm^2",
        group_columns=["Donor group"],
        subset_label="marker_stacked_CD20_CD138",
        analysis="asymptotic",
    )
    if not pooled_c.empty:
        output_rows += correlation_rows(
            pooled_c,
            panel="5c",
            x_column="Falx (cells per mm^2)",
            y_column="SSS (cells per mm^2)",
            group_columns=["Donor group"],
            subset_label="pooled_CD20_CD138_complementary",
        )

    fig5d = pd.read_excel(workbook, sheet_name="Fig5d_midline_nonmidline")
    main_d = fig5d[fig5d["marker"].isin(MARKERS)].copy()
    for pair, y_column in [
        ("Midline vs Tentorium", "Tentorium clusters/mm^2"),
        ("Midline vs Hemispheric", "Hemispheric clusters/mm^2"),
    ]:
        subset = main_d[main_d["Pair"].eq(pair)]
        output_rows += correlation_rows(
            subset,
            panel="5d",
            x_column="Midline clusters/mm^2",
            y_column=y_column,
            group_columns=["Donor group", "marker", "dbscan_scale"],
            subset_label=pair,
        )
    pooled_d = appended_table(fig5d, "donor_code", 5)
    non_midline_column = "Hemispheric or tentorium clusters/mm^2"
    pooled_pairs = main_d[
        main_d["marker"].eq("CD45")
        & main_d["Pair"].isin({"Midline vs Tentorium", "Midline vs Hemispheric"})
    ].copy()
    pooled_pairs[non_midline_column] = pooled_pairs["Hemispheric clusters/mm^2"].where(
        pooled_pairs["Pair"].eq("Midline vs Hemispheric"),
        pooled_pairs["Tentorium clusters/mm^2"],
    )
    output_rows += correlation_rows(
        pooled_pairs,
        panel="5d",
        x_column="Midline clusters/mm^2",
        y_column=non_midline_column,
        group_columns=["Donor group", "marker", "dbscan_scale"],
        subset_label="pooled_regional_pairs_descriptive",
        analysis="descriptive",
    )
    if not pooled_d.empty:
        output_rows += correlation_rows(
            pooled_d,
            panel="5d",
            x_column="Midline (aggregates per mm^2)",
            y_column="Non-midline hemi+tent (aggregates per mm^2)",
            group_columns=["Donor group", "dbscan_setting"],
            subset_label="pooled_CD20_CD138_complementary",
        )

    output = pd.DataFrame(output_rows)
    output.to_csv(args.output, index=False)
    print(f"Wrote {len(output)} Figure 5 correlation rows to {args.output}")


if __name__ == "__main__":
    main()
