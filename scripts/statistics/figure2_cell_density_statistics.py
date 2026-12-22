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
Figure 2 immune-cell density statistics
=======================================

This script performs donor-level statistical analyses for Figure 2 immune-cell
density. It uses area-weighted donor-level density values for frozen CD20,
CD138, CD45 and CD68 immunohistochemistry.

The script exports MS versus non-MS tests, three-group Kruskal-Wallis tests
across MS, ND and NND donors, pairwise tests with Holm correction, and Cliff's
delta effect sizes.
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

VALUE_COLUMN = "positive_density_mm2"
AGGREGATION_METHOD = "weighted_mean"
EXPERIMENT_TYPE = "frozen"
MARKERS = ["CD20", "CD138", "CD45", "CD68"]

REGION_LABELS = {
    "dura": "Dura mater (all regions)",
    "falx": "Falx cerebri",
    "hemi": "Hemispheric dura",
    "lepto": "Leptomeninges",
    "midline": "Midline dura",
    "sinus": "Sinus-associated dura",
    "sss": "Superior sagittal sinus",
    "tent": "Tentorium cerebelli",
}
REGIONS = list(REGION_LABELS.values())


def load_table(path: Path, sheet: str | None = None) -> pd.DataFrame:
    if path.suffix.lower() in {".xlsx", ".xls"}:
        with pd.ExcelFile(path, engine="openpyxl") as workbook:
            if sheet is None:
                sheet = workbook.sheet_names[0]
                if "Fig2_donor_level_data" in workbook.sheet_names:
                    sheet = "Fig2_donor_level_data"
            return workbook.parse(sheet)
    return pd.read_csv(path)


def cliffs_delta(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) == 0 or len(y) == 0:
        return math.nan
    greater = sum(np.sum(xi > y) for xi in x)
    lower = sum(np.sum(xi < y) for xi in x)
    return float((greater - lower) / (len(x) * len(y)))


def cliffs_magnitude(delta: float) -> str:
    if math.isnan(delta):
        return ""
    value = abs(delta)
    if value < 0.147:
        return "negligible"
    if value < 0.33:
        return "small"
    if value < 0.474:
        return "medium"
    return "large"


def holm_adjust(p_values: np.ndarray) -> np.ndarray:
    p_values = np.asarray(p_values, dtype=float)
    adjusted = np.full(len(p_values), math.nan, dtype=float)
    valid = np.where(~np.isnan(p_values))[0]
    if len(valid) == 0:
        return adjusted

    valid_p = p_values[valid]
    order = np.argsort(valid_p)
    previous = 0.0
    m = len(valid_p)

    for rank, local_index in enumerate(order):
        corrected = min((m - rank) * valid_p[local_index], 1.0)
        previous = max(previous, corrected)
        adjusted[valid[local_index]] = previous

    return adjusted


def mann_whitney_two_sided(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    asymptotic = stats.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic")
    try:
        exact = stats.mannwhitneyu(x, y, alternative="two-sided", method="exact")
        p_exact = float(exact.pvalue)
    except ValueError:
        p_exact = math.nan
    return float(asymptotic.statistic), p_exact, float(asymptotic.pvalue)


def prepare_dataset(df: pd.DataFrame) -> pd.DataFrame:
    source_columns = {
        "cell_density_area_weighted_mean_per_mm2": VALUE_COLUMN,
        "anatomical_region": "region",
        "comparison_group_3level": "donor_group",
        "comparison_group_2level": "donor_group_2",
    }
    if {"marker", *source_columns} <= set(df.columns):
        df = df.rename(columns=source_columns)
        df["marker"] = df["marker"].astype(str).str.upper()
        df["region"] = df["region"].map({
            "Dura": "dura", "Falx": "falx", "Hemispheric": "hemi",
            "Leptomeninges": "lepto", "Midline": "midline",
            "Sinus-associated": "sinus", "SSS": "sss", "Tentorium": "tent",
        })
        df["experiment_type"] = EXPERIMENT_TYPE
        df["aggregation_method"] = AGGREGATION_METHOD

    required = [VALUE_COLUMN, "marker", "experiment_type", "aggregation_method", "region", "donor_group"]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    working = df.copy()
    working["marker"] = working["marker"].astype(str).str.strip().replace({"CD79A": "CD79a", "cd79a": "CD79a"})

    if "donor_group_2" not in working.columns:
        group = working["donor_group"].astype(str).str.strip()
        working["donor_group_2"] = np.where(group.eq("MS"), "MS", "non-MS")

    working["group3"] = working["donor_group"].astype(str).str.strip()
    working["experiment_type_norm"] = working["experiment_type"].astype(str).str.strip().str.lower()
    working["aggregation_method_norm"] = working["aggregation_method"].astype(str).str.strip().str.lower()
    working["region_code"] = working["region"].astype(str).str.strip().str.lower()
    working["region_label"] = working["region_code"].map(REGION_LABELS)
    working[VALUE_COLUMN] = pd.to_numeric(working[VALUE_COLUMN], errors="coerce")

    filtered = working[
        working["experiment_type_norm"].eq(EXPERIMENT_TYPE)
        & working["aggregation_method_norm"].eq(AGGREGATION_METHOD)
        & working["marker"].isin(MARKERS)
        & working["region_label"].notna()
        & working["group3"].isin(["MS", "ND", "NND"])
    ].copy()

    return filtered.dropna(subset=[VALUE_COLUMN])


def summarize_ms_vs_nonms(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for marker in MARKERS:
        for region in REGIONS:
            subset = df[(df["marker"] == marker) & (df["region_label"] == region)]
            ms = subset.loc[subset["donor_group_2"].eq("MS"), VALUE_COLUMN].astype(float).values
            non_ms = subset.loc[subset["donor_group_2"].eq("non-MS"), VALUE_COLUMN].astype(float).values

            if len(ms) >= 3 and len(non_ms) >= 3:
                u_stat, p_exact, p_asymptotic = mann_whitney_two_sided(ms, non_ms)
                delta = cliffs_delta(ms, non_ms)
                direction = "MS>non-MS" if np.median(ms) > np.median(non_ms) else "non-MS>MS" if np.median(non_ms) > np.median(ms) else "tie"
            else:
                u_stat = p_exact = p_asymptotic = delta = math.nan
                direction = ""

            rows.append({
                "marker": marker,
                "region": region,
                "n_MS": len(ms),
                "n_nonMS": len(non_ms),
                "median_MS": float(np.median(ms)) if len(ms) else math.nan,
                "median_nonMS": float(np.median(non_ms)) if len(non_ms) else math.nan,
                "mean_MS": float(np.mean(ms)) if len(ms) else math.nan,
                "mean_nonMS": float(np.mean(non_ms)) if len(non_ms) else math.nan,
                "MWU_U": u_stat,
                "p_exact": p_exact,
                "p_asymptotic": p_asymptotic,
                "cliffs_delta_MS_vs_nonMS": delta,
                "cliffs_magnitude": cliffs_magnitude(delta),
                "direction_by_median": direction,
            })

    return pd.DataFrame(rows)


def summarize_three_group_tests(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    kw_rows = []
    pairwise_rows = []
    comparisons = [("MS", "ND"), ("MS", "NND"), ("ND", "NND")]

    for marker in MARKERS:
        for region in REGIONS:
            subset = df[(df["marker"] == marker) & (df["region_label"] == region)]
            values_by_group = {}
            n_by_group = {}
            medians = {}
            means = {}

            for group in ["NND", "ND", "MS"]:
                values = subset.loc[subset["group3"].eq(group), VALUE_COLUMN].astype(float).dropna().values
                values_by_group[group] = values
                n_by_group[group] = len(values)
                medians[group] = float(np.median(values)) if len(values) else math.nan
                means[group] = float(np.mean(values)) if len(values) else math.nan

            run_kw = all(n_by_group[group] >= 3 for group in ["NND", "ND", "MS"])
            if run_kw:
                h_stat, p_kw = stats.kruskal(values_by_group["NND"], values_by_group["ND"], values_by_group["MS"])
                h_stat = float(h_stat)
                p_kw = float(p_kw)
            else:
                h_stat = p_kw = math.nan

            kw_rows.append({
                "marker": marker,
                "region": region,
                "n_NND": n_by_group["NND"],
                "n_ND": n_by_group["ND"],
                "n_MS": n_by_group["MS"],
                "median_NND": medians["NND"],
                "median_ND": medians["ND"],
                "median_MS": medians["MS"],
                "mean_NND": means["NND"],
                "mean_ND": means["ND"],
                "mean_MS": means["MS"],
                "KW_H": h_stat,
                "KW_p": p_kw,
                "KW_ran": run_kw,
            })

            temporary_rows = []
            p_values = []
            for group_a, group_b in comparisons:
                if n_by_group[group_a] >= 3 and n_by_group[group_b] >= 3:
                    u_stat, p_exact, p_asymptotic = mann_whitney_two_sided(values_by_group[group_a], values_by_group[group_b])
                    delta = cliffs_delta(values_by_group[group_a], values_by_group[group_b])
                    direction = f"{group_a}>{group_b}" if medians[group_a] > medians[group_b] else f"{group_b}>{group_a}" if medians[group_b] > medians[group_a] else "tie"
                else:
                    u_stat = p_exact = p_asymptotic = delta = math.nan
                    direction = ""

                temporary_rows.append((group_a, group_b, u_stat, p_exact, p_asymptotic, delta, direction))
                p_values.append(p_asymptotic)

            adjusted = holm_adjust(np.array(p_values, dtype=float))
            for (group_a, group_b, u_stat, p_exact, p_asymptotic, delta, direction), p_holm in zip(temporary_rows, adjusted):
                pairwise_rows.append({
                    "marker": marker,
                    "region": region,
                    "comparison": f"{group_a} vs {group_b}",
                    "n_a": n_by_group[group_a],
                    "n_b": n_by_group[group_b],
                    "median_a": medians[group_a],
                    "median_b": medians[group_b],
                    "MWU_U": u_stat,
                    "p_exact": p_exact,
                    "p_asymptotic": p_asymptotic,
                    "p_Holm_asymptotic": p_holm,
                    "cliffs_delta": delta,
                    "cliffs_magnitude": cliffs_magnitude(delta),
                    "direction_by_median": direction,
                })

    return pd.DataFrame(kw_rows), pd.DataFrame(pairwise_rows)


def write_table(df: pd.DataFrame, output_dir: Path, stem: str) -> None:
    csv_path = output_dir / f"{stem}.csv"
    xlsx_path = output_dir / f"{stem}.xlsx"
    df.to_csv(csv_path, index=False)
    with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
        df.to_excel(writer, index=False, sheet_name=stem[:31])


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Figure 2 donor-level immune-cell density statistics.")
    parser.add_argument("--input", required=True, help="Donor-level CSV or Excel input table.")
    parser.add_argument("--sheet", help="Excel worksheet name. Defaults to Fig2_donor_level_data when present.")
    parser.add_argument("--output-dir", default="Fig2_density_statistics_outputs", help="Output directory.")
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    dataset = prepare_dataset(load_table(Path(args.input), args.sheet))
    ms_vs_nonms = summarize_ms_vs_nonms(dataset)
    kw_results, pairwise_results = summarize_three_group_tests(dataset)

    write_table(ms_vs_nonms, output_dir, "Fig2_density_MS_vs_nonMS")
    write_table(kw_results, output_dir, "Fig2_density_Kruskal_Wallis_MS_ND_NND")
    write_table(pairwise_results, output_dir, "Fig2_density_pairwise_Holm_Cliffs_delta")

    print(f"Wrote Figure 2 statistics to {output_dir}")


if __name__ == "__main__":
    main()
