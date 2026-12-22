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

"""Recompute Figure 7 donor-level cortex–meninges correlations."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from statistical_utils import benjamini_hochberg, exact_spearman, holm_adjust


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Recompute Figure 7 exact-permutation correlations and corrections."
    )
    parser.add_argument("--source-data", required=True, help="Public Source Data workbook.")
    parser.add_argument(
        "--panel-b-paired-long",
        help=(
            "Optional canonical CSV for the full panel-b matrix. Required columns: "
            "correction_family, marker, meningeal_region, cortical_metric, "
            "donor_code, x_value, y_value."
        ),
    )
    parser.add_argument("--output-dir", default="figure7_correlation_outputs")
    return parser.parse_args()


def analyze_groups(
    table: pd.DataFrame,
    *,
    panel: str,
    group_columns: list[str],
    x_column: str,
    y_column: str,
) -> pd.DataFrame:
    rows = []
    working = table.copy()
    working[x_column] = pd.to_numeric(working[x_column], errors="coerce")
    working[y_column] = pd.to_numeric(working[y_column], errors="coerce")
    for keys, group in working.groupby(group_columns, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        row = dict(zip(group_columns, keys))
        paired = group[[x_column, y_column]].dropna()
        n, rho, p_value, method = exact_spearman(
            group[x_column], group[y_column]
        )
        p_asymptotic = (
            float(stats.spearmanr(paired[x_column], paired[y_column]).pvalue)
            if n >= 3
            else np.nan
        )
        row.update(
            {
                "panel": panel,
                "x_variable": x_column,
                "y_variable": y_column,
                "n": n,
                "rho": rho,
                "p_asymptotic": p_asymptotic,
                "p_exact": p_value,
                "p_method": method,
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    args = parse_args()
    source = Path(args.source_data)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    panel_a_values = pd.read_excel(
        source, sheet_name="Fig7a_aggregate_neuron_density"
    )
    panel_a = analyze_groups(
        panel_a_values,
        panel="7a",
        group_columns=["donor_group2", "marker"],
        x_column="midline_dural_cells_per_aggregate",
        y_column="NeuN_cell_density_SFG_GM_per_mm2",
    )
    ms_mask = panel_a["donor_group2"].eq("MS")
    panel_a["q_bh_primary_neun_family"] = np.nan
    panel_a.loc[ms_mask, "q_bh_primary_neun_family"] = benjamini_hochberg(
        panel_a.loc[ms_mask, "p_exact"]
    )
    panel_a.to_csv(output_dir / "figure7a_aggregate_neuron_correlations.csv", index=False)

    panel_c_values = pd.read_excel(source, sheet_name="Fig7c_CD20_NeuN_density")
    panel_c = analyze_groups(
        panel_c_values,
        panel="7c",
        group_columns=["donor_group", "plot", "meningeal_region", "cortex_var"],
        x_column="CD20_cell_density_per_mm2",
        y_column="NeuN_cell_density_per_mm2",
    )
    panel_c["p_holm_asymptotic_panel7c_family"] = holm_adjust(
        panel_c["p_asymptotic"]
    )
    panel_c["p_holm_exact_panel7c_family"] = holm_adjust(panel_c["p_exact"])
    panel_c.to_csv(output_dir / "figure7c_cd20_neun_correlations.csv", index=False)

    if args.panel_b_paired_long:
        paired = pd.read_csv(args.panel_b_paired_long)
        required = {
            "correction_family", "marker", "meningeal_region",
            "cortical_metric", "donor_code", "x_value", "y_value",
        }
        missing = required.difference(paired.columns)
        if missing:
            raise ValueError(
                f"Panel-b paired-long input is missing columns: {sorted(missing)}"
            )
        panel_b = analyze_groups(
            paired,
            panel="7b",
            group_columns=[
                "correction_family", "marker", "meningeal_region", "cortical_metric"
            ],
            x_column="x_value",
            y_column="y_value",
        )
        panel_b["q_bh_within_family"] = np.nan
        for _, indexes in panel_b.groupby("correction_family").groups.items():
            panel_b.loc[indexes, "q_bh_within_family"] = benjamini_hochberg(
                panel_b.loc[indexes, "p_exact"]
            )
        panel_b.to_csv(
            output_dir / "figure7b_cortex_meninges_correlation_matrix.csv",
            index=False,
        )

    print(f"Wrote Figure 7 numerical outputs to {output_dir}")


if __name__ == "__main__":
    main()
