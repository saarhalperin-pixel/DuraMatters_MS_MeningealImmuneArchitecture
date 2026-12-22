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

"""Block-level sensitivity analysis for Supplementary Figure S1."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from statistical_utils import mann_whitney_two_sided

MARKERS = ["CD20", "CD138", "CD45", "CD68"]
REGIONS = {
    "dura": "is_dura",
    "midline": "is_midline",
    "leptomeninges": "is_leptomeninges",
}
COMPARISONS = [("MS", "ND"), ("MS", "NND"), ("ND", "NND")]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run Supplementary Figure S1 block sensitivity.")
    parser.add_argument("--input", required=True, help="Public block-level workbook or CSV.")
    parser.add_argument("--sheet", default="dm_basic_statistics_block_level")
    parser.add_argument("--output", default="supplementary_figure_s1_block_sensitivity.csv")
    return parser.parse_args()


def read_table(path: Path, sheet: str) -> pd.DataFrame:
    if path.suffix.lower() in {".xlsx", ".xls"}:
        return pd.read_excel(path, sheet_name=sheet, engine="openpyxl")
    return pd.read_csv(path)


def as_bool(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.fillna("").astype(str).str.lower().isin({"true", "1", "1.0", "yes", "y"})


def main() -> None:
    args = parse_args()
    table = read_table(Path(args.input), args.sheet)
    required = {
        "donor_code", "donor_group", "marker", "experiment_type",
        "positive_density_mm2", *REGIONS.values(),
    }
    missing = required.difference(table.columns)
    if missing:
        raise ValueError(f"Block table is missing columns: {sorted(missing)}")

    table = table[
        table["experiment_type"].astype(str).str.lower().eq("frozen")
        & table["marker"].astype(str).str.upper().isin(MARKERS)
    ].copy()
    table["marker"] = table["marker"].astype(str).str.upper()
    table["positive_density_mm2"] = pd.to_numeric(
        table["positive_density_mm2"], errors="coerce"
    )
    rows = []

    for region, flag in REGIONS.items():
        region_table = table[as_bool(table[flag])].dropna(
            subset=["positive_density_mm2", "donor_code", "donor_group"]
        )
        for marker in MARKERS:
            marker_table = region_table[region_table["marker"].eq(marker)]
            for group_a, group_b in COMPARISONS:
                pair = marker_table[
                    marker_table["donor_group"].isin([group_a, group_b])
                ].copy()
                pair["comparison_group"] = np.where(
                    pair["donor_group"].eq(group_a), group_a, group_b
                )
                values_a = pair.loc[
                    pair["comparison_group"].eq(group_a), "positive_density_mm2"
                ]
                values_b = pair.loc[
                    pair["comparison_group"].eq(group_b), "positive_density_mm2"
                ]
                u_value, p_mwu = mann_whitney_two_sided(values_a, values_b)

                coefficient = p_lmm = np.nan
                converged = False
                if pair["donor_code"].nunique() >= 4 and pair["comparison_group"].nunique() == 2:
                    pair["comparison_group"] = pd.Categorical(
                        pair["comparison_group"], categories=[group_b, group_a]
                    )
                    try:
                        model = smf.mixedlm(
                            "positive_density_mm2 ~ C(comparison_group)",
                            pair,
                            groups=pair["donor_code"],
                        ).fit(reml=False, method="lbfgs", disp=False)
                        term = f"C(comparison_group)[T.{group_a}]"
                        converged = bool(model.converged)
                        if converged:
                            coefficient = float(model.params.get(term, np.nan))
                            p_lmm = float(model.pvalues.get(term, np.nan))
                    except (ValueError, np.linalg.LinAlgError):
                        pass

                rows.append(
                    {
                        "marker": marker,
                        "region": region,
                        "comparison": f"{group_a} vs {group_b}",
                        "n_blocks_a": int(len(values_a)),
                        "n_blocks_b": int(len(values_b)),
                        "n_donors": int(pair["donor_code"].nunique()),
                        "mann_whitney_u": u_value,
                        "p_mann_whitney_two_sided": p_mwu,
                        "lmm_group_coefficient": coefficient,
                        "p_lmm_donor_random_intercept": p_lmm,
                        "lmm_converged": converged,
                    }
                )

    pd.DataFrame(rows).to_csv(args.output, index=False)
    print(f"Wrote Supplementary Figure S1 outputs to {args.output}")


if __name__ == "__main__":
    main()
