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

"""MHC-II density comparisons supporting Supplementary Figure S4f."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from statistical_utils import cliffs_delta, holm_adjust, mann_whitney_two_sided


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run Supplementary Figure S4f MHC-II statistics.")
    parser.add_argument("--source-data", required=True)
    parser.add_argument("--output", default="supplementary_figure_s4f_mhcii_statistics.csv")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    table = pd.read_excel(
        Path(args.source_data), sheet_name="FigS4f_MHCII_cell_density"
    )
    required = {"donor_group", "region_layer", "MHCII_density", "GM_WM", "Subregion"}
    missing = required.difference(table.columns)
    if missing:
        raise ValueError(f"FigS4f table is missing columns: {sorted(missing)}")
    table["MHCII_density"] = pd.to_numeric(table["MHCII_density"], errors="coerce")
    table["group2"] = np.where(
        table["donor_group"].astype(str).str.upper().eq("MS"), "MS", "non-MS"
    )

    comparisons = {
        "GM SFG": table["GM_WM"].astype(str).eq("GM") & table["Subregion"].astype(str).eq("SFG"),
        "WM SFG": table["GM_WM"].astype(str).eq("WM") & table["Subregion"].astype(str).eq("SFG"),
        "GM CGI": table["GM_WM"].astype(str).eq("GM") & table["Subregion"].astype(str).eq("CGI"),
        "WM CGI": table["GM_WM"].astype(str).eq("WM") & table["Subregion"].astype(str).eq("CGI"),
        "GM collapsed": table["GM_WM"].astype(str).eq("GM"),
        "WM collapsed": table["GM_WM"].astype(str).eq("WM"),
        "SFG collapsed": table["Subregion"].astype(str).eq("SFG"),
        "CGI collapsed": table["Subregion"].astype(str).eq("CGI"),
        "Cortex total": pd.Series(True, index=table.index),
    }
    tested_labels = {"GM SFG", "WM SFG", "GM CGI", "WM CGI"}
    rows = []
    for label, mask in comparisons.items():
        subset = table[mask].copy()
        ms = subset.loc[subset["group2"].eq("MS"), "MHCII_density"].dropna()
        non_ms = subset.loc[subset["group2"].eq("non-MS"), "MHCII_density"].dropna()
        tested = label in tested_labels
        statistic, p_value = mann_whitney_two_sided(ms, non_ms, method="auto") if tested else (np.nan, np.nan)
        rows.append(
            {
                "comparison": label,
                "n_MS": int(len(ms)),
                "n_nonMS": int(len(non_ms)),
                "median_MS": float(ms.median()) if len(ms) else np.nan,
                "median_nonMS": float(non_ms.median()) if len(non_ms) else np.nan,
                "mann_whitney_u": statistic,
                "p_raw": p_value,
                "p_method": (
                    "scipy_mannwhitneyu_two_sided_auto" if tested
                    else "Descriptive only (repeated donor measurements)"
                ),
                "cliffs_delta": cliffs_delta(ms, non_ms) if tested else np.nan,
            }
        )
    output = pd.DataFrame(rows)
    tested = output["comparison"].isin(tested_labels)
    output["p_holm"] = np.nan
    output.loc[tested, "p_holm"] = holm_adjust(output.loc[tested, "p_raw"])
    output.to_csv(args.output, index=False)
    print(f"Wrote Supplementary Figure S4f outputs to {args.output}")


if __name__ == "__main__":
    main()
