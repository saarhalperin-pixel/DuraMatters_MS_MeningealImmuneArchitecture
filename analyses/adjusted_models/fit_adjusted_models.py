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

"""Fit the three prespecified adjustment models for each outcome.

Supply one complete donor row per series, marker and endpoint. The default
input contains the measurements required to reproduce the reported models.
A new dataset can be supplied with --input using the same column headers.
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import t


MODELS = {
    "unadjusted": (),
    "block_count": ("matched_block_n",),
    "fully_adjusted": ("matched_block_n", "combined_length_signature"),
}


def standardize(values):
    values = np.asarray(values, dtype=float)
    return (values - values.mean()) / values.std(ddof=1)


def fit(rows, covariates):
    group = np.array([row["group"] == "MS" for row in rows], dtype=float)
    design = np.column_stack([
        np.ones(len(rows)), group,
        *[standardize([row[key] for row in rows]) for key in covariates],
    ])
    outcome = standardize(np.log1p([float(row["outcome_value"]) for row in rows]))
    beta, _, rank, _ = np.linalg.lstsq(design, outcome, rcond=None)
    df = len(rows) - design.shape[1]
    if df <= 0 or rank != design.shape[1]:
        raise ValueError("The model needs more donors or nonredundant predictors.")
    residual = outcome - design @ beta
    # HC3 weights each residual by the inverse of one minus its leverage.
    influence = design @ np.linalg.inv(design.T @ design)
    leverage = np.sum(design * influence, axis=1)
    if np.any(np.isclose(leverage, 1)):
        raise ValueError("HC3 cannot be estimated for a donor with unit leverage.")
    se = np.linalg.norm(influence[:, 1] * residual / (1 - leverage))
    half_width = t.ppf(0.975, df) * se
    return {
        "n_MS": int(group.sum()),
        "n_nonMS": len(rows) - int(group.sum()),
        "beta_MS_vs_nonMS": float(beta[1]),
        "CI95_low": float(beta[1] - half_width),
        "CI95_high": float(beta[1] + half_width),
        "SE_HC3": float(se),
        "residual_df": df,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path,
                        default=Path(__file__).with_name("Donor_inputs.csv"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    keys = ("series", "marker", "endpoint")
    groups = defaultdict(list)
    with args.input.open(newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            if row["group"] not in {"MS", "non-MS"}:
                raise ValueError("Group must be MS or non-MS.")
            groups[tuple(row[key] for key in keys)].append(row)

    results = []
    for endpoint, rows in groups.items():
        if len({row["donor"] for row in rows}) != len(rows):
            raise ValueError(f"Duplicate donor in {endpoint}.")
        for model, covariates in MODELS.items():
            results.append(dict(zip(keys, endpoint), model=model, **fit(rows, covariates)))
    if not results:
        raise ValueError("The input has no donor measurements.")
    args.output.mkdir(parents=True)
    with (args.output / "Models_reproduced.csv").open("x", newline="", encoding="utf-8") as target:
        writer = csv.DictWriter(target, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
