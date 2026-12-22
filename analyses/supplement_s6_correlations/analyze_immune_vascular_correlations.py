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

"""Calculate the prespecified immune–vascular correlations and Holm correction.

Comparisons.csv defines the complete correction family. Donor_inputs.json
contains the paired measurements. Use the same schemas with --input and
--comparisons to supply measurements and prespecified comparisons for a new study.
"""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import rankdata


def correlation(rows, measurement, permutation_indices):
    x = rankdata([float(row["profile_area_percent"]) for row in rows])
    y = rankdata([float(row[measurement]) for row in rows])
    x -= x.mean()
    y -= y.mean()
    denominator = np.linalg.norm(x) * np.linalg.norm(y)
    if denominator == 0:
        raise ValueError("Spearman correlation requires variation in both measures.")
    n = len(rows)
    if n > 9:
        raise ValueError("This exhaustive permutation implementation supports up to nine donors.")
    if n not in permutation_indices:
        permutation_indices[n] = np.fromiter(
            itertools.chain.from_iterable(itertools.permutations(range(n))),
            dtype=np.int8, count=math.factorial(n) * n,
        ).reshape(-1, n)
    rho = float(x @ y / denominator)
    permuted = y[permutation_indices[n]] @ x / denominator
    # Include equally extreme permutations, allowing for floating-point error.
    p_value = float(np.mean(np.abs(permuted) >= abs(rho) - 1e-12))
    return rho, p_value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    directory = Path(__file__).resolve().parent
    parser.add_argument("--input", type=Path, default=directory / "Donor_inputs.json")
    parser.add_argument("--comparisons", type=Path, default=directory / "Comparisons.csv")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    donors = json.loads(args.input.read_text())
    with args.comparisons.open(newline="") as source:
        comparisons = list(csv.DictReader(source))
    results = []
    permutation_indices = {}
    for comparison in comparisons:
        measurement = comparison["measurement"]
        rows = [
            row for row in donors
            if all(row[key] == comparison[key] for key in ("marker", "immune_marker", "group"))
            and row[measurement] not in ("", "nan", None)
        ]
        rows.sort(key=lambda row: row["donor"])
        if len({row["donor"] for row in rows}) != len(rows):
            raise ValueError("Each comparison must contain one measurement pair per donor.")
        rho, p_value = correlation(rows, measurement, permutation_indices)
        results.append(dict(comparison, n=len(rows), rho=rho, p_raw=p_value))

    # Holm correction uses every prespecified comparison in this family.
    running = 0.0
    for rank, row in enumerate(sorted(results, key=lambda row: row["p_raw"])):
        running = max(running, min(1.0, (len(results) - rank) * row["p_raw"]))
        row["p_Holm"] = running
    if not results:
        raise ValueError("No comparisons were supplied.")
    args.output.mkdir(parents=True)
    with (args.output / "Correlations_reproduced.csv").open("x", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
