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

"""Shared non-parametric statistics used by the figure-specific scripts."""

from __future__ import annotations

import itertools
import math
from collections.abc import Iterable

import numpy as np
from scipy import stats


def holm_adjust(p_values: Iterable[float]) -> np.ndarray:
    values = np.asarray(list(p_values), dtype=float)
    adjusted = np.full(values.shape, np.nan, dtype=float)
    valid = np.flatnonzero(np.isfinite(values))
    if not len(valid):
        return adjusted
    order = valid[np.argsort(values[valid])]
    running = 0.0
    total = len(order)
    for rank, index in enumerate(order):
        running = max(running, min((total - rank) * values[index], 1.0))
        adjusted[index] = running
    return adjusted


def benjamini_hochberg(p_values: Iterable[float]) -> np.ndarray:
    values = np.asarray(list(p_values), dtype=float)
    adjusted = np.full(values.shape, np.nan, dtype=float)
    valid = np.flatnonzero(np.isfinite(values))
    if not len(valid):
        return adjusted
    order = valid[np.argsort(values[valid])]
    total = len(order)
    running = 1.0
    for reverse_rank, index in enumerate(order[::-1], start=1):
        rank = total - reverse_rank + 1
        running = min(running, values[index] * total / rank)
        adjusted[index] = min(running, 1.0)
    return adjusted


def cliffs_delta(x: Iterable[float], y: Iterable[float]) -> float:
    left = np.asarray(list(x), dtype=float)
    right = np.asarray(list(y), dtype=float)
    left = left[np.isfinite(left)]
    right = right[np.isfinite(right)]
    if not len(left) or not len(right):
        return math.nan
    greater = (left[:, None] > right[None, :]).sum()
    lower = (left[:, None] < right[None, :]).sum()
    return float((greater - lower) / (len(left) * len(right)))


def cliffs_magnitude(delta: float) -> str:
    if not np.isfinite(delta):
        return ""
    value = abs(delta)
    if value < 0.147:
        return "negligible"
    if value < 0.33:
        return "small"
    if value < 0.474:
        return "medium"
    return "large"


def mann_whitney_two_sided(
    x: Iterable[float], y: Iterable[float], method: str = "asymptotic"
) -> tuple[float, float]:
    left = np.asarray(list(x), dtype=float)
    right = np.asarray(list(y), dtype=float)
    left = left[np.isfinite(left)]
    right = right[np.isfinite(right)]
    if not len(left) or not len(right):
        return math.nan, math.nan
    result = stats.mannwhitneyu(
        left, right, alternative="two-sided", method=method
    )
    return float(result.statistic), float(result.pvalue)


def exact_spearman(
    x: Iterable[float],
    y: Iterable[float],
    *,
    exact_max_n: int = 9,
    monte_carlo_permutations: int = 100_000,
    seed: int = 20260101,
) -> tuple[int, float, float, str]:
    """Two-sided Spearman test with exhaustive or deterministic permutation P.

    Missing pairs are removed. For n <= ``exact_max_n`` every permutation of
    the paired y values is evaluated. Larger samples use a fixed-seed Monte
    Carlo permutation test with the standard plus-one correction.
    """
    left = np.asarray(list(x), dtype=float)
    right = np.asarray(list(y), dtype=float)
    valid = np.isfinite(left) & np.isfinite(right)
    left = left[valid]
    right = right[valid]
    n = len(left)
    if n < 3 or np.unique(left).size < 2 or np.unique(right).size < 2:
        return n, math.nan, math.nan, "not_calculated"

    left_rank = stats.rankdata(left)
    right_rank = stats.rankdata(right)
    left_centered = left_rank - left_rank.mean()
    right_centered = right_rank - right_rank.mean()
    denominator = float(
        np.sqrt(np.sum(left_centered**2) * np.sum(right_centered**2))
    )
    if denominator == 0:
        return n, math.nan, math.nan, "not_calculated"
    observed = float(np.dot(left_centered, right_centered) / denominator)
    threshold = abs(observed) - 1e-12

    if n <= exact_max_n:
        extreme = 0
        total = 0
        for permutation in itertools.permutations(range(n)):
            rho = float(
                np.dot(left_centered, right_centered[list(permutation)])
                / denominator
            )
            extreme += int(abs(rho) >= threshold)
            total += 1
        return n, observed, extreme / total, "exact_two_sided_permutation"

    generator = np.random.default_rng(seed)
    extreme = 0
    for _ in range(monte_carlo_permutations):
        rho = float(
            np.dot(left_centered, generator.permutation(right_centered))
            / denominator
        )
        extreme += int(abs(rho) >= threshold)
    p_value = (extreme + 1) / (monte_carlo_permutations + 1)
    return n, observed, p_value, "monte_carlo_two_sided_permutation"
