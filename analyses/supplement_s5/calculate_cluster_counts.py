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

"""Replay the positive-cell distance comparisons in Supplementary Fig. S5d–g."""
import csv
from collections import Counter, defaultdict, deque
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def cluster_sizes(points, radius, core_min, final_min):
    radius_squared = radius ** 2
    neighbors = [
        [j for j, (u, v) in enumerate(points)
         if (x - u) ** 2 + (y - v) ** 2 <= radius_squared]
        for x, y in points
    ]
    core = [len(row) >= core_min for row in neighbors]
    labels = [-1] * len(points)
    for seed, is_core in enumerate(core):
        if not is_core or labels[seed] >= 0:
            continue
        labels[seed] = seed
        queue = deque([seed])
        while queue:
            for cell in neighbors[queue.popleft()]:
                if labels[cell] >= 0:
                    continue
                labels[cell] = seed
                if core[cell]:
                    queue.append(cell)
    counts = Counter(label for label in labels if label >= 0)
    return [size for size in counts.values() if size >= final_min]


def main():
    """Calculate cluster counts from coordinates and explicit analysis settings."""
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=ROOT / 'positive_coordinates.csv')
    parser.add_argument('--settings', type=Path, default=ROOT / 'settings.csv')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    points = defaultdict(list)
    with args.input.open() as source:
        for row in csv.DictReader(source):
            points[row['marker']].append((float(row['x_um']), float(row['y_um'])))
    with args.settings.open() as source:
        settings = list(csv.DictReader(source))
    with args.output.open('x', newline='') as target:
        writer = csv.writer(target)
        writer.writerow(['marker', 'radius_um', 'core_min', 'final_min',
                         'positive_cells', 'retained_clusters', 'assigned_cells'])
        for marker, coordinates in sorted(points.items()):
            for row in settings:
                radius = int(row['radius_um'])
                core = int(row['core_min'])
                minimum = int(row['final_min'])
                sizes = cluster_sizes(coordinates, radius, core, minimum)
                writer.writerow([marker, radius, core, minimum, len(coordinates),
                                 len(sizes), sum(sizes)])


if __name__ == '__main__':
    main()
