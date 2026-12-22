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

#!/usr/bin/env python3
"""Measure CD45 staining features and classify already detected cells.

Nuclear DAB optical density is an image measurement, not a claim that CD45 is
located in the nucleus. Detection, tissue inclusion and manual review are
separate steps. Missing required measurements remain unresolved.
"""
import math

PROFILE = {'expansion_um': 1.2, 'nuclear_DAB_mean_min': 0.05, 'brown_pixel_DAB_min': 0.07, 'nuclear_brown_fraction_min': 0.05, 'strong_nuclear_DAB_min': 0.14, 'weak_cell_ring_contrast_min': 0.01, 'background_inner_um': 2.0, 'background_outer_um': 5.0}

def finite(x):
    return isinstance(x, (float, int)) and not isinstance(x, bool) and math.isfinite(x)

def classify(m):
    """Accept nuclear_DAB_mean, nuclear_brown_fraction, ring_contrast.

    The strong-stain branch can be evaluated with missing background. A missing
    required weak-stain contrast remains pending. Apply reviewed overrides
    separately, matching the image and cell identifiers.
    """
    result = dict(classification=None, status='phenotype_pending', reasons=[])
    d = m.get('nuclear_DAB_mean')
    fraction = m.get('nuclear_brown_fraction')
    delta = m.get('ring_contrast')
    if not finite(d):
        result['reasons'] = ['missing_nuclear_DAB_mean']
        return result
    if finite(fraction) and not 0 <= fraction <= 1:
        raise ValueError('Brown fraction must be between 0 and 1')
    if d < PROFILE['nuclear_DAB_mean_min']:
        label, reason = 'CD45-', 'nuclear_DAB_below_minimum'
    elif not finite(fraction):
        result['reasons'] = ['missing_nuclear_brown_fraction']
        return result
    elif fraction < PROFILE['nuclear_brown_fraction_min']:
        label, reason = 'CD45-', 'insufficient_nuclear_brown_pixels'
    elif d >= PROFILE['strong_nuclear_DAB_min']:
        label, reason = 'CD45+', 'strong_DAB_with_brown_pixel_evidence'
    elif not finite(delta):
        result['reasons'] = ['missing_weak_cell_ring_contrast']
        return result
    elif delta >= PROFILE['weak_cell_ring_contrast_min']:
        label, reason = 'CD45+', 'weak_DAB_with_ring_contrast_support'
    else:
        label, reason = 'CD45-', 'weak_DAB_without_ring_contrast_support'
    result.update(classification=label, status='classified', reasons=[reason])
    return result

def measure_pixels(rgb, nucleus, original_cell, pixel_size_um, stains, white_reference,
                   neighbor_cells=None):
    """Measure 1.2um ring inside original territory from native arrays.

    Optional neighbour-excluded background is diagnostic only and does not
    change the classification measurements.
    Insufficient clean background remains unavailable rather than defaulting zero.
    """
    import numpy as np
    from scipy import ndimage
    rgb = np.asarray(rgb, dtype=float)
    nucleus = np.asarray(nucleus, dtype=bool)
    original_cell = np.asarray(original_cell, dtype=bool)
    if rgb.shape[:2] != nucleus.shape or nucleus.shape != original_cell.shape:
        raise ValueError('Pixels and masks must share one coordinate grid')
    if not nucleus.any():
        raise ValueError('Nucleus must be nonempty')
    # Historical exported territories can omit rasterised nuclear edge pixels.
    # Preserve the nucleus, record the discrepancy, never silently trim it.
    missing_nuclear_pixels = int((nucleus & ~original_cell).sum())
    original_cell = original_cell | nucleus
    pw, ph = pixel_size_um
    if not (pw > 0 and ph > 0):
        raise ValueError('Positive physical calibration required')
    channels = -np.log10(np.maximum(rgb, 1) / np.asarray(white_reference)) @ np.linalg.inv(np.asarray(stains))
    hema, dab = channels[:, :, 0], channels[:, :, 1]
    distance = ndimage.distance_transform_edt(~nucleus, sampling=(ph, pw))
    cell = original_cell & (distance <= PROFILE['expansion_um'])
    ring = cell & ~nucleus
    exterior = ndimage.distance_transform_edt(~cell, sampling=(ph, pw))
    bg = (exterior >= PROFILE['background_inner_um']) & (exterior <= PROFILE['background_outer_um'])
    mean_ring = float(dab[ring].mean()) if ring.any() else None
    median_bg = float(np.median(dab[bg])) if bg.any() else None
    result = dict(nuclear_brown_fraction=float(np.mean((dab[nucleus] >= PROFILE['brown_pixel_DAB_min']) & (dab[nucleus] > hema[nucleus]))),
                  native_nuclear_DAB_mean=float(dab[nucleus].mean()),
                  whole_cell_DAB_mean=float(dab[cell].mean()), ring_DAB_mean=mean_ring,
                  background_DAB_median=median_bg,
                  ring_contrast=mean_ring-median_bg if mean_ring is not None and median_bg is not None else None,
                  ring_pixels=int(ring.sum()), background_pixels=int(bg.sum()),
                  source_cell_missing_nuclear_pixels=missing_nuclear_pixels,
                  neighbor_excluded_contrast=None, neighbor_background_fraction=None)
    if neighbor_cells is not None:
        neighbors = np.asarray(neighbor_cells, dtype=bool)
        if neighbors.shape != bg.shape:
            raise ValueError('Neighbor mask must use same pixel grid')
        clean = bg & ~neighbors
        result['neighbor_background_fraction'] = float(np.mean(neighbors[bg])) if bg.any() else None
        result['clean_background_pixels'] = int(clean.sum())
        if clean.sum() >= 25 and mean_ring is not None:
            result['neighbor_excluded_contrast'] = mean_ring-float(np.median(dab[clean]))
    return result

def main():
    """Classify a measurement CSV without changing it or applying manual labels."""
    import argparse
    import csv
    from pathlib import Path
    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    fields = ['image_id', 'cell_id', 'nuclear_DAB_mean',
              'nuclear_brown_fraction', 'ring_contrast']
    with args.input.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        missing = set(fields).difference(reader.fieldnames or [])
        if missing:
            parser.error('Missing columns: ' + ', '.join(sorted(missing)))
        rows = []
        for row in reader:
            measurements = {key: float(row[key]) if row[key].strip() else None
                            for key in fields[2:]}
            result = classify(measurements)
            rows.append({'image_id': row['image_id'], 'cell_id': row['cell_id'],
                         'classification': result['classification'],
                         'status': result['status'],
                         'reason': '; '.join(result['reasons'])})
    with args.output.open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=['image_id', 'cell_id',
                              'classification', 'status', 'reason'])
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
