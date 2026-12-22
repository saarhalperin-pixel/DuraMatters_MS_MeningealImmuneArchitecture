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

"""Refine PDPN staining within accepted masks using control-derived thresholds.

Input arrays must share a calibrated pixel grid. Thresholds must be determined
from no-primary controls processed using the same signal calculation.
"""
import numpy as np
from scipy import ndimage as ndi
BACKGROUND_SIGMA_UM = 50.
SCALES_UM = [2.5, 5., 10.]

def signals(dab, domain, pixel_um):
    weights = domain.astype(np.float32)
    den = ndi.gaussian_filter(weights, BACKGROUND_SIGMA_UM / pixel_um)
    local = ndi.gaussian_filter(dab * weights, BACKGROUND_SIGMA_UM / pixel_um) / np.maximum(den, 1e-6)
    contrast = dab - local
    filled = np.where(domain, dab, local)
    ridge = np.zeros_like(dab)
    for width in SCALES_UM:
        sigma = width / pixel_um
        yy = ndi.gaussian_filter(filled, sigma, order=(2, 0)) * sigma**2
        xx = ndi.gaussian_filter(filled, sigma, order=(0, 2)) * sigma**2
        xy = ndi.gaussian_filter(filled, sigma, order=(1, 1)) * sigma**2
        root = np.sqrt((xx - yy)**2 + 4 * xy**2)
        lo = (xx + yy - root) / 2
        hi = (xx + yy + root) / 2
        large = np.where(np.abs(lo) >= np.abs(hi), lo, hi)
        small = np.where(np.abs(lo) >= np.abs(hi), hi, lo)
        ratio = np.abs(small) / np.maximum(np.abs(large), 1e-8)
        response = np.maximum(-large, 0) * np.exp(-2 * ratio**2)
        response[ratio > .5] = 0
        np.maximum(ridge, response, out=ridge)
    ridge[~domain] = 0
    return contrast, ridge

def threshold_core(c, r, tc, tr):
    return (c > tc) & (r > tr)

def refine_mask(dab, domain, accepted_envelope, pixel_um, contrast_threshold, ridge_threshold):
    """Return positive pixels without filling gaps or joining separate objects."""
    if not (dab.shape == domain.shape == accepted_envelope.shape):
        raise ValueError('All input arrays must have the same shape')
    if pixel_um <= 0:
        raise ValueError('Pixel size must be positive')
    contrast, ridge = signals(np.asarray(dab, np.float32), domain, pixel_um)
    support = threshold_core(contrast, ridge, contrast_threshold, ridge_threshold) & accepted_envelope
    components, _ = ndi.label(support, np.ones((3, 3), int))
    counts = np.bincount(components.ravel())
    keep = counts >= 4
    keep[0] = False
    return keep[components]


def main():
    """Read calibrated NumPy arrays and save the refined mask as a NumPy array."""
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument('--dab', type=Path, required=True, help='DAB optical-density array (.npy)')
    parser.add_argument('--tissue', type=Path, required=True, help='Usable tissue mask (.npy)')
    parser.add_argument('--envelope', type=Path, required=True, help='Accepted profile outlines as a mask (.npy)')
    parser.add_argument('--pixel-um', type=float, required=True, help='Pixel size in micrometres')
    parser.add_argument('--contrast-threshold', type=float, required=True)
    parser.add_argument('--ridge-threshold', type=float, required=True)
    parser.add_argument('--output', type=Path, required=True, help='New boolean mask file (.npy)')
    args = parser.parse_args()

    dab = np.load(args.dab, allow_pickle=False)
    tissue = np.load(args.tissue, allow_pickle=False).astype(bool)
    envelope = np.load(args.envelope, allow_pickle=False).astype(bool)
    if any(array.ndim != 2 for array in (dab, tissue, envelope)):
        parser.error('DAB and mask inputs must be two-dimensional')
    if not np.isfinite([args.pixel_um, args.contrast_threshold, args.ridge_threshold]).all():
        parser.error('Pixel size and thresholds must be finite')
    result = refine_mask(dab, tissue, envelope, args.pixel_um,
                         args.contrast_threshold, args.ridge_threshold)
    with args.output.open('xb') as output:
        np.save(output, result, allow_pickle=False)


if __name__ == '__main__':
    main()
