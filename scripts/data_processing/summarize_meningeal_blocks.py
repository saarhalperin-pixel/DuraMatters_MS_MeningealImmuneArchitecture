# Copyright (c) 2026 The Dura Matters authors
# SPDX-License-Identifier: CC-BY-4.0

"""Summarize replicate image measurements at the block level."""

import argparse
from pathlib import Path

import pandas as pd


BLOCK_KEY = ["block_id", "marker", "experiment_type"]
LABELS = [
    "measurement_ID", "donor_code", "donor_group", "block_type",
    "region", "sub-region_1", "sub-region_2",
]
REQUIRED_MEASUREMENTS = [
    "total_cells_detected", "positive_cells_nr", "tissue_area_mm2", "positive_density_mm2",
]


def read_table(path):
    types = dict.fromkeys(BLOCK_KEY, "string")
    if path.suffix.lower() == ".xlsx":
        return pd.read_excel(path, dtype=types)
    return pd.read_csv(path, dtype=types)


def summarize_blocks(images, metadata):
    """Take medians across images for each retained block, marker and preparation."""
    for source, table, required in (
        ("Image table", images, BLOCK_KEY + REQUIRED_MEASUREMENTS),
        ("Block metadata", metadata, BLOCK_KEY + ["donor_code", "donor_group"]),
    ):
        missing = set(required).difference(table.columns)
        if missing:
            raise ValueError(f"{source} is missing columns: {', '.join(sorted(missing))}")
        if table[BLOCK_KEY].isna().to_numpy().any():
            raise ValueError(f"{source} contains an empty block key")
    if metadata.duplicated(BLOCK_KEY).any():
        raise ValueError("Block metadata must have one row per block, marker and preparation")
    if "image_ID" in images and images["image_ID"].duplicated().any():
        raise ValueError("Each image measurement must have a distinct image_ID")

    # The metadata determines which blocks to retain and carries the curated region
    # flags. Acquisition names and imaging labels are not used to infer anatomy.
    columns = [c for c in metadata if c in LABELS or c.startswith("is_")]
    labels = metadata[BLOCK_KEY + columns]
    metrics = [
        c for c in images.select_dtypes(include="number")
        if c not in LABELS and c != "image_ID" and c not in BLOCK_KEY
    ]
    if set(REQUIRED_MEASUREMENTS).difference(metrics):
        raise ValueError("Cell counts, tissue area and cell density columns must be numeric")
    grouped = images.groupby(BLOCK_KEY, sort=False)
    medians = grouped[metrics].median()
    medians["n_source_images"] = grouped.size()
    blocks = labels.merge(medians.reset_index(), on=BLOCK_KEY, how="left", validate="one_to_one")
    if blocks["n_source_images"].isna().any():
        raise ValueError("At least one retained block has no matching images")
    return blocks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--images", required=True, type=Path, help="Image-level CSV or XLSX")
    parser.add_argument("--block-metadata", required=True, type=Path,
                        help="CSV or XLSX with the retained block keys, donor labels and region flags")
    parser.add_argument("--output", required=True, type=Path, help="Block summary CSV")
    args = parser.parse_args()
    blocks = summarize_blocks(read_table(args.images), read_table(args.block_metadata))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    blocks.to_csv(args.output, index=False)
    print(f"Summarized {len(blocks)} retained block records.")


if __name__ == "__main__":
    main()
