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

# Cortical pathology (PLP / NeuN / MHC-II) post-processing
#
# This script merges canonical QuPath measurement CSV exports into one table.

import argparse
from pathlib import Path

import pandas as pd


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Combine cortical-pathology QuPath measurement exports."
    )
    parser.add_argument(
        "--input-directory",
        default=".",
        help="Directory containing canonical per-image measurement CSV files.",
    )
    parser.add_argument(
        "--sample-metadata",
        required=True,
        help="Canonical de-identified sample_metadata.csv.",
    )
    parser.add_argument(
        "--output-file",
        default="cortical_pathology_measurements.csv",
        help="Canonical combined CSV output.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_directory = Path(args.input_directory).expanduser().resolve()
    if not input_directory.is_dir():
        raise FileNotFoundError(f"Input directory not found: {input_directory}")

    metadata_path = Path(args.sample_metadata).expanduser().resolve()
    output_file = Path(args.output_file).expanduser().resolve()
    if metadata_path.suffix.lower() != ".csv" or not metadata_path.is_file():
        raise FileNotFoundError(
            f"Canonical sample metadata CSV not found: {metadata_path}"
        )

    csv_files = sorted(
        path
        for path in input_directory.glob("*.csv")
        if path.resolve() not in {metadata_path, output_file}
    )

    tables = []
    for file_path in csv_files:
        data = pd.read_csv(file_path, encoding="utf-8-sig", sep="\t")
        if len(data.columns) == 1:
            data = pd.read_csv(file_path, encoding="utf-8-sig", sep=",")
        if "image_id" not in data.columns:
            raise ValueError(
                f"{file_path.name} must contain an explicit 'image_id' column. "
                "Measurement type and sample identity are not inferred from filenames."
            )
        tables.append(data)

    if not tables:
        raise FileNotFoundError(f"No measurement CSV files found in {input_directory}")
    combined = pd.concat(tables, ignore_index=True, join="outer")

    metadata = pd.read_csv(metadata_path, dtype=str).drop_duplicates()
    required_metadata_columns = {
        "image_id", "block_id", "donor_id", "donor_group", "region"
    }
    missing = required_metadata_columns.difference(metadata.columns)
    if missing:
        raise ValueError(
            f"sample_metadata.csv is missing required columns: {sorted(missing)}"
        )
    if not metadata["image_id"].is_unique:
        raise ValueError("sample_metadata.csv must contain one row per image_id.")

    combined = combined.merge(
        metadata, on="image_id", how="left", validate="many_to_one"
    )
    if combined["donor_id"].isna().any():
        missing_ids = sorted(
            combined.loc[combined["donor_id"].isna(), "image_id"].unique()
        )
        raise ValueError(
            f"Measurements lack metadata for image_id values: {missing_ids}"
        )

    ordered_columns = ["image_id"] + [
        column for column in combined.columns if column != "image_id"
    ]
    output_file.parent.mkdir(parents=True, exist_ok=True)
    combined[ordered_columns].to_csv(output_file, index=False)
    print(f"Combined files into {output_file}")
    print(f"Total rows: {len(combined)}")


if __name__ == "__main__":
    main()
