#!/usr/bin/env python3
"""
Count identified proteins, peptides, and PSMs per sample.

This script tallies identification counts from proteomics result tables and
writes a tidy CSV with columns Sample, Level, Count. Two input shapes are
supported:

- ``matrix`` mode: a wide intensity matrix (e.g. FragPipe combined_protein.tsv
  or combined_peptide.tsv) where each sample is a column. A row counts toward a
  sample when its value is non-NaN and non-zero.
- ``long`` mode: a long PSM table (e.g. FragPipe psm.tsv) where each row is one
  PSM. Counts are the number of rows per run/spectrum-file column.
"""

import argparse
import os
import sys

import pandas as pd


def load_data(file_path):
    """
    Load a tabular file into a pandas DataFrame.

    Supports .csv, .tsv/.txt (tab separated), and .xlsx/.xls.

    Parameters:
    file_path (str): Path to the input file.

    Returns:
    pd.DataFrame: The loaded data.
    """
    file_ext = os.path.splitext(file_path)[1].lower()

    if file_ext == ".csv":
        return pd.read_csv(file_path)
    if file_ext in (".tsv", ".txt"):
        return pd.read_csv(file_path, sep="\t")
    if file_ext in (".xlsx", ".xls"):
        return pd.read_excel(file_path)
    raise ValueError(f"Unsupported file format: {file_ext}")


def count_from_matrix(df, id_columns):
    """
    Count identified entries per sample from a wide intensity matrix.

    A row (protein or peptide) counts toward a sample if its value in that
    sample column is non-NaN and non-zero.

    Parameters:
    df (pd.DataFrame): Wide matrix with metadata columns and sample columns.
    id_columns (list): Column names that are metadata (not samples).

    Returns:
    dict: Mapping of {sample: count}.
    """
    sample_cols = [col for col in df.columns if col not in id_columns]

    if not sample_cols:
        raise ValueError(
            f"No sample columns found. ID columns: {id_columns}. "
            f"Available columns: {list(df.columns)}"
        )

    counts = {}
    for sample in sample_cols:
        identified = df[sample].notna() & (df[sample] != 0)
        counts[sample] = int(identified.sum())
    return counts


def count_psms_long(df, run_column):
    """
    Count PSMs per run from a long PSM table.

    Each row is one PSM; counts are the number of rows grouped by the
    run/spectrum-file column.

    Parameters:
    df (pd.DataFrame): Long PSM table.
    run_column (str): Column identifying the run / spectrum file.

    Returns:
    dict: Mapping of {run: row_count}.
    """
    if run_column not in df.columns:
        raise ValueError(
            f"Run column '{run_column}' not found. "
            f"Available columns: {list(df.columns)}"
        )

    grouped = df.groupby(run_column).size()
    return {str(run): int(count) for run, count in grouped.items()}


def counts_to_frame(counts, level):
    """
    Convert a {sample: count} dict into a tidy DataFrame.

    Parameters:
    counts (dict): Mapping of {sample: count}.
    level (str): Identification level label (e.g. "Protein").

    Returns:
    pd.DataFrame: Columns Sample, Level, Count.
    """
    return pd.DataFrame(
        {
            "Sample": list(counts.keys()),
            "Level": level,
            "Count": list(counts.values()),
        }
    )


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Count identified proteins, peptides, or PSMs per sample and write "
            "a tidy counts CSV (Sample, Level, Count)."
        )
    )
    parser.add_argument(
        "--input", required=True, help="Input data file (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--level",
        required=True,
        choices=["protein", "peptide", "psm"],
        help="Identification level being counted",
    )
    parser.add_argument(
        "--mode",
        default="matrix",
        choices=["matrix", "long"],
        help="Input shape: wide matrix or long table (default: matrix)",
    )
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=["Protein", "Gene"],
        help="Metadata (non-sample) columns for matrix mode (default: Protein Gene)",
    )
    parser.add_argument(
        "--run_column",
        default="Spectrum File",
        help="Run / spectrum-file column for long mode (default: 'Spectrum File')",
    )
    parser.add_argument("--output", required=True, help="Output tidy counts CSV file")

    args = parser.parse_args()

    level_label = args.level.capitalize() if args.level != "psm" else "PSM"

    try:
        print(f"Loading data from: {args.input}")
        df = load_data(args.input)
        print(f"Loaded {len(df)} rows with {len(df.columns)} columns")

        if args.mode == "long":
            counts = count_psms_long(df, args.run_column)
        else:
            counts = count_from_matrix(df, args.id_columns)

        counts_df = counts_to_frame(counts, level_label)
        counts_df.to_csv(args.output, index=False)

        print(f"\n{level_label} identification counts:")
        print("-" * 40)
        print(f"{'Sample':<28}{'Count':>12}")
        print("-" * 40)
        for _, row in counts_df.iterrows():
            print(f"{row['Sample']:<28}{row['Count']:>12,}")
        print("-" * 40)
        print(f"Counts written to: {args.output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
