#!/usr/bin/env python3
"""
Log2 transformation for proteomics data.

This script provides the log2 transformation function that applies
log2 to sample intensity columns while preserving identifier columns.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

# Make the shared proteomics-common helpers importable when run standalone.
sys.path.insert(
    0,
    os.path.join(
        os.path.dirname(os.path.abspath(__file__)),
        "..",
        "..",
        "proteomics-common",
        "scripts",
    ),
)

from column_detection import (  # noqa: E402
    detect_identifier_columns,
    print_column_report,
)


def log2_normalize(df, id_columns=None):
    """
    Applies a Log2 transformation to the sample intensity columns.

    Parameters:
    df (pd.DataFrame): The input dataframe containing proteomics data.
    id_columns (list): List of column names that are NOT samples.
                      If None, will auto-detect identifier columns.

    Returns:
    pd.DataFrame: A new dataframe with Log2 transformed sample intensities.
    """
    # Create a copy to prevent altering the original dataframe
    df_log2 = df.copy()

    # Auto-detect identifier columns if not provided
    if id_columns is None:
        id_columns = detect_identifier_columns(df_log2)
        print(f"Auto-detected identifier columns: {id_columns}")

    # Isolate the sample columns
    sample_cols = df_log2.columns.drop(id_columns)

    # Apply log2 to the sample columns using NumPy
    df_log2[sample_cols] = np.log2(df_log2[sample_cols])

    return df_log2


def quantile_normalize(df, id_columns):
    """
    Apply classic rank-based quantile normalization to sample columns.

    Forces every sample column to share an identical intensity
    distribution by mapping each value to the mean of the sorted
    values across samples at the same rank.

    Parameters:
    df (pd.DataFrame): The input dataframe containing proteomics data.
    id_columns (list): List of column names that are NOT samples.

    Returns:
    pd.DataFrame: A new dataframe with id_columns preserved and the
                  sample columns quantile normalized. The input is not
                  mutated.
    """
    # Create a copy to prevent altering the original dataframe
    df_qn = df.copy()

    # Isolate the sample columns (everything that is not an identifier)
    sample_cols = df_qn.columns.drop(id_columns)
    samples = df_qn[sample_cols]

    # Reference distribution: mean of the sorted values across samples
    # at each rank position. NaNs are ignored when computing the mean.
    sorted_values = np.sort(samples.to_numpy(), axis=0)
    reference = np.nanmean(sorted_values, axis=1)

    # Reference values are indexed by rank position 1..n. For tied
    # values, rank(method="average") yields fractional ranks, so we
    # interpolate the reference at those positions.
    ref_positions = np.arange(1, len(reference) + 1)

    # Replace each value by the reference value at its rank. NaN values
    # are ranked as NaN and therefore left in place.
    for col in sample_cols:
        col_ranks = samples[col].rank(method="average")
        normalized = np.interp(col_ranks.to_numpy(), ref_positions, reference)
        # Preserve NaN positions (np.interp does not propagate them).
        normalized = np.where(col_ranks.isna().to_numpy(), np.nan, normalized)
        df_qn[col] = pd.Series(normalized, index=samples.index)

    return df_qn


def load_proteomics_data(file_path):
    """
    Load proteomics data from file.

    Parameters:
    file_path (str): Path to input file (CSV, TSV, Excel)

    Returns:
    pd.DataFrame: Loaded dataframe
    """
    file_ext = os.path.splitext(file_path)[1].lower()

    if file_ext == ".csv":
        df = pd.read_csv(file_path)
    elif file_ext == ".tsv" or file_ext == ".txt":
        df = pd.read_csv(file_path, sep="\t")
    elif file_ext in [".xlsx", ".xls"]:
        df = pd.read_excel(file_path)
    else:
        raise ValueError(f"Unsupported file format: {file_ext}")

    return df


def main():
    parser = argparse.ArgumentParser(
        description="Log2 transformation for proteomics data"
    )

    # Required arguments
    parser.add_argument(
        "--input", required=True, help="Input data file (CSV/TSV/Excel)"
    )
    parser.add_argument("--output", required=True, help="Output file path")

    # Optional arguments
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=None,
        help="Identifier columns (default: auto-detect)",
    )
    parser.add_argument(
        "--show_column_report",
        action="store_true",
        help="Show detailed column detection report",
    )
    parser.add_argument(
        "--add_small_value",
        type=float,
        default=0.0,
        help="Add small value to avoid log2(0) (default: 0 = no addition)",
    )
    parser.add_argument(
        "--quantile_normalize",
        action="store_true",
        help="Apply quantile normalization after the log2 transform",
    )

    args = parser.parse_args()

    try:
        # Load data
        print(f"Loading data from: {args.input}")
        df = load_proteomics_data(args.input)
        print(f"Loaded {len(df)} proteins with {len(df.columns)} columns")

        # Show column report if requested
        if args.show_column_report:
            print_column_report(df)
            print()

        # Determine ID columns
        if args.id_columns is None:
            # Auto-detect identifier columns
            id_columns = detect_identifier_columns(df)
            print(f"Auto-detected identifier columns: {id_columns}")
        else:
            id_columns = args.id_columns
            # Check if specified ID columns exist
            missing_id_cols = [col for col in id_columns if col not in df.columns]
            if missing_id_cols:
                print(
                    f"Warning: Some specified ID columns not found: {missing_id_cols}"
                )
                print(f"Available columns: {list(df.columns)}")
                # Try auto-detection as fallback
                auto_id_columns = detect_identifier_columns(df)
                print(f"Auto-detected identifier columns: {auto_id_columns}")
                # Unattended (run by MSFlow) there is nobody to ask: take the detected columns.
                use_auto = input("Use auto-detected columns instead? (y/n): ") if sys.stdin.isatty() else "y"
                if use_auto.lower() == "y":
                    id_columns = auto_id_columns

        # Identify sample columns
        sample_cols = df.columns.drop(id_columns)

        # Check for zeros or negative values
        if args.add_small_value == 0:
            # Check for zeros or negative values
            min_value = df[sample_cols].min().min()
            if min_value <= 0:
                print(f"Warning: Data contains values <= 0 (min = {min_value})")
                print("Log2 of values <= 0 will produce NaN or -inf")
                print("Consider using --add_small_value parameter")
        else:
            # Add small value to avoid log2(0)
            print(f"Adding {args.add_small_value} to all sample values before log2")
            df[sample_cols] = df[sample_cols] + args.add_small_value

        # Apply log2 transformation
        print("Applying log2 transformation...")
        df_log2 = log2_normalize(df, id_columns=id_columns)

        # Optionally apply quantile normalization on the log2 values
        if args.quantile_normalize:
            print("Applying quantile normalization...")
            df_log2 = quantile_normalize(df_log2, id_columns=id_columns)

        # Check for NaN or infinite values
        nan_count = df_log2[sample_cols].isna().sum().sum()
        inf_count = np.isinf(df_log2[sample_cols]).sum().sum()

        if nan_count > 0:
            print(f"Warning: {nan_count} NaN values after log2 transformation")
        if inf_count > 0:
            print(f"Warning: {inf_count} infinite values after log2 transformation")

        # Calculate statistics
        print("\nSample statistics after log2 transformation:")
        for col in sample_cols[:5]:  # Show first 5 samples
            col_data = df_log2[col].dropna()
            if len(col_data) > 0:
                print(
                    f"  {col}: mean={col_data.mean():.2f}, std={col_data.std():.2f}, "
                    f"min={col_data.min():.2f}, max={col_data.max():.2f}"
                )

        # Save results
        output_ext = os.path.splitext(args.output)[1].lower()
        if output_ext == ".csv":
            df_log2.to_csv(args.output, index=False)
        elif output_ext == ".tsv" or output_ext == ".txt":
            df_log2.to_csv(args.output, sep="\t", index=False)
        elif output_ext in [".xlsx", ".xls"]:
            df_log2.to_excel(args.output, index=False)
        else:
            # Default to CSV
            df_log2.to_csv(args.output, index=False)

        print(f"\nLog2 transformed data saved to: {args.output}")

        # Print summary
        print("\nSummary:")
        print(f"- Input file: {args.input}")
        print(f"- Output file: {args.output}")
        print(f"- ID columns used: {args.id_columns}")
        print(f"- Samples transformed: {len(sample_cols)}")
        print(f"- Small value added: {args.add_small_value}")
        print(f"- Quantile normalized: {args.quantile_normalize}")
        if nan_count > 0:
            print(f"- NaN values: {nan_count}")
        if inf_count > 0:
            print(f"- Infinite values: {inf_count}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
