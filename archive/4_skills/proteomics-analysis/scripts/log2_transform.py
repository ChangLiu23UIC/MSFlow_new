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

# Import column detection utilities
from column_detection import (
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
        default=1.0,
        help=(
            "Add small value to each intensity before log2 to avoid log2(0). "
            "Default: 1.0 — pairs with zero-imputation upstream, producing "
            "log2(x+1) (pseudo-count transform). Set to 0 to disable."
        ),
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
                use_auto = input("Use auto-detected columns instead? (y/n): ")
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
        if nan_count > 0:
            print(f"- NaN values: {nan_count}")
        if inf_count > 0:
            print(f"- Infinite values: {inf_count}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
