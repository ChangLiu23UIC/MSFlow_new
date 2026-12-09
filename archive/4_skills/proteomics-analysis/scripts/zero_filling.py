#!/usr/bin/env python3
"""
Zero-filling (imputation) for proteomics data.

Fills missing values in sample columns with literal 0. Pairs with the
log2 transformation downstream (log2(x+1)), which handles the resulting
zeros without producing -inf.
"""

import argparse
import os
import sys

import pandas as pd

# Import column detection utilities
from column_detection import (
    detect_identifier_columns,
    print_column_report,
)


def impute_zero(df, id_columns=None):
    """
    Fill missing values in sample columns with literal 0.

    Parameters:
    df (pd.DataFrame): The input dataframe containing proteomics data.
    id_columns (list): List of column names that are NOT samples (metadata).
                      If None, will auto-detect identifier columns.

    Returns:
    pd.DataFrame: A new dataframe with missing values filled with 0.
    """
    df_imputed = df.copy()

    if id_columns is None:
        id_columns = detect_identifier_columns(df_imputed)
        print(f"Auto-detected identifier columns: {id_columns}")

    sample_cols = df_imputed.columns.drop(id_columns)

    # Coerce each sample column to numeric (so non-numeric strings become NaN
    # and get filled with 0 too), then fill NaN with 0.
    for col in sample_cols:
        df_imputed[col] = pd.to_numeric(df_imputed[col], errors="coerce").fillna(0)

    return df_imputed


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
        description=(
            "Zero-filling for proteomics data: "
            "Fill missing values with literal 0"
        )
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

        # Count missing values before imputation
        sample_cols = df.columns.drop(id_columns)
        missing_before = df[sample_cols].isna().sum().sum()
        print(f"Missing values before imputation: {missing_before}")

        # Apply zero-filling
        print("Applying zero-filling (fill NaN with 0)...")
        df_imputed = impute_zero(df, id_columns=id_columns)

        # Count missing values after imputation
        missing_after = df_imputed[sample_cols].isna().sum().sum()
        print(f"Missing values after imputation: {missing_after}")

        # Save results
        output_ext = os.path.splitext(args.output)[1].lower()
        if output_ext == ".csv":
            df_imputed.to_csv(args.output, index=False)
        elif output_ext == ".tsv" or output_ext == ".txt":
            df_imputed.to_csv(args.output, sep="\t", index=False)
        elif output_ext in [".xlsx", ".xls"]:
            df_imputed.to_excel(args.output, index=False)
        else:
            # Default to CSV
            df_imputed.to_csv(args.output, index=False)

        print(f"Zero-filled data saved to: {args.output}")

        # Print summary
        print("\nSummary:")
        print(f"- Input file: {args.input}")
        print(f"- Output file: {args.output}")
        print(f"- ID columns used: {id_columns}")
        print(f"- Samples processed: {len(sample_cols)}")
        print(f"- Missing values filled: {missing_before - missing_after}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
