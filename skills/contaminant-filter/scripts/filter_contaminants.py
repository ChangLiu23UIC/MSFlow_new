#!/usr/bin/env python3
"""
Filter contaminant (cRAP) proteins from a proteomics expression matrix.

Common laboratory contaminants (keratins, trypsin, BSA, etc.) are
distributed as the cRAP database and are typically removed before
differential-expression analysis. This script drops rows whose identifier
columns or description column match a set of contaminant / decoy patterns
and reports how many rows were removed.
"""

import argparse
import os
import sys

import pandas as pd

# Default case-insensitive substring patterns marking contaminants / decoys.
DEFAULT_PATTERNS = [
    "cRAP",
    "contam",
    "CON__",
    "Keratin",
    "REV_",
    "DECOY_",
]


def load_data(path):
    """
    Load a tabular data file based on its extension.

    Parameters:
    path (str): Path to a .csv, .tsv, .txt (tab), .xlsx or .xls file.

    Returns:
    pd.DataFrame: The loaded data.
    """
    ext = os.path.splitext(path)[1].lower()

    if ext == ".csv":
        return pd.read_csv(path)
    elif ext in [".tsv", ".txt"]:
        return pd.read_csv(path, sep="\t")
    elif ext in [".xlsx", ".xls"]:
        return pd.read_excel(path)
    else:
        raise ValueError(f"Unsupported file format: {ext}")


def filter_crap(df, id_columns, patterns=None, description_column="Description"):
    """
    Split a dataframe into clean rows and contaminant rows.

    A row is considered a contaminant if any of the supplied identifier
    columns or the description column contains one of the patterns
    (case-insensitive substring match).

    Parameters:
    df (pd.DataFrame): Input data.
    id_columns (list): Identifier columns to scan (e.g. Protein, Gene).
    patterns (list): Substring patterns to match. Defaults to
                     ``DEFAULT_PATTERNS``.
    description_column (str): Optional column with protein headers/descriptions
                              to scan in addition to id_columns. Ignored if not
                              present.

    Returns:
    tuple: (clean_df, removed_df) with the original index preserved.
    """
    if patterns is None:
        patterns = DEFAULT_PATTERNS

    columns_to_scan = [c for c in id_columns if c in df.columns]
    if description_column and description_column in df.columns:
        columns_to_scan.append(description_column)

    # Build a boolean mask of rows matching any pattern in any scanned column.
    mask = pd.Series(False, index=df.index)
    for col in columns_to_scan:
        col_str = df[col].astype(str)
        for pattern in patterns:
            mask = mask | col_str.str.contains(pattern, case=False, regex=False)

    removed_df = df[mask].copy()
    clean_df = df[~mask].copy()

    return clean_df, removed_df


def main():
    parser = argparse.ArgumentParser(
        description="Remove cRAP / contaminant proteins from an expression matrix."
    )
    parser.add_argument(
        "--input", required=True, help="Expression matrix (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=["Protein", "Gene"],
        help="Identifier columns to scan (default: Protein Gene)",
    )
    parser.add_argument(
        "--description_column",
        default="Description",
        help="Optional description/header column to scan (default: Description)",
    )
    parser.add_argument(
        "--patterns",
        nargs="+",
        default=None,
        help="Override the default contaminant patterns",
    )
    parser.add_argument("--output", required=True, help="Output CSV for cleaned data")
    parser.add_argument(
        "--removed_output",
        default=None,
        help="Optional CSV to write the removed contaminant rows",
    )

    args = parser.parse_args()

    try:
        print(f"Loading data from: {args.input}")
        df = load_data(args.input)
        print(f"Loaded {len(df)} rows")

        clean_df, removed_df = filter_crap(
            df,
            id_columns=args.id_columns,
            patterns=args.patterns,
            description_column=args.description_column,
        )

        print(f"Removed {len(removed_df)} contaminant rows")
        print(f"Kept {len(clean_df)} clean rows")

        clean_df.to_csv(args.output, index=False)
        print(f"Cleaned data written to: {args.output}")

        if args.removed_output:
            removed_df.to_csv(args.removed_output, index=False)
            print(f"Removed rows written to: {args.removed_output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
