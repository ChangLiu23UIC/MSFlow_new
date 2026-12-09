#!/usr/bin/env python3
"""
Column detection utilities for proteomics data.

This module provides functions to automatically detect identifier columns
(gene/protein names) and sample columns in proteomics data files.
"""

import re
import sys

import pandas as pd


def detect_identifier_columns(
    df: pd.DataFrame,
    gene_patterns: list[str] | None = None,
    protein_patterns: list[str] | None = None,
) -> list[str]:
    """
    Automatically detect identifier columns based on common naming patterns.

    Parameters:
    df (pd.DataFrame): Input dataframe
    gene_patterns (list): List of regex patterns for gene columns
    protein_patterns (list): List of regex patterns for protein columns

    Returns:
    list: List of detected identifier column names
    """
    if gene_patterns is None:
        gene_patterns = [
            r"^gene$",
            r"^genes$",
            r"^gene.*name$",
            r"^gene.*id$",
            r"^gn$",
            r"^gene.*symbol$",
            r"^gene.*list$",
            r"^gene_name$",
            r"^gene_id$",
            r"^symbol$",
            r"^gene_symbol$",
            r"^gene.*accession$",
        ]

    if protein_patterns is None:
        protein_patterns = [
            r"^protein$",
            r"^proteins$",
            r"^protein.*name$",
            r"^protein.*id$",
            r"^accession$",
            r"^protein.*accession$",
            r"^uniprot$",
            r"^uniprot.*id$",
            r"^protein_id$",
            r"^protein_name$",
            r"^protein.*symbol$",
            r"^prot$",
        ]

    # Compile patterns (case-insensitive)
    gene_regexes = [re.compile(pattern, re.IGNORECASE) for pattern in gene_patterns]
    protein_regexes = [
        re.compile(pattern, re.IGNORECASE) for pattern in protein_patterns
    ]

    identifier_columns = []

    for col in df.columns:
        col_lower = str(col).lower().strip()

        # Check if column matches any gene pattern
        if any(regex.match(col_lower) for regex in gene_regexes):
            identifier_columns.append(col)
            continue

        # Check if column matches any protein pattern
        if any(regex.match(col_lower) for regex in protein_regexes):
            identifier_columns.append(col)
            continue

        # Additional heuristic: columns that are mostly strings (not numeric)
        # and have relatively few unique values compared to sample columns
        if df[col].dtype == "object" and len(df[col].unique()) < len(df) * 0.5:
            # This might be an identifier column
            identifier_columns.append(col)

    # Remove duplicates while preserving order
    seen = set()
    unique_columns = []
    for col in identifier_columns:
        if col not in seen:
            seen.add(col)
            unique_columns.append(col)

    return unique_columns


def detect_sample_columns(
    df: pd.DataFrame, identifier_columns: list[str] | None = None
) -> list[str]:
    """
    Detect sample columns by excluding identifier columns.

    Parameters:
    df (pd.DataFrame): Input dataframe
    identifier_columns (list): List of identifier columns to exclude

    Returns:
    list: List of sample column names
    """
    if identifier_columns is None:
        identifier_columns = detect_identifier_columns(df)

    # Get all columns that are not identifier columns
    sample_columns = [col for col in df.columns if col not in identifier_columns]

    # Further filter: sample columns should be numeric
    numeric_sample_columns = []
    for col in sample_columns:
        try:
            # Try to convert to numeric
            pd.to_numeric(df[col])
            numeric_sample_columns.append(col)
        except (ValueError, TypeError):
            # Column is not numeric, skip it
            continue

    return numeric_sample_columns


def detect_columns(df: pd.DataFrame) -> tuple[list[str], list[str]]:
    """
    Detect both identifier and sample columns.

    Parameters:
    df (pd.DataFrame): Input dataframe

    Returns:
    tuple: (identifier_columns, sample_columns)
    """
    identifier_columns = detect_identifier_columns(df)
    sample_columns = detect_sample_columns(df, identifier_columns)

    return identifier_columns, sample_columns


def validate_columns(
    df: pd.DataFrame, identifier_columns: list[str], sample_columns: list[str]
) -> bool:
    """
    Validate that detected columns make sense.

    Parameters:
    df (pd.DataFrame): Input dataframe
    identifier_columns (list): Detected identifier columns
    sample_columns (list): Detected sample columns

    Returns:
    bool: True if validation passes
    """
    # Check that we have at least one identifier column
    if not identifier_columns:
        print("Warning: No identifier columns detected")
        return False

    # Check that we have at least one sample column
    if not sample_columns:
        print("Warning: No sample columns detected")
        return False

    # Check that identifier columns are not numeric
    for col in identifier_columns:
        if col in df.columns:
            if pd.api.types.is_numeric_dtype(df[col]):
                print(f"Warning: Identifier column '{col}' appears to be numeric")

    # Check that sample columns are numeric
    non_numeric_samples = []
    for col in sample_columns:
        if col in df.columns:
            if not pd.api.types.is_numeric_dtype(df[col]):
                non_numeric_samples.append(col)

    if non_numeric_samples:
        print(f"Warning: Sample columns appear non-numeric: {non_numeric_samples}")

    return True


def get_column_info(df: pd.DataFrame) -> dict:
    """
    Get comprehensive column information.

    Parameters:
    df (pd.DataFrame): Input dataframe

    Returns:
    dict: Column information including detected types
    """
    identifier_columns, sample_columns = detect_columns(df)

    info = {
        "total_columns": len(df.columns),
        "identifier_columns": identifier_columns,
        "sample_columns": sample_columns,
        "other_columns": [
            col
            for col in df.columns
            if col not in identifier_columns and col not in sample_columns
        ],
        "identifier_count": len(identifier_columns),
        "sample_count": len(sample_columns),
        "identifier_dtypes": {col: str(df[col].dtype) for col in identifier_columns},
        "sample_dtypes": {col: str(df[col].dtype) for col in sample_columns},
    }

    return info


def print_column_report(df: pd.DataFrame):
    """
    Print a report of detected columns.

    Parameters:
    df (pd.DataFrame): Input dataframe
    """
    info = get_column_info(df)

    print("=" * 60)
    print("COLUMN DETECTION REPORT")
    print("=" * 60)
    print(f"Total columns: {info['total_columns']}")
    print(f"Identifier columns: {info['identifier_count']}")
    print(f"Sample columns: {info['sample_count']}")
    print(f"Other columns: {len(info['other_columns'])}")
    print()

    print("Identifier columns:")
    for col in info["identifier_columns"]:
        dtype = info["identifier_dtypes"].get(col, "unknown")
        unique_count = df[col].nunique() if col in df.columns else "N/A"
        print(f"  - {col} (dtype: {dtype}, unique values: {unique_count})")

    print()
    print("Sample columns:")
    for col in info["sample_columns"]:
        dtype = info["sample_dtypes"].get(col, "unknown")
        missing_count = df[col].isna().sum() if col in df.columns else "N/A"
        print(f"  - {col} (dtype: {dtype}, missing values: {missing_count})")

    if info["other_columns"]:
        print()
        print("Other columns (not identified as identifiers or samples):")
        for col in info["other_columns"]:
            dtype = str(df[col].dtype) if col in df.columns else "unknown"
            print(f"  - {col} (dtype: {dtype})")

    print("=" * 60)


if __name__ == "__main__":
    # Example usage
    if len(sys.argv) != 2:
        print("Usage: python column_detection.py <input_file>")
        sys.exit(1)

    input_file = sys.argv[1]

    # Load data
    file_ext = input_file.split(".")[-1].lower()
    if file_ext == "csv":
        df = pd.read_csv(input_file)
    elif file_ext in ["tsv", "txt"]:
        df = pd.read_csv(input_file, sep="\t")
    elif file_ext in ["xlsx", "xls"]:
        df = pd.read_excel(input_file)
    else:
        print(f"Unsupported file format: {file_ext}")
        sys.exit(1)

    print(f"Loaded {len(df)} rows, {len(df.columns)} columns from {input_file}")
    print()

    # Generate column report
    print_column_report(df)
