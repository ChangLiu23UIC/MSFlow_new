#!/usr/bin/env python3
"""
Comprehensive statistical testing for proteomics data.

This script performs automatic statistical testing (t-test, ANOVA, or
non-parametric equivalents) with assumption checking for normality
and equal variance.
"""

import argparse
import json
import os
import sys
import warnings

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
from file_utils import get_output_filename  # noqa: E402
from scipy import stats  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

# Suppress scipy warnings that happen when an array has zero variance
warnings.filterwarnings("ignore", category=stats.ConstantInputWarning)
warnings.filterwarnings("ignore", category=UserWarning)


def calculate_statistics(df, group_dict, id_columns=None):
    """
    Performs t-tests or ANOVA (or their non-parametric equivalents) row-by-row,
    checking for normality and equal variance first.

    Parameters:
    df (pd.DataFrame): The normalized dataframe.
    group_dict (dict): Dictionary mapping group names to lists of sample columns.
                       e.g., {'WT': ['S1', 'S2', 'S3'], 'KO': ['S4', 'S5', 'S6']}
    id_columns (list): Columns to keep in the final output (metadata).
                       If None, will auto-detect identifier columns.

    Returns:
    pd.DataFrame: A dataframe with ID columns, the p-value, and the test used.
    """
    # Auto-detect identifier columns if not provided
    if id_columns is None:
        id_columns = detect_identifier_columns(df)

    def test_row(row):
        # 1. Extract and clean data for each group
        groups_data = []
        for cols in group_dict.values():
            # Extract values, drop NaNs (just in case), convert to float
            data = row[cols].dropna().values.astype(float)
            groups_data.append(data)

        # Ensure we have at least 2 data points per group to do any math
        if any(len(g) < 2 for g in groups_data):
            return pd.Series({"p_value": np.nan, "test_used": "Not enough data"})

        num_groups = len(groups_data)

        # 2. Assumption Checks
        # Check Normality (Shapiro-Wilk requires at least n=3)
        is_normal = True
        for g in groups_data:
            if len(g) >= 3:
                if np.var(g) == 0:  # Shapiro fails if all values are identical
                    is_normal = False
                    break
                _, p_shapiro = stats.shapiro(g)
                if p_shapiro < 0.05:  # Not normally distributed
                    is_normal = False
                    break
            else:
                # If n<3, we can't reliably test normality.
                # Playing it safe and defaulting to non-parametric.
                is_normal = False

        # Check Equal Variance (Levene's test)
        equal_var = True
        if is_normal:
            try:
                _, p_levene = stats.levene(*groups_data)
                if p_levene < 0.05:  # Variances are significantly different
                    equal_var = False
            except Exception:
                equal_var = False

        # 3. Choose and execute the right test
        if num_groups == 2:
            if is_normal and equal_var:
                try:
                    _, p_val = stats.ttest_ind(
                        groups_data[0], groups_data[1], equal_var=True
                    )
                    test_name = "Student t-test"
                except Exception:
                    p_val = np.nan
                    test_name = "Student t-test (failed)"
            elif is_normal and not equal_var:
                try:
                    _, p_val = stats.ttest_ind(
                        groups_data[0], groups_data[1], equal_var=False
                    )
                    test_name = "Welch t-test"
                except Exception:
                    p_val = np.nan
                    test_name = "Welch t-test (failed)"
            else:
                try:
                    _, p_val = stats.mannwhitneyu(
                        groups_data[0], groups_data[1], alternative="two-sided"
                    )
                    test_name = "Mann-Whitney U"
                except Exception:
                    # If Mann-Whitney fails (e.g., all values identical), return NaN
                    p_val = np.nan
                    test_name = "Mann-Whitney U (failed)"

        elif num_groups > 2:
            if is_normal and equal_var:
                try:
                    _, p_val = stats.f_oneway(*groups_data)
                    test_name = "One-way ANOVA"
                except Exception:
                    p_val = np.nan
                    test_name = "One-way ANOVA (failed)"
            else:
                try:
                    _, p_val = stats.kruskal(*groups_data)
                    test_name = "Kruskal-Wallis"
                except Exception:
                    # If Kruskal-Wallis fails (e.g., all values identical), return NaN
                    p_val = np.nan
                    test_name = "Kruskal-Wallis (failed)"
        else:
            return pd.Series({"p_value": np.nan, "test_used": "Invalid groups"})

        return pd.Series({"p_value": p_val, "test_used": test_name})

    # Apply the logic row-by-row
    results = df.apply(test_row, axis=1)

    # Merge the results back with the identifier columns
    df_results = pd.concat([df[id_columns], results], axis=1)

    return df_results


def apply_multiple_testing_correction(results, method="fdr_bh"):
    """
    Apply multiple testing correction to p-values.

    Parameters:
    results (pd.DataFrame): Results dataframe with p_value column
    method (str): Correction method ('fdr_bh', 'bonferroni', 'holm', etc.)

    Returns:
    pd.DataFrame: Results with added p_adjusted column
    """
    # Extract valid p-values
    valid_mask = results["p_value"].notna()
    valid_pvals = results.loc[valid_mask, "p_value"].values

    if len(valid_pvals) == 0:
        results["p_adjusted"] = np.nan
        return results

    # Apply correction
    _, pvals_corrected, _, _ = multipletests(valid_pvals, method=method)

    # Add adjusted p-values to results
    results["p_adjusted"] = np.nan
    results.loc[valid_mask, "p_adjusted"] = pvals_corrected

    return results


def calculate_group_statistics(df, group_dict, id_columns=None):
    """
    Calculate descriptive statistics for each group.

    Parameters:
    df (pd.DataFrame): Input dataframe
    group_dict (dict): Dictionary mapping group names to sample columns
    id_columns (list): Identifier columns. If None, will auto-detect.

    Returns:
    pd.DataFrame: Statistics for each protein and group
    """
    # Auto-detect identifier columns if not provided
    if id_columns is None:
        id_columns = detect_identifier_columns(df)

    stats_list = []

    for idx, row in df.iterrows():
        # Create protein stats dictionary with identifier columns
        protein_stats = {}
        for id_col in id_columns:
            if id_col in row:
                protein_stats[id_col] = row[id_col]
            else:
                protein_stats[id_col] = None

        for group_name, sample_cols in group_dict.items():
            # Extract group data
            group_data = row[sample_cols].dropna().values.astype(float)

            if len(group_data) > 0:
                protein_stats[f"{group_name}_mean"] = np.mean(group_data)
                protein_stats[f"{group_name}_median"] = np.median(group_data)
                protein_stats[f"{group_name}_std"] = np.std(group_data)
                protein_stats[f"{group_name}_cv"] = (
                    np.std(group_data) / np.mean(group_data)
                    if np.mean(group_data) != 0
                    else np.nan
                )
                protein_stats[f"{group_name}_n"] = len(group_data)
            else:
                protein_stats[f"{group_name}_mean"] = np.nan
                protein_stats[f"{group_name}_median"] = np.nan
                protein_stats[f"{group_name}_std"] = np.nan
                protein_stats[f"{group_name}_cv"] = np.nan
                protein_stats[f"{group_name}_n"] = 0

        stats_list.append(protein_stats)

    return pd.DataFrame(stats_list)


def create_test_summary(results):
    """
    Create summary of statistical tests used.

    Parameters:
    results (pd.DataFrame): Results dataframe with test_used column

    Returns:
    dict: Summary statistics
    """
    # Count tests used
    test_counts = results["test_used"].value_counts().to_dict()

    # Calculate p-value statistics
    valid_pvals = results["p_value"].dropna()
    valid_padj = results["p_adjusted"].dropna()

    summary = {
        "total_proteins": len(results),
        "proteins_with_valid_test": len(valid_pvals),
        "test_distribution": test_counts,
        "p_value_mean": valid_pvals.mean() if len(valid_pvals) > 0 else np.nan,
        "p_value_median": valid_pvals.median() if len(valid_pvals) > 0 else np.nan,
        "p_adjusted_mean": valid_padj.mean() if len(valid_padj) > 0 else np.nan,
        "p_adjusted_median": valid_padj.median() if len(valid_padj) > 0 else np.nan,
        "significant_0_05": (valid_padj < 0.05).sum() if len(valid_padj) > 0 else 0,
        "significant_0_01": (valid_padj < 0.01).sum() if len(valid_padj) > 0 else 0,
        "significant_0_001": (valid_padj < 0.001).sum() if len(valid_padj) > 0 else 0,
    }

    return summary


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


def parse_group_dict(group_dict_str):
    """
    Parse group dictionary from string.

    Parameters:
    group_dict_str (str): JSON string or file path containing group dictionary

    Returns:
    dict: Parsed group dictionary
    """
    # Check if it's a JSON string
    if group_dict_str.startswith("{"):
        try:
            return json.loads(group_dict_str)
        except json.JSONDecodeError:
            raise ValueError("Invalid JSON string for group dictionary")

    # Check if it's a file path
    if os.path.exists(group_dict_str):
        with open(group_dict_str) as f:
            return json.load(f)

    raise ValueError(f"Group dictionary not found: {group_dict_str}")


def main():
    parser = argparse.ArgumentParser(
        description="Comprehensive statistical testing for proteomics data"
    )

    # Required arguments
    parser.add_argument(
        "--input", required=True, help="Input data file (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--output_dir", required=True, help="Output directory for results"
    )
    parser.add_argument(
        "--group_dict",
        required=True,
        help="Group dictionary as JSON string or path to JSON file",
    )

    # Optional arguments
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=None,
        help="Identifier columns (default: auto-detect)",
    )
    parser.add_argument(
        "--correction_method",
        default="fdr_bh",
        choices=["fdr_bh", "bonferroni", "holm", "fdr_by", "none"],
        help="Multiple testing correction method (default: fdr_bh)",
    )
    parser.add_argument(
        "--calculate_group_stats",
        action="store_true",
        help="Calculate descriptive statistics for each group",
    )
    parser.add_argument(
        "--show_column_report",
        action="store_true",
        help="Show detailed column detection report",
    )

    args = parser.parse_args()

    try:
        # Create output directory
        os.makedirs(args.output_dir, exist_ok=True)

        # Parse group dictionary
        group_dict = parse_group_dict(args.group_dict)
        print(f"Group dictionary loaded: {list(group_dict.keys())}")
        for group_name, samples in group_dict.items():
            print(f"  {group_name}: {len(samples)} samples")

        # Load data
        print(f"\nLoading data from: {args.input}")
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

        # Validate group columns
        all_samples = []
        for samples in group_dict.values():
            all_samples.extend(samples)

        missing_samples = [col for col in all_samples if col not in df.columns]
        if missing_samples:
            print(f"Error: Some sample columns not found: {missing_samples[:10]}")
            if len(missing_samples) > 10:
                print(f"  ... and {len(missing_samples) - 10} more")
            sys.exit(1)

        # Perform statistical testing
        print("\nPerforming statistical testing with assumption checking...")
        results = calculate_statistics(df, group_dict, id_columns=args.id_columns)

        # Apply multiple testing correction
        if args.correction_method != "none":
            print(f"Applying {args.correction_method} multiple testing correction...")
            results = apply_multiple_testing_correction(
                results, method=args.correction_method
            )

        # Generate output file names using flexible naming
        results_file = get_output_filename(
            "statistical_test_results", args.input, args.output_dir
        )
        summary_file = get_output_filename(
            "testing_summary", args.input, args.output_dir
        )
        dict_file = get_output_filename("group_dictionary", args.input, args.output_dir)

        # Save results
        results.to_csv(results_file, index=False)
        print(f"Statistical test results saved to: {results_file}")

        # Calculate group statistics if requested
        if args.calculate_group_stats:
            print("\nCalculating group statistics...")
            group_stats = calculate_group_statistics(
                df, group_dict, id_columns=id_columns
            )
            stats_file = get_output_filename(
                "group_statistics", args.input, args.output_dir
            )
            group_stats.to_csv(stats_file, index=False)
            print(f"Group statistics saved to: {stats_file}")

        # Generate summary
        summary = create_test_summary(results)
        print("\nStatistical Testing Summary:")
        print(f"  Total proteins: {summary['total_proteins']}")
        print(f"  Proteins with valid test: {summary['proteins_with_valid_test']}")
        print(f"  Significant proteins (p_adj < 0.05): {summary['significant_0_05']}")
        print(f"  Significant proteins (p_adj < 0.01): {summary['significant_0_01']}")
        print(f"  Significant proteins (p_adj < 0.001): {summary['significant_0_001']}")

        print("\nTest distribution:")
        for test, count in summary["test_distribution"].items():
            print(f"  {test}: {count}")

        # Save summary
        with open(summary_file, "w") as f:
            json.dump(summary, f, indent=2, default=str)
        print(f"\nTesting summary saved to: {summary_file}")

        # Save group dictionary for reference
        with open(dict_file, "w") as f:
            json.dump(group_dict, f, indent=2)
        print(f"Group dictionary saved to: {dict_file}")

        print("\nStatistical testing completed successfully!")
        print(f"All results saved to: {args.output_dir}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
