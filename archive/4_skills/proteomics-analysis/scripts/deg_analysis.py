#!/usr/bin/env python3
"""
Differential Expression (DEG) analysis for proteomics data.

This script performs statistical testing to identify differentially
expressed proteins between two groups of samples.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd
from _plot_helpers import plot_ma, plot_volcano
from column_detection import (
    detect_identifier_columns,
    print_column_report,
)
from file_utils import get_output_filename
from scipy import stats
from statsmodels.stats.multitest import multipletests


def deg_analysis(
    df,
    group1_samples,
    group2_samples,
    fc_threshold=1.0,
    padj_threshold=0.05,
    id_columns=None,
):
    """
    Perform differential expression analysis between two groups.

    Parameters:
    df (pd.DataFrame): Input dataframe with protein expression data
    group1_samples (list): Column names for group 1 (control/reference)
    group2_samples (list): Column names for group 2 (treatment/condition)
    fc_threshold (float): Log2 fold change threshold for significance
    padj_threshold (float): Adjusted p-value threshold for significance
    id_columns (list): Identifier columns to include in results

    Returns:
    pd.DataFrame: Results with statistics for each protein
    """
    # Extract expression data for each group
    group1_expr = df[group1_samples]
    group2_expr = df[group2_samples]

    # Calculate group means
    mean1 = group1_expr.mean(axis=1)
    mean2 = group2_expr.mean(axis=1)

    # Calculate log2 fold change with pseudocount to avoid division by zero
    pseudocount = 1e-9
    log2fc = np.log2((mean2 + pseudocount) / (mean1 + pseudocount))

    # Perform t-test (Welch's t-test, unequal variance)
    _, p_values = stats.ttest_ind(
        group2_expr.values, group1_expr.values, axis=1, equal_var=False
    )

    # Adjust p-values for multiple testing (FDR Benjamini-Hochberg)
    _, padj, _, _ = multipletests(np.nan_to_num(p_values, nan=1.0), method="fdr_bh")

    # Determine identifier columns to include in results
    if id_columns is None:
        # Try to auto-detect or use defaults
        try:
            id_columns = detect_identifier_columns(df)
        except Exception:
            id_columns = ["Protein", "Gene"]

    # Create results dataframe with identifier columns
    results_data = {}

    # Add identifier columns if they exist in the dataframe
    for col in id_columns:
        if col in df.columns:
            results_data[col] = df[col]
        else:
            print(f"Warning: Identifier column '{col}' not found in dataframe")

    # Add analysis results
    results_data.update(
        {
            "log2FC": log2fc,
            "pvalue": p_values,
            "padj": padj,
            "significant": (padj < padj_threshold) & (np.abs(log2fc) > fc_threshold),
            "direction": np.where(log2fc > 0, "Up", "Down"),
            "mean_group1": mean1,
            "mean_group2": mean2,
        }
    )

    results = pd.DataFrame(results_data)

    return results.sort_values("padj")


def generate_deg_summary(results, fc_threshold=1.0, padj_threshold=0.05):
    """
    Generate summary statistics for DEG analysis.

    Parameters:
    results (pd.DataFrame): DEG analysis results
    fc_threshold (float): Fold change threshold
    padj_threshold (float): Adjusted p-value threshold

    Returns:
    dict: Summary statistics
    """
    # Count significant proteins
    up_sig = results[
        (results["padj"] < padj_threshold) & (results["log2FC"] > fc_threshold)
    ]
    down_sig = results[
        (results["padj"] < padj_threshold) & (results["log2FC"] < -fc_threshold)
    ]
    not_sig = results[
        ~(
            (results["padj"] < padj_threshold)
            & (np.abs(results["log2FC"]) > fc_threshold)
        )
    ]

    # Calculate statistics
    summary = {
        "total_proteins": len(results),
        "significant_proteins": len(up_sig) + len(down_sig),
        "up_regulated": len(up_sig),
        "down_regulated": len(down_sig),
        "not_significant": len(not_sig),
        "fc_threshold": fc_threshold,
        "padj_threshold": padj_threshold,
        "mean_log2fc_all": results["log2FC"].mean(),
        "median_log2fc_all": results["log2FC"].median(),
        "mean_log2fc_up": up_sig["log2FC"].mean() if len(up_sig) > 0 else np.nan,
        "mean_log2fc_down": down_sig["log2FC"].mean() if len(down_sig) > 0 else np.nan,
        "min_padj": results["padj"].min(),
        "max_log2fc": results["log2FC"].max(),
        "min_log2fc": results["log2FC"].min(),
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


def main():
    parser = argparse.ArgumentParser(
        description="Differential Expression (DEG) analysis for proteomics data"
    )

    # Required arguments
    parser.add_argument(
        "--input", required=True, help="Input data file (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--output_dir", required=True, help="Output directory for results"
    )

    # Group specification
    parser.add_argument(
        "--group1_samples",
        nargs="+",
        required=True,
        help="Column names for group 1 (control/reference)",
    )
    parser.add_argument(
        "--group2_samples",
        nargs="+",
        required=True,
        help="Column names for group 2 (treatment/condition)",
    )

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
        "--fc_threshold",
        type=float,
        default=1.0,
        help="Log2 fold change threshold for significance (default: 1.0)",
    )
    parser.add_argument(
        "--padj_threshold",
        type=float,
        default=0.05,
        help="Adjusted p-value threshold for significance (default: 0.05)",
    )
    parser.add_argument(
        "--create_volcano", action="store_true", help="Create volcano plot"
    )
    parser.add_argument("--create_ma_plot", action="store_true", help="Create MA plot")

    args = parser.parse_args()

    try:
        # Create output directory
        os.makedirs(args.output_dir, exist_ok=True)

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

        # Validate group columns
        all_samples = args.group1_samples + args.group2_samples
        missing_samples = [col for col in all_samples if col not in df.columns]
        if missing_samples:
            print(f"Error: Some sample columns not found: {missing_samples}")
            print(f"Available columns: {list(df.columns)}")
            sys.exit(1)

        print(f"\nGroup 1 samples ({len(args.group1_samples)}): {args.group1_samples}")
        print(f"Group 2 samples ({len(args.group2_samples)}): {args.group2_samples}")

        # Check for missing values
        missing_count = df[all_samples].isna().sum().sum()
        if missing_count > 0:
            print(f"Warning: Data contains {missing_count} missing values")
            print("Consider imputation before DEG analysis")

        # Perform DEG analysis
        print("\nPerforming DEG analysis...")
        print(f"  Fold change threshold: {args.fc_threshold}")
        print(f"  Adjusted p-value threshold: {args.padj_threshold}")

        results = deg_analysis(
            df,
            args.group1_samples,
            args.group2_samples,
            fc_threshold=args.fc_threshold,
            padj_threshold=args.padj_threshold,
            id_columns=id_columns,
        )

        # Generate output file names using flexible naming
        results_file = get_output_filename("deg_results", args.input, args.output_dir)
        summary_file = get_output_filename("deg_summary", args.input, args.output_dir)
        sig_file = get_output_filename(
            "significant_proteins", args.input, args.output_dir
        )

        # Save results
        results.to_csv(results_file, index=False)
        print(f"DEG results saved to: {results_file}")

        # Generate summary
        summary = generate_deg_summary(results, args.fc_threshold, args.padj_threshold)
        print("\nDEG Analysis Summary:")
        print(f"  Total proteins analyzed: {summary['total_proteins']}")
        print(f"  Significant proteins: {summary['significant_proteins']}")
        print(f"    - Up-regulated: {summary['up_regulated']}")
        print(f"    - Down-regulated: {summary['down_regulated']}")
        print(f"    - Not significant: {summary['not_significant']}")
        print(f"  Minimum adjusted p-value: {summary['min_padj']:.2e}")
        lo = summary["min_log2fc"]
        hi = summary["max_log2fc"]
        print(f"  Log2FC range: [{lo:.2f}, {hi:.2f}]")

        # Save summary
        with open(summary_file, "w") as f:
            f.write("Differential Expression Analysis Summary\n")
            f.write("=" * 50 + "\n")
            for key, value in summary.items():
                if isinstance(value, float):
                    f.write(f"{key}: {value:.4f}\n")
                else:
                    f.write(f"{key}: {value}\n")
        print(f"Summary saved to: {summary_file}")

        # Save significant proteins separately
        sig_results = results[results["significant"]]
        if len(sig_results) > 0:
            sig_results.to_csv(sig_file, index=False)
            print(f"Significant proteins saved to: {sig_file}")

        # Create visualizations
        if args.create_volcano:
            volcano_file = get_output_filename(
                "volcano_plot", args.input, args.output_dir
            )
            plot_volcano(
                results,
                volcano_file,
                fc_threshold=args.fc_threshold,
                padj_threshold=args.padj_threshold,
                title="DEG Analysis: Volcano Plot",
            )

        if args.create_ma_plot:
            ma_file = get_output_filename("ma_plot", args.input, args.output_dir)
            plot_ma(
                results,
                ma_file,
                fc_threshold=args.fc_threshold,
                padj_threshold=args.padj_threshold,
                title="DEG Analysis: MA Plot",
            )

        print("\nDEG analysis completed successfully!")
        print(f"All results saved to: {args.output_dir}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
