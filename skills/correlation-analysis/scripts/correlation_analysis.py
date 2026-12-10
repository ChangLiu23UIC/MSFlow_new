#!/usr/bin/env python3
"""
Correlation analysis for proteomics data.

This script calculates correlation matrices between samples and
generates correlation heatmaps for quality control and analysis.
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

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


def calculate_sample_correlation(df, id_columns=None, method="pearson"):
    """
    Calculates the correlation matrix between samples in the dataframe.

    Parameters:
    df (pd.DataFrame): The input dataframe containing proteomics data.
    id_columns (list): List of column names that are NOT samples.
                      If None, will auto-detect identifier columns.
    method (str): Correlation method ('pearson', 'kendall', or 'spearman').

    Returns:
    pd.DataFrame: A correlation matrix where both rows and columns are the sample names.
    """
    # Auto-detect identifier columns if not provided
    if id_columns is None:
        id_columns = detect_identifier_columns(df)

    # Isolate just the sample columns
    sample_cols = df.columns.drop(id_columns)

    # Calculate the correlation matrix
    # Pandas .corr() automatically computes pairwise correlation of columns
    corr_matrix = df[sample_cols].corr(method=method)

    return corr_matrix


def create_correlation_heatmap(
    corr_matrix,
    output_file,
    title="Sample Correlation Heatmap",
    cmap="RdBu_r",
    annot=True,
    figsize=(10, 8),
):
    """
    Create a heatmap visualization of the correlation matrix.

    Parameters:
    corr_matrix (pd.DataFrame): Correlation matrix
    output_file (str): Path for output plot
    title (str): Plot title
    cmap (str): Colormap for heatmap
    annot (bool): Whether to annotate cells with correlation values
    figsize (tuple): Figure size (width, height)
    """
    plt.figure(figsize=figsize)

    # Create heatmap
    sns.heatmap(
        corr_matrix,
        annot=annot,
        cmap=cmap,
        center=0,
        square=True,
        linewidths=0.5,
        cbar_kws={"shrink": 0.8},
    )

    # Customize plot
    plt.title(title, fontsize=14, fontweight="bold")
    plt.xticks(rotation=45, ha="right")
    plt.yticks(rotation=0)

    # Adjust layout
    plt.tight_layout()

    # Save plot
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"Correlation heatmap saved to: {output_file}")


def create_correlation_clustermap(
    corr_matrix,
    output_file,
    title="Sample Correlation Clustermap",
    cmap="RdBu_r",
    figsize=(12, 10),
):
    """
    Create a clustered heatmap of the correlation matrix.

    Parameters:
    corr_matrix (pd.DataFrame): Correlation matrix
    output_file (str): Path for output plot
    title (str): Plot title
    cmap (str): Colormap for heatmap
    figsize (tuple): Figure size (width, height)
    """
    # Create clustermap
    g = sns.clustermap(
        corr_matrix,
        cmap=cmap,
        center=0,
        figsize=figsize,
        dendrogram_ratio=0.15,
        cbar_pos=(0.02, 0.8, 0.03, 0.18),
        linewidths=0.5,
    )

    # Add title
    g.fig.suptitle(title, fontsize=14, fontweight="bold", y=1.02)

    # Adjust layout
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha="right")
    plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0)

    # Save plot
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"Correlation clustermap saved to: {output_file}")


def calculate_correlation_statistics(corr_matrix):
    """
    Calculate summary statistics from correlation matrix.

    Parameters:
    corr_matrix (pd.DataFrame): Correlation matrix

    Returns:
    dict: Dictionary of correlation statistics
    """
    # Extract upper triangle (excluding diagonal)
    upper_triangle = corr_matrix.where(
        np.triu(np.ones(corr_matrix.shape), k=1).astype(bool)
    )

    # Flatten to array
    corr_values = upper_triangle.stack().values

    # Calculate statistics
    stats = {
        "num_samples": len(corr_matrix),
        "num_correlations": len(corr_values),
        "mean_correlation": np.nanmean(corr_values),
        "median_correlation": np.nanmedian(corr_values),
        "std_correlation": np.nanstd(corr_values),
        "min_correlation": np.nanmin(corr_values),
        "max_correlation": np.nanmax(corr_values),
        "q25_correlation": np.nanpercentile(corr_values, 25),
        "q75_correlation": np.nanpercentile(corr_values, 75),
    }

    return stats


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
        description="Correlation analysis for proteomics data"
    )

    # Required arguments
    parser.add_argument(
        "--input", required=True, help="Input data file (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--output_dir", required=True, help="Output directory for results"
    )

    # Optional arguments
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=None,
        help="Identifier columns (default: auto-detect)",
    )
    parser.add_argument(
        "--correlation_method",
        default="pearson",
        choices=["pearson", "spearman", "kendall"],
        help="Correlation method (default: pearson)",
    )
    parser.add_argument(
        "--create_heatmap", action="store_true", help="Create correlation heatmap"
    )
    parser.add_argument(
        "--create_clustermap",
        action="store_true",
        help="Create clustered correlation heatmap",
    )
    parser.add_argument(
        "--heatmap_annot",
        action="store_true",
        help="Annotate heatmap with correlation values",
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
        print(f"Found {len(sample_cols)} sample columns: {list(sample_cols)}")

        # Check for missing values
        missing_count = df[sample_cols].isna().sum().sum()
        if missing_count > 0:
            print(f"Warning: Data contains {missing_count} missing values")
            print("Correlation calculation will exclude pairwise missing values")

        # Calculate correlation matrix
        print(f"\nCalculating {args.correlation_method} correlation matrix...")
        corr_matrix = calculate_sample_correlation(
            df, id_columns=id_columns, method=args.correlation_method
        )

        # Generate output file names using flexible naming
        corr_matrix_file = get_output_filename(
            "correlation_matrix", args.input, args.output_dir
        )
        stats_file = get_output_filename(
            "correlation_stats", args.input, args.output_dir
        )

        # Save correlation matrix
        corr_matrix.to_csv(corr_matrix_file)
        print(f"Correlation matrix saved to: {corr_matrix_file}")

        # Calculate statistics
        stats = calculate_correlation_statistics(corr_matrix)
        print("\nCorrelation Statistics:")
        print(f"  Number of samples: {stats['num_samples']}")
        print(f"  Mean correlation: {stats['mean_correlation']:.3f}")
        print(f"  Median correlation: {stats['median_correlation']:.3f}")
        print(f"  Standard deviation: {stats['std_correlation']:.3f}")
        print(
            f"  Range: [{stats['min_correlation']:.3f}, {stats['max_correlation']:.3f}]"
        )
        print(
            f"  IQR: [{stats['q25_correlation']:.3f}, {stats['q75_correlation']:.3f}]"
        )

        # Save statistics
        with open(stats_file, "w") as f:
            f.write("Correlation Analysis Statistics\n")
            f.write("=" * 40 + "\n")
            for key, value in stats.items():
                if isinstance(value, float):
                    f.write(f"{key}: {value:.3f}\n")
                else:
                    f.write(f"{key}: {value}\n")
        print(f"Statistics saved to: {stats_file}")

        # Create visualizations
        if args.create_heatmap:
            heatmap_file = get_output_filename(
                "correlation_heatmap", args.input, args.output_dir
            )
            create_correlation_heatmap(
                corr_matrix,
                heatmap_file,
                title=f"{args.correlation_method.capitalize()} Correlation",
                annot=args.heatmap_annot,
            )

        if args.create_clustermap:
            clustermap_file = get_output_filename(
                "correlation_clustermap", args.input, args.output_dir
            )
            create_correlation_clustermap(
                corr_matrix,
                clustermap_file,
                title=f"{args.correlation_method.capitalize()} Correlation (Clustered)",
            )

        # Create correlation distribution plot
        dist_file = os.path.join(args.output_dir, "correlation_distribution.png")
        create_correlation_distribution(corr_matrix, dist_file)

        print("\nCorrelation analysis completed successfully!")
        print(f"All results saved to: {args.output_dir}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


def create_correlation_distribution(corr_matrix, output_file):
    """
    Create a distribution plot of correlation values.

    Parameters:
    corr_matrix (pd.DataFrame): Correlation matrix
    output_file (str): Path for output plot
    """
    # Extract upper triangle (excluding diagonal)
    upper_triangle = corr_matrix.where(
        np.triu(np.ones(corr_matrix.shape), k=1).astype(bool)
    )
    corr_values = upper_triangle.stack().values

    # Create plot
    plt.figure(figsize=(10, 6))

    # Histogram
    plt.hist(corr_values, bins=30, alpha=0.7, edgecolor="black", density=True)

    # Add density curve
    kde = stats.gaussian_kde(corr_values[~np.isnan(corr_values)])
    x_range = np.linspace(min(corr_values), max(corr_values), 100)
    plt.plot(x_range, kde(x_range), "r-", linewidth=2)

    # Add vertical line at mean
    mean_corr = np.nanmean(corr_values)
    plt.axvline(
        x=mean_corr,
        color="green",
        linestyle="--",
        linewidth=2,
        label=f"Mean = {mean_corr:.3f}",
    )

    # Customize plot
    plt.title("Distribution of Sample Correlations", fontsize=14, fontweight="bold")
    plt.xlabel("Correlation Coefficient")
    plt.ylabel("Density")
    plt.grid(True, alpha=0.3)
    plt.legend()

    # Save plot
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()

    print(f"Correlation distribution plot saved to: {output_file}")


if __name__ == "__main__":
    main()
