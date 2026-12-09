#!/usr/bin/env python3
"""
Sample correlation heatmap for proteomics data.

This script computes a pairwise sample-by-sample correlation matrix across
proteins and renders a publication-quality heatmap (optionally with
hierarchical clustering). The correlation matrix is also written to CSV.
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def load_data(path):
    """
    Load tabular data from a file.

    Parameters:
    path (str): Path to input file (.csv, .tsv, .txt, .xlsx, .xls)

    Returns:
    pd.DataFrame: Loaded dataframe
    """
    file_ext = os.path.splitext(path)[1].lower()

    if file_ext == ".csv":
        df = pd.read_csv(path)
    elif file_ext in (".tsv", ".txt"):
        df = pd.read_csv(path, sep="\t")
    elif file_ext in (".xlsx", ".xls"):
        df = pd.read_excel(path)
    else:
        raise ValueError(f"Unsupported file format: {file_ext}")

    return df


def compute_correlation(df, id_columns=["Protein", "Gene"], method="pearson"):
    """
    Compute a sample-by-sample correlation matrix across proteins.

    Parameters:
    df (pd.DataFrame): Input dataframe with identifier and sample columns
    id_columns (list): Columns that are NOT samples (metadata columns)
    method (str): Correlation method ("pearson", "spearman", "kendall")

    Returns:
    pd.DataFrame: Square sample-by-sample correlation DataFrame
    """
    if method not in ("pearson", "spearman", "kendall"):
        raise ValueError(f"Unsupported correlation method: {method}")

    sample_cols = [col for col in df.columns if col not in id_columns]

    if not sample_cols:
        raise ValueError(f"No sample columns found. ID columns: {id_columns}")

    # Restrict to sample columns and coerce to numeric
    samples = df[sample_cols].apply(pd.to_numeric, errors="coerce")

    # Correlate columns (samples) against each other across proteins (rows)
    corr_df = samples.corr(method=method)

    return corr_df


def plot_correlation_heatmap(
    corr_df,
    output_file="correlation_heatmap.png",
    title="Sample Correlation Heatmap",
    cmap="viridis",
    annot=False,
    cluster=False,
):
    """
    Draw and save a correlation heatmap.

    Parameters:
    corr_df (pd.DataFrame): Square correlation matrix
    output_file (str): Path for output figure (PNG, PDF, SVG)
    title (str): Plot title
    cmap (str): Matplotlib/seaborn colormap name
    annot (bool): Annotate cells with correlation values
    cluster (bool): Use hierarchical clustering (sns.clustermap)

    Returns:
    Path to the written figure file.
    """
    if cluster:
        grid = sns.clustermap(
            corr_df,
            cmap=cmap,
            annot=annot,
            fmt=".2f",
            linewidths=0.5,
            figsize=(10, 8),
        )
        grid.fig.suptitle(title)
        grid.savefig(output_file, dpi=300)
        plt.close(grid.fig)
    else:
        fig, ax = plt.subplots(figsize=(10, 8))
        sns.heatmap(
            corr_df,
            cmap=cmap,
            annot=annot,
            fmt=".2f",
            linewidths=0.5,
            square=True,
            cbar_kws={"label": "Correlation"},
            ax=ax,
        )
        ax.set_title(title, fontweight="bold", pad=15)
        plt.xticks(rotation=45, ha="right")
        plt.yticks(rotation=0)
        fig.tight_layout()
        fig.savefig(output_file, dpi=300, bbox_inches="tight")
        plt.close(fig)

    return output_file


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compute a sample-by-sample correlation matrix and render a heatmap"
        )
    )

    parser.add_argument(
        "--input", required=True, help="Input data file (CSV/TSV/TXT/Excel)"
    )
    parser.add_argument(
        "--output", required=True, help="Output plot file (PNG, PDF, SVG)"
    )
    parser.add_argument(
        "--method",
        choices=["pearson", "spearman", "kendall"],
        default="pearson",
        help="Correlation method (default: pearson)",
    )
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=["Protein", "Gene"],
        help="Identifier columns (default: Protein Gene)",
    )
    parser.add_argument(
        "--title",
        default="Sample Correlation Heatmap",
        help="Plot title",
    )
    parser.add_argument(
        "--cmap",
        default="viridis",
        help="Color palette (viridis, coolwarm, plasma, etc.)",
    )
    parser.add_argument(
        "--annot",
        action="store_true",
        help="Annotate cells with correlation values",
    )
    parser.add_argument(
        "--cluster",
        action="store_true",
        help="Apply hierarchical clustering (clustermap)",
    )

    args = parser.parse_args()

    try:
        print(f"Loading data from: {args.input}")
        df = load_data(args.input)
        print(f"Loaded {len(df)} rows with {len(df.columns)} columns")

        missing_id_cols = [c for c in args.id_columns if c not in df.columns]
        if missing_id_cols:
            print(f"Warning: Some ID columns not found: {missing_id_cols}")
            print(f"Available columns: {list(df.columns)}")

        print(f"\nComputing {args.method} correlation matrix...")
        corr_df = compute_correlation(
            df=df,
            id_columns=args.id_columns,
            method=args.method,
        )
        print(f"Correlation matrix shape: {corr_df.shape}")

        # Write the correlation matrix CSV next to the plot
        output_stem = os.path.splitext(args.output)[0]
        matrix_csv = f"{output_stem}_correlation_matrix.csv"
        corr_df.to_csv(matrix_csv)
        print(f"Correlation matrix saved to: {matrix_csv}")

        print("\nCreating correlation heatmap...")
        plot_correlation_heatmap(
            corr_df=corr_df,
            output_file=args.output,
            title=args.title,
            cmap=args.cmap,
            annot=args.annot,
            cluster=args.cluster,
        )
        print(f"Heatmap saved to: {args.output}")

        # Short summary: mean off-diagonal correlation
        n_samples = corr_df.shape[0]
        values = [
            corr_df.iloc[i, j]
            for i in range(n_samples)
            for j in range(n_samples)
            if i != j
        ]
        mean_corr = sum(values) / len(values) if values else float("nan")

        print("\nSummary:")
        print(f"  Samples: {n_samples}")
        print(f"  Method: {args.method}")
        print(f"  Mean off-diagonal correlation: {mean_corr:.3f}")
        print(f"\nDone. Plot: {args.output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
