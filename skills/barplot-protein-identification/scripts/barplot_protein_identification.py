#!/usr/bin/env python3
"""
Bar plot for protein identification counts across samples.

This script creates publication-quality bar plots showing the number of
proteins identified in each sample, with scientific journal-level styling.
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import rcParams


# Set scientific journal style
def set_scientific_style():
    """Configure matplotlib for scientific publication quality."""
    rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 10,
            "axes.labelsize": 11,
            "axes.titlesize": 12,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 10,
            "figure.titlesize": 12,
            "figure.dpi": 300,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.1,
            "axes.linewidth": 0.8,
            "grid.linewidth": 0.5,
            "lines.linewidth": 1.5,
            "patch.linewidth": 0.8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.minor.width": 0.6,
            "ytick.minor.width": 0.6,
        }
    )


def plot_protein_identification_bar(
    df,
    id_columns=["Protein", "Gene"],
    output_file="protein_identification_barplot.png",
    title="Protein Identification Across Samples",
    color_palette="viridis",
    figsize=(10, 6),
):
    """
    Create a bar plot showing protein identification counts across samples.

    Parameters:
    df (pd.DataFrame): Input dataframe with protein identification data
    id_columns (list): Columns that are NOT samples (metadata columns)
    output_file (str): Path for output plot file
    title (str): Plot title
    color_palette (str): Matplotlib colormap name for bar colors
    figsize (tuple): Figure size (width, height) in inches

    Returns:
    dict: Statistics about protein identification
    """
    # Set scientific style
    set_scientific_style()

    # Identify sample columns
    sample_cols = [col for col in df.columns if col not in id_columns]

    if not sample_cols:
        raise ValueError(f"No sample columns found. ID columns: {id_columns}")

    print(f"Found {len(sample_cols)} sample columns: {sample_cols}")

    # Calculate protein identification counts
    # A protein is "identified" if it has a non-zero, non-NaN value
    identification_counts = {}
    identification_stats = {}

    for sample in sample_cols:
        # Count proteins with non-zero, non-NaN values
        identified = df[sample].notna() & (df[sample] != 0)
        count = identified.sum()
        identification_counts[sample] = count
        identification_stats[sample] = {
            "identified": count,
            "total": len(df),
            "percentage": (count / len(df)) * 100,
        }

    # Create dataframe for plotting
    plot_df = pd.DataFrame(
        {
            "Sample": list(identification_counts.keys()),
            "Proteins_Identified": list(identification_counts.values()),
        }
    )

    # Sort by count (optional, can be parameterized)
    plot_df = plot_df.sort_values("Proteins_Identified", ascending=False)

    # Create figure
    fig, ax = plt.subplots(figsize=figsize)

    # Get colors from colormap
    cmap = plt.cm.get_cmap(color_palette)
    colors = cmap(np.linspace(0.2, 0.8, len(plot_df)))

    # Create bar plot
    bars = ax.bar(
        plot_df["Sample"],
        plot_df["Proteins_Identified"],
        color=colors,
        edgecolor="black",
        linewidth=0.5,
    )

    # Add value labels on top of bars
    for bar in bars:
        height = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            height + max(plot_df["Proteins_Identified"]) * 0.01,
            f"{int(height)}",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    # Set labels and title
    ax.set_xlabel("Sample", fontweight="bold")
    ax.set_ylabel("Proteins Identified", fontweight="bold")
    ax.set_title(title, fontweight="bold", pad=15)

    # Rotate x-axis labels if many samples
    if len(plot_df) > 8:
        plt.xticks(rotation=45, ha="right")

    # Add grid for better readability
    ax.yaxis.grid(True, linestyle="--", alpha=0.7)
    ax.set_axisbelow(True)

    # Set y-axis to start at 0
    ax.set_ylim(bottom=0)

    # Add some padding to y-axis max
    y_max = plot_df["Proteins_Identified"].max()
    ax.set_ylim(top=y_max * 1.15)

    # Add summary statistics as text box
    total_identified = plot_df["Proteins_Identified"].sum()
    avg_identified = plot_df["Proteins_Identified"].mean()
    std_identified = plot_df["Proteins_Identified"].std()

    stats_text = (
        f"Total: {total_identified:,}\n"
        f"Average: {avg_identified:.0f} ± {std_identified:.0f}"
    )
    ax.text(
        0.02,
        0.98,
        stats_text,
        transform=ax.transAxes,
        fontsize=9,
        verticalalignment="top",
        bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.8),
    )

    # Adjust layout
    plt.tight_layout()

    # Save figure
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()

    print(f"Bar plot saved to: {output_file}")
    print(f"Plot dimensions: {figsize[0]} x {figsize[1]} inches")
    print(f"Color palette: {color_palette}")

    return identification_stats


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
            "Create publication-quality bar plots of protein identification counts"
        )
    )

    # Required arguments
    parser.add_argument(
        "--input", required=True, help="Input data file (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--output", required=True, help="Output plot file (PNG, PDF, SVG)"
    )

    # Optional arguments
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=["Protein", "Gene"],
        help="Identifier columns (default: Protein Gene)",
    )
    parser.add_argument(
        "--title", default="Protein Identification Across Samples", help="Plot title"
    )
    parser.add_argument(
        "--color_palette",
        default="viridis",
        help="Color palette for bars (viridis, plasma, summer, cool, etc.)",
    )
    parser.add_argument(
        "--figwidth",
        type=float,
        default=10,
        help="Figure width in inches (default: 10)",
    )
    parser.add_argument(
        "--figheight",
        type=float,
        default=6,
        help="Figure height in inches (default: 6)",
    )

    args = parser.parse_args()

    try:
        # Load data
        print(f"Loading data from: {args.input}")
        df = load_proteomics_data(args.input)
        print(f"Loaded {len(df)} proteins with {len(df.columns)} columns")

        # Check if ID columns exist
        missing_id_cols = [col for col in args.id_columns if col not in df.columns]
        if missing_id_cols:
            print(f"Warning: Some ID columns not found: {missing_id_cols}")
            print(f"Available columns: {list(df.columns)}")

        # Create plot
        print("\nCreating protein identification bar plot...")
        stats = plot_protein_identification_bar(
            df=df,
            id_columns=args.id_columns,
            output_file=args.output,
            title=args.title,
            color_palette=args.color_palette,
            figsize=(args.figwidth, args.figheight),
        )

        # Print statistics
        print("\nProtein Identification Statistics:")
        print("-" * 60)
        print(f"{'Sample':<20} {'Identified':>12} {'Total':>12} {'Percentage':>12}")
        print("-" * 60)

        for sample, sample_stats in stats.items():
            print(
                f"{sample:<20} {sample_stats['identified']:>12,} "
                f"{sample_stats['total']:>12,} {sample_stats['percentage']:>11.1f}%"
            )

        print("-" * 60)

        # Calculate overall statistics
        total_proteins = len(df)
        avg_identified = np.mean([s["identified"] for s in stats.values()])
        std_identified = np.std([s["identified"] for s in stats.values()])

        print("\nOverall Statistics:")
        print(f"  Total proteins in dataset: {total_proteins:,}")
        print(
            f"  Average identified per sample: "
            f"{avg_identified:.0f} ± {std_identified:.0f}"
        )
        print(
            f"  Range: {min([s['identified'] for s in stats.values()]):,} - "
            f"{max([s['identified'] for s in stats.values()]):,}"
        )

        print(f"\nPlot successfully created: {args.output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
