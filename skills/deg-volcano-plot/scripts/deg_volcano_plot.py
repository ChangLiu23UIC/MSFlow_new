#!/usr/bin/env python3
"""
Volcano plot for differential expression (DEG) results.

This script creates publication-quality volcano plots showing statistical
significance (-log10 adjusted p-value) versus fold change (log2FC), with
significantly up- and down-regulated features color-coded and optional
highlighting/labeling of features of interest.
"""

import argparse
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import rcParams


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
        }
    )


def load_data(path):
    """
    Load tabular DEG data from a file.

    Parameters:
    path (str): Path to input file (CSV, TSV, TXT, Excel)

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


def safe_neg_log10(padj):
    """
    Compute -log10(padj) while guarding against zeros and non-positive values.

    Parameters:
    padj (array-like): Adjusted p-values

    Returns:
    np.ndarray: -log10 transformed values with zeros replaced by a small floor
    """
    padj = np.asarray(padj, dtype=float)
    finite_positive = padj[np.isfinite(padj) & (padj > 0)]
    if finite_positive.size > 0:
        floor = finite_positive.min() * 1e-3
    else:
        floor = 1e-300
    safe = np.where(np.isfinite(padj) & (padj > 0), padj, floor)
    safe = np.maximum(safe, floor)
    return -np.log10(safe)


def classify_points(df, logfc_col, padj_col, fc_threshold, padj_threshold):
    """
    Classify each row as Up, Down, or NS based on fold change and significance.

    Parameters:
    df (pd.DataFrame): Input dataframe
    logfc_col (str): Name of the log2 fold change column
    padj_col (str): Name of the adjusted p-value column
    fc_threshold (float): Absolute log2FC cutoff
    padj_threshold (float): Adjusted p-value cutoff

    Returns:
    pd.Series: Category ("Up", "Down", or "NS") per row
    """
    logfc = pd.to_numeric(df[logfc_col], errors="coerce")
    padj = pd.to_numeric(df[padj_col], errors="coerce")

    significant = padj <= padj_threshold
    up = significant & (logfc >= fc_threshold)
    down = significant & (logfc <= -fc_threshold)

    category = pd.Series("NS", index=df.index, dtype=object)
    category[up] = "Up"
    category[down] = "Down"
    return category


def plot_volcano(
    df,
    output_file,
    logfc_col="log2FoldChange",
    padj_col="padj",
    fc_threshold=1.0,
    padj_threshold=0.05,
    label_col=None,
    highlight=None,
    title="Volcano Plot",
):
    """
    Create a volcano plot of log2FC versus -log10(padj).

    Parameters:
    df (pd.DataFrame): Input DEG dataframe
    output_file (str): Path for output plot file (PNG, PDF, SVG)
    logfc_col (str): Name of the log2 fold change column
    padj_col (str): Name of the adjusted p-value column
    fc_threshold (float): Absolute log2FC cutoff
    padj_threshold (float): Adjusted p-value cutoff
    label_col (str): Optional column with feature names used for labeling
    highlight (list): Optional list of feature names to highlight and label
    title (str): Plot title

    Returns:
    dict: Counts of features in each category {"Up", "Down", "NS"}
    """
    set_scientific_style()

    # The differential test skills name these columns differently (log2FC, logFC, adj.P.Val).
    # When the named column is absent, take the first known name that is there.
    known = {
        logfc_col: ["log2FoldChange", "log2FC", "logFC", "log2_fold_change", "log2fc"],
        padj_col: ["padj", "adj_p_value", "adj.P.Val", "adj_pvalue", "padj_bh", "qvalue", "q_value", "FDR", "fdr"],
    }
    found = {c: c if c in df.columns else next((k for k in known[c] if k in df.columns), c) for c in known}
    logfc_col, padj_col = found[logfc_col], found[padj_col]
    for col in (logfc_col, padj_col):
        if col not in df.columns:
            raise ValueError(
                f"Column '{col}' not found. Available columns: {list(df.columns)}"
            )

    plot_df = df.copy()
    plot_df["_logfc"] = pd.to_numeric(plot_df[logfc_col], errors="coerce")
    plot_df["_neglog10padj"] = safe_neg_log10(
        pd.to_numeric(plot_df[padj_col], errors="coerce")
    )
    plot_df["_category"] = classify_points(
        plot_df, logfc_col, padj_col, fc_threshold, padj_threshold
    )

    # Drop rows where fold change could not be computed
    plot_df = plot_df[np.isfinite(plot_df["_logfc"])]

    colors = {"Up": "#d62728", "Down": "#1f77b4", "NS": "#bdbdbd"}

    fig, ax = plt.subplots(figsize=(10, 8))

    for category in ("NS", "Down", "Up"):
        subset = plot_df[plot_df["_category"] == category]
        if subset.empty:
            continue
        ax.scatter(
            subset["_logfc"],
            subset["_neglog10padj"],
            c=colors[category],
            s=25,
            alpha=0.7,
            edgecolors="none",
            label=f"{category} ({len(subset)})",
        )

    # Threshold guide lines
    ax.axvline(fc_threshold, color="black", linestyle="--", linewidth=0.8, alpha=0.6)
    ax.axvline(-fc_threshold, color="black", linestyle="--", linewidth=0.8, alpha=0.6)
    sig_line = safe_neg_log10(np.array([padj_threshold]))[0]
    ax.axhline(sig_line, color="black", linestyle="--", linewidth=0.8, alpha=0.6)

    # Optional highlighting of features of interest
    if highlight and label_col is not None and label_col in plot_df.columns:
        names = plot_df[label_col].astype(str)
        highlight_set = {str(h) for h in highlight}
        mask = names.isin(highlight_set)
        hl = plot_df[mask]
        if not hl.empty:
            ax.scatter(
                hl["_logfc"],
                hl["_neglog10padj"],
                c="#2ca02c",
                s=60,
                edgecolors="black",
                linewidth=0.6,
                label="Highlighted",
                zorder=5,
            )
            for _, row in hl.iterrows():
                ax.annotate(
                    str(row[label_col]),
                    (row["_logfc"], row["_neglog10padj"]),
                    textcoords="offset points",
                    xytext=(5, 5),
                    fontsize=8,
                    fontweight="bold",
                )

    ax.set_xlabel(f"{logfc_col} (log2 fold change)", fontweight="bold")
    ax.set_ylabel(f"-log10({padj_col})", fontweight="bold")
    ax.set_title(title, fontweight="bold", pad=15)
    ax.grid(True, linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)
    ax.legend(loc="best", frameon=True)

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    counts = plot_df["_category"].value_counts().to_dict()
    return {
        "Up": int(counts.get("Up", 0)),
        "Down": int(counts.get("Down", 0)),
        "NS": int(counts.get("NS", 0)),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Create a volcano plot from differential expression results"
    )
    parser.add_argument(
        "--deg_results",
        required=True,
        help="Input DEG results file (CSV/TSV/TXT/Excel)",
    )
    parser.add_argument(
        "--output", required=True, help="Output plot file (PNG, PDF, SVG)"
    )
    parser.add_argument(
        "--logfc_col",
        default="log2FoldChange",
        help="Log2 fold change column name (default: log2FoldChange)",
    )
    parser.add_argument(
        "--padj_col",
        default="padj",
        help="Adjusted p-value column name (default: padj)",
    )
    parser.add_argument(
        "--fc_threshold",
        type=float,
        default=1.0,
        help="Absolute log2FC cutoff (default: 1.0)",
    )
    parser.add_argument(
        "--padj_threshold",
        type=float,
        default=0.05,
        help="Adjusted p-value cutoff (default: 0.05)",
    )
    parser.add_argument(
        "--label_col",
        default=None,
        help="Optional column with feature names for labeling (e.g. Gene)",
    )
    parser.add_argument(
        "--highlight",
        default=None,
        help="Optional comma-separated feature names to highlight and label",
    )
    parser.add_argument("--title", default="Volcano Plot", help="Plot title")

    args = parser.parse_args()

    try:
        print(f"Loading data from: {args.deg_results}")
        df = load_data(args.deg_results)
        print(f"Loaded {len(df)} rows with {len(df.columns)} columns")

        highlight = None
        if args.highlight:
            highlight = [
                name.strip() for name in args.highlight.split(",") if name.strip()
            ]

        counts = plot_volcano(
            df=df,
            output_file=args.output,
            logfc_col=args.logfc_col,
            padj_col=args.padj_col,
            fc_threshold=args.fc_threshold,
            padj_threshold=args.padj_threshold,
            label_col=args.label_col,
            highlight=highlight,
            title=args.title,
        )

        print(f"\nVolcano plot saved to: {args.output}")
        print("Differential expression counts:")
        print(f"  Up:   {counts['Up']}")
        print(f"  Down: {counts['Down']}")
        print(f"  NS:   {counts['NS']}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
