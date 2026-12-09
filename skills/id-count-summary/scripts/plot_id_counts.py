#!/usr/bin/env python3
"""
Plot identification counts per sample/group as a grouped bar chart.

This script reads a tidy counts CSV (Sample, Level, Count) produced by
count_identifications.py, optionally groups replicate samples together using a
regular expression, and draws a grouped bar chart with identification counts on
the y-axis and samples/groups on the x-axis. Bars are grouped/colored by level
(Protein/Peptide/PSM). When a group contains replicates, the mean is plotted
with standard-deviation (SD) error bars.
"""

import argparse
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")  # non-interactive backend

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402


def load_data(file_path):
    """
    Load a tabular file into a pandas DataFrame.

    Supports .csv, .tsv/.txt (tab separated), and .xlsx/.xls.

    Parameters:
    file_path (str): Path to the input file.

    Returns:
    pd.DataFrame: The loaded data.
    """
    file_ext = os.path.splitext(file_path)[1].lower()

    if file_ext == ".csv":
        return pd.read_csv(file_path)
    if file_ext in (".tsv", ".txt"):
        return pd.read_csv(file_path, sep="\t")
    if file_ext in (".xlsx", ".xls"):
        return pd.read_excel(file_path)
    raise ValueError(f"Unsupported file format: {file_ext}")


def assign_groups(samples, group_regex=None):
    """
    Assign each sample to a group.

    If ``group_regex`` is provided, the first capture group of the match becomes
    the group name (e.g. ``^(.*?)_rep\\d+$`` maps ``Ctrl_rep1`` -> ``Ctrl``).
    Samples that do not match keep their own name as the group. If no regex is
    given, each sample is its own group.

    Parameters:
    samples (iterable): Sample names.
    group_regex (str): Optional regex with one capture group.

    Returns:
    dict: Mapping of {sample: group}.
    """
    mapping = {}
    pattern = re.compile(group_regex) if group_regex else None

    for sample in samples:
        sample = str(sample)
        if pattern is not None:
            match = pattern.search(sample)
            if match and match.groups():
                mapping[sample] = match.group(1)
                continue
        mapping[sample] = sample
    return mapping


def summarize_counts(counts_df, group_regex=None):
    """
    Aggregate replicate samples into per-group summary statistics.

    Parameters:
    counts_df (pd.DataFrame): Tidy counts with columns Sample, Level, Count.
    group_regex (str): Optional regex to strip replicate suffixes.

    Returns:
    pd.DataFrame: Columns Group, Level, Mean, SD, N.
    """
    df = counts_df.copy()
    group_map = assign_groups(df["Sample"].unique(), group_regex)
    df["Group"] = df["Sample"].astype(str).map(group_map)

    summary = (
        df.groupby(["Group", "Level"])["Count"]
        .agg(Mean="mean", SD="std", N="count")
        .reset_index()
    )
    # std() returns NaN for a single value; report 0 SD for singletons.
    summary["SD"] = summary["SD"].fillna(0.0)
    return summary


def plot_counts(
    summary_df,
    output_file,
    title="Identification Counts per Sample",
    figsize=(10, 6),
):
    """
    Draw a grouped bar chart of identification counts.

    x-axis = Group, bars grouped/colored by Level, y-axis = Mean count, with SD
    error bars drawn where N > 1.

    Parameters:
    summary_df (pd.DataFrame): Output of summarize_counts (Group, Level, Mean, SD, N).
    output_file (str): Path for the output image.
    title (str): Plot title.
    figsize (tuple): Figure size in inches.

    Returns:
    pd.DataFrame: The summary DataFrame used for plotting.
    """
    groups = list(dict.fromkeys(summary_df["Group"]))
    levels = list(dict.fromkeys(summary_df["Level"]))

    n_levels = len(levels)
    n_groups = len(groups)
    x = np.arange(n_groups)
    total_width = 0.8
    bar_width = total_width / max(n_levels, 1)

    cmap = plt.get_cmap("viridis")
    colors = cmap(np.linspace(0.2, 0.8, max(n_levels, 1)))

    fig, ax = plt.subplots(figsize=figsize)

    for i, level in enumerate(levels):
        means = []
        errs = []
        for group in groups:
            row = summary_df[
                (summary_df["Group"] == group) & (summary_df["Level"] == level)
            ]
            if row.empty:
                means.append(0.0)
                errs.append(0.0)
            else:
                means.append(float(row["Mean"].iloc[0]))
                n = int(row["N"].iloc[0])
                errs.append(float(row["SD"].iloc[0]) if n > 1 else 0.0)

        offset = (i - (n_levels - 1) / 2) * bar_width
        ax.bar(
            x + offset,
            means,
            bar_width,
            yerr=errs,
            capsize=4,
            label=str(level),
            color=colors[i],
            edgecolor="black",
            linewidth=0.5,
        )

    ax.set_xlabel("Sample", fontweight="bold")
    ax.set_ylabel("Identification count (#)", fontweight="bold")
    ax.set_title(title, fontweight="bold", pad=15)
    ax.set_xticks(x)
    ax.set_xticklabels(groups, rotation=45 if n_groups > 8 else 0, ha="right")
    ax.yaxis.grid(True, linestyle="--", alpha=0.7)
    ax.set_axisbelow(True)
    ax.set_ylim(bottom=0)
    ax.legend(title="Level")

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Bar chart saved to: {output_file}")
    return summary_df


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Plot a grouped bar chart of identification counts from a tidy "
            "counts CSV (Sample, Level, Count)."
        )
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Tidy counts CSV from count_identifications.py (Sample, Level, Count)",
    )
    parser.add_argument(
        "--output", required=True, help="Output plot file (PNG, PDF, SVG)"
    )
    parser.add_argument(
        "--group_regex",
        default=None,
        help=(
            "Optional regex with one capture group to group replicates, "
            r"e.g. '^(.*?)_rep\d+$' to strip a _rep<N> suffix"
        ),
    )
    parser.add_argument(
        "--title",
        default="Identification Counts per Sample",
        help="Plot title",
    )

    args = parser.parse_args()

    try:
        print(f"Loading counts from: {args.input}")
        counts_df = load_data(args.input)

        required = {"Sample", "Level", "Count"}
        missing = required - set(counts_df.columns)
        if missing:
            raise ValueError(
                f"Input missing required columns: {sorted(missing)}. "
                f"Available columns: {list(counts_df.columns)}"
            )

        summary = summarize_counts(counts_df, group_regex=args.group_regex)

        print("\nPer-group summary:")
        print("-" * 56)
        print(f"{'Group':<20}{'Level':<12}{'Mean':>10}{'SD':>8}{'N':>6}")
        print("-" * 56)
        for _, row in summary.iterrows():
            print(
                f"{row['Group']:<20}{row['Level']:<12}"
                f"{row['Mean']:>10.1f}{row['SD']:>8.1f}{int(row['N']):>6}"
            )
        print("-" * 56)

        plot_counts(summary, args.output, title=args.title)
        print(f"Plot successfully created: {args.output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
