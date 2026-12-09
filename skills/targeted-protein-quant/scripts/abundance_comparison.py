#!/usr/bin/env python3
"""
Compare the abundance of a target protein/peptide across sample groups.

Given an intensity matrix and a target identifier, this script extracts the
target's intensity in each sample, groups samples, runs an appropriate
significance test (t-test for two groups, one-way ANOVA for three or more),
and draws an annotated box plot.
"""

import argparse
import json
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


def load_data(path):
    """
    Load a tabular data file based on its extension.

    Parameters:
    path (str): Path to input file (.csv, .tsv, .txt, .xlsx, .xls).

    Returns:
    pd.DataFrame: Loaded dataframe.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(path)
    elif ext in (".tsv", ".txt"):
        return pd.read_csv(path, sep="\t")
    elif ext in (".xlsx", ".xls"):
        return pd.read_excel(path)
    raise ValueError(f"Unsupported file format: {ext}")


def extract_target(df, target, id_column, sample_columns):
    """
    Extract the intensity of a target id across the given sample columns.

    Parameters:
    df (pd.DataFrame): Input matrix.
    target (str): Identifier to extract (matched exactly in ``id_column``).
    id_column (str): Column holding identifiers.
    sample_columns (list[str]): Sample columns to read.

    Returns:
    dict: Mapping of sample column -> intensity value (the first matching row).
    """
    if id_column not in df.columns:
        raise ValueError(f"id_column '{id_column}' not in data")
    hits = df.loc[df[id_column].astype(str) == str(target)]
    if hits.empty:
        raise ValueError(f"target '{target}' not found in column '{id_column}'")
    row = hits.iloc[0]
    return {c: row[c] for c in sample_columns if c in df.columns}


def compare_groups(values_by_group):
    """
    Run a significance test across two or more groups of values.

    Two groups use an independent two-sample t-test; three or more use a
    one-way ANOVA.

    Parameters:
    values_by_group (dict): Mapping of group name -> list of numeric values.

    Returns:
    dict: {test, n_groups, statistic, p_value, group_means}.
    """
    groups = {
        k: [float(x) for x in v if x is not None and not pd.isna(x)]
        for k, v in values_by_group.items()
    }
    arrays = [np.asarray(v, dtype=float) for v in groups.values()]
    n_groups = len(arrays)
    if n_groups < 2:
        raise ValueError("At least two groups are required for comparison")

    if n_groups == 2:
        test = "t-test"
        statistic, p_value = stats.ttest_ind(arrays[0], arrays[1], equal_var=False)
    else:
        test = "One-way ANOVA"
        statistic, p_value = stats.f_oneway(*arrays)

    return {
        "test": test,
        "n_groups": n_groups,
        "statistic": float(statistic),
        "p_value": float(p_value),
        "group_means": {
            k: float(np.mean(v)) if len(v) else float("nan") for k, v in groups.items()
        },
    }


def plot_box(values_by_group, output_file, title="Abundance comparison", pvalue=None):
    """
    Draw a box plot of values per group with jittered points.

    Parameters:
    values_by_group (dict): Mapping of group name -> list of numeric values.
    output_file (str): Output image path.
    title (str): Plot title.
    pvalue (float): Optional p-value to annotate.

    Returns:
    str: The output file path.
    """
    labels = list(values_by_group.keys())
    data = [list(values_by_group[k]) for k in labels]

    fig, ax = plt.subplots(figsize=(max(4, 1.5 * len(labels)), 5))
    ax.boxplot(data, labels=labels, showfliers=False)
    for i, vals in enumerate(data, start=1):
        x = np.random.normal(i, 0.05, size=len(vals))
        ax.scatter(x, vals, color="#2c7fb8", alpha=0.8, zorder=3)

    ax.set_ylabel("Intensity", fontweight="bold")
    ax.set_title(title, fontweight="bold")
    if pvalue is not None:
        ax.text(
            0.98,
            0.98,
            f"p = {pvalue:.3g}",
            transform=ax.transAxes,
            ha="right",
            va="top",
            bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.8),
        )
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()
    return output_file


def main():
    parser = argparse.ArgumentParser(
        description="Compare a target protein/peptide abundance across groups."
    )
    parser.add_argument("--input", required=True, help="Input intensity matrix")
    parser.add_argument("--target", required=True, help="Target id to compare")
    parser.add_argument(
        "--id_column", default="Protein", help="Identifier column (default: Protein)"
    )
    parser.add_argument(
        "--group_dict",
        required=True,
        help='JSON map of group -> sample columns, e.g. \'{"A":["S1"],"B":["S2"]}\'',
    )
    parser.add_argument("--output", help="Output box plot PNG")
    parser.add_argument("--stats_output", help="Output text file for test results")

    args = parser.parse_args()

    try:
        df = load_data(args.input)
        group_map = json.loads(args.group_dict)
        all_samples = [s for cols in group_map.values() for s in cols]
        target_values = extract_target(df, args.target, args.id_column, all_samples)

        values_by_group = {
            g: [target_values[s] for s in cols if s in target_values]
            for g, cols in group_map.items()
        }
        result = compare_groups(values_by_group)

        print(f"Target: {args.target}")
        print(f"Test: {result['test']}  (groups={result['n_groups']})")
        print(f"Statistic: {result['statistic']:.4f}  p-value: {result['p_value']:.4g}")
        for g, m in result["group_means"].items():
            print(f"  {g}: mean={m:.4f}")

        if args.output:
            plot_box(
                values_by_group,
                args.output,
                title=f"{args.target} abundance",
                pvalue=result["p_value"],
            )
            print(f"Box plot saved to {args.output}")

        if args.stats_output:
            with open(args.stats_output, "w") as fh:
                json.dump(result, fh, indent=2)
            print(f"Stats saved to {args.stats_output}")

    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
