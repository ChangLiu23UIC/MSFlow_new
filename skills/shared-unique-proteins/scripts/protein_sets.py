#!/usr/bin/env python3
"""
Build shared/unique protein sets from a results matrix and visualize overlaps.

This module derives per-sample (or per-group) sets of identified proteins from a
proteomics results matrix, classifies each protein as unique or shared, exports
membership and summary tables, and renders a Venn diagram (2-3 groups) or a bar
chart fallback (1 group or >3 groups).

A protein is considered "identified" in a sample when its value in that sample
column is both non-NaN and non-zero. Sample columns are all columns that are not
identifier columns. When a group_regex is provided, samples whose names map to
the same first capture group are unioned into a single group.
"""

import argparse
import os
import re
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle


def load_data(path):
    """
    Load a tabular data file into a pandas DataFrame.

    Supports .csv, .tsv, .txt (tab-separated), and Excel (.xlsx, .xls).

    Parameters:
    path (str): Path to the input file.

    Returns:
    pd.DataFrame: Loaded data.
    """
    ext = os.path.splitext(path)[1].lower()
    if ext == ".csv":
        return pd.read_csv(path)
    elif ext in (".tsv", ".txt"):
        return pd.read_csv(path, sep="\t")
    elif ext in (".xlsx", ".xls"):
        return pd.read_excel(path)
    else:
        raise ValueError(f"Unsupported file format: {ext}")


def _sample_columns(df, id_columns):
    """Return the list of non-identifier (sample) columns."""
    return [col for col in df.columns if col not in id_columns]


def _protein_labels(df, id_columns):
    """Build a per-row protein label from the available identifier columns."""
    present = [col for col in id_columns if col in df.columns]
    if not present:
        return [str(i) for i in range(len(df))]
    labels = df[present[0]].astype(str)
    for col in present[1:]:
        labels = labels.str.cat(df[col].astype(str), sep="|")
    return labels.tolist()


def build_sets(df, id_columns, group_regex=None):
    """
    Build a dict mapping each group to the set of proteins identified in it.

    A protein belongs to a sample's set if its value in that sample column is
    non-NaN and non-zero. Sample columns are all columns not in id_columns. When
    group_regex is supplied, samples whose names share the same first capture
    group are unioned into one group.

    Parameters:
    df (pd.DataFrame): Results matrix with identifier and sample columns.
    id_columns (list): Identifier (non-sample) column names.
    group_regex (str | None): Optional regex; the first capture group of a
        sample-column name defines its group. Columns that do not match are
        kept as their own group (using the full column name).

    Returns:
    dict: {group_name: set(protein_labels)}.
    """
    sample_cols = _sample_columns(df, id_columns)
    if not sample_cols:
        raise ValueError(f"No sample columns found. ID columns: {id_columns}")

    labels = _protein_labels(df, id_columns)

    compiled = re.compile(group_regex) if group_regex else None

    sets: dict[str, set] = {}
    for col in sample_cols:
        if compiled is not None:
            match = compiled.search(str(col))
            group = match.group(1) if match and match.groups() else str(col)
        else:
            group = str(col)

        identified = df[col].notna() & (df[col] != 0)
        members = {labels[i] for i in np.where(identified.to_numpy())[0]}

        if group in sets:
            sets[group] |= members
        else:
            sets[group] = members

    return sets


def membership_table(sets):
    """
    Build a per-protein membership table across groups.

    The returned DataFrame has one row per protein, a 1/0 column per group, plus
    n_groups (count of groups containing the protein) and category, which is:
      - "unique:<group>" if the protein is in exactly one group,
      - "shared:all" if the protein is in every group,
      - "shared:partial" otherwise.

    Parameters:
    sets (dict): {group_name: set(protein_labels)}.

    Returns:
    pd.DataFrame: Membership table indexed by protein.
    """
    groups = list(sets.keys())
    all_proteins = sorted(set().union(*sets.values())) if sets else []
    n_total_groups = len(groups)

    rows = []
    for protein in all_proteins:
        row = {"protein": protein}
        memberships = []
        for group in groups:
            present = 1 if protein in sets[group] else 0
            row[group] = present
            memberships.append(present)
        n_groups = sum(memberships)
        row["n_groups"] = n_groups
        if n_groups == 1:
            in_group = groups[memberships.index(1)]
            row["category"] = f"unique:{in_group}"
        elif n_groups == n_total_groups and n_total_groups > 1:
            row["category"] = "shared:all"
        else:
            row["category"] = "shared:partial"
        rows.append(row)

    columns = ["protein", *groups, "n_groups", "category"]
    return pd.DataFrame(rows, columns=columns)


def summary_counts(sets):
    """
    Build a per-group summary of total, unique, and shared-by-all counts.

    Parameters:
    sets (dict): {group_name: set(protein_labels)}.

    Returns:
    pd.DataFrame: Columns group, total, unique, shared_all. The unique count is
        the number of proteins present in that group and no other. shared_all is
        the (same on every row) count of proteins present in every group.
    """
    groups = list(sets.keys())
    shared_all = set.intersection(*sets.values()) if sets else set()
    n_shared_all = len(shared_all) if len(groups) > 1 else 0

    rows = []
    for group in groups:
        other_sets = [sets[g] for g in groups if g != group]
        others = set().union(*other_sets) if other_sets else set()
        unique = sets[group] - others
        rows.append(
            {
                "group": group,
                "total": len(sets[group]),
                "unique": len(unique),
                "shared_all": n_shared_all,
            }
        )
    return pd.DataFrame(rows, columns=["group", "total", "unique", "shared_all"])


def _draw_two_circle_venn(ax, sets, title):
    """Draw a 2-circle Venn diagram with region counts."""
    groups = list(sets.keys())
    a, b = sets[groups[0]], sets[groups[1]]
    only_a = len(a - b)
    only_b = len(b - a)
    both = len(a & b)

    colors = ["#1f77b4", "#ff7f0e"]
    centers = [(-0.4, 0.0), (0.4, 0.0)]
    radius = 0.75
    for (x, y), color in zip(centers, colors):
        ax.add_patch(
            Circle((x, y), radius, alpha=0.45, color=color, ec="black", lw=1.2)
        )

    ax.text(-0.7, 0.0, str(only_a), ha="center", va="center", fontsize=14)
    ax.text(0.7, 0.0, str(only_b), ha="center", va="center", fontsize=14)
    ax.text(0.0, 0.0, str(both), ha="center", va="center", fontsize=14)

    label_kw = dict(ha="center", va="center", fontsize=12, fontweight="bold")
    ax.text(-0.6, 0.95, groups[0], **label_kw)
    ax.text(0.6, 0.95, groups[1], **label_kw)

    ax.set_xlim(-1.5, 1.5)
    ax.set_ylim(-1.2, 1.4)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=13, fontweight="bold")


def _draw_three_circle_venn(ax, sets, title):
    """Draw a 3-circle Venn diagram with region counts."""
    groups = list(sets.keys())
    a, b, c = sets[groups[0]], sets[groups[1]], sets[groups[2]]

    only_a = len(a - b - c)
    only_b = len(b - a - c)
    only_c = len(c - a - b)
    ab = len((a & b) - c)
    ac = len((a & c) - b)
    bc = len((b & c) - a)
    abc = len(a & b & c)

    colors = ["#1f77b4", "#ff7f0e", "#2ca02c"]
    centers = [(-0.4, 0.35), (0.4, 0.35), (0.0, -0.4)]
    radius = 0.75
    for (x, y), color in zip(centers, colors):
        ax.add_patch(Circle((x, y), radius, alpha=0.4, color=color, ec="black", lw=1.2))

    ax.text(-0.75, 0.6, str(only_a), ha="center", va="center", fontsize=13)
    ax.text(0.75, 0.6, str(only_b), ha="center", va="center", fontsize=13)
    ax.text(0.0, -0.75, str(only_c), ha="center", va="center", fontsize=13)
    ax.text(0.0, 0.6, str(ab), ha="center", va="center", fontsize=13)
    ax.text(-0.45, -0.2, str(ac), ha="center", va="center", fontsize=13)
    ax.text(0.45, -0.2, str(bc), ha="center", va="center", fontsize=13)
    ax.text(0.0, 0.1, str(abc), ha="center", va="center", fontsize=13)

    label_kw = dict(ha="center", va="center", fontsize=12, fontweight="bold")
    ax.text(-0.85, 1.15, groups[0], **label_kw)
    ax.text(0.85, 1.15, groups[1], **label_kw)
    ax.text(0.0, -1.3, groups[2], **label_kw)

    ax.set_xlim(-1.7, 1.7)
    ax.set_ylim(-1.6, 1.5)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=13, fontweight="bold")


def _draw_category_barplot(ax, sets, title):
    """Draw a bar chart of category counts (fallback for 1 or >3 groups)."""
    table = membership_table(sets)
    counts = table["category"].value_counts().sort_index()
    colors = plt.cm.viridis(np.linspace(0.2, 0.8, len(counts)))
    bars = ax.bar(counts.index, counts.values, color=colors, edgecolor="black", lw=0.6)
    for bar in bars:
        height = bar.get_height()
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            height,
            str(int(height)),
            ha="center",
            va="bottom",
            fontsize=9,
        )
    ax.set_ylabel("Proteins", fontweight="bold")
    ax.set_xlabel("Category", fontweight="bold")
    ax.set_title(title, fontsize=13, fontweight="bold")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    ax.yaxis.grid(True, linestyle="--", alpha=0.7)
    ax.set_axisbelow(True)


def draw_venn(sets, output_file, title="Shared and Unique Proteins"):
    """
    Render a Venn diagram or fallback bar chart of the protein sets.

    For 2 or 3 groups a proper 2-/3-circle Venn diagram with region counts is
    drawn. For a single group or more than 3 groups, a bar chart of category
    counts (unique-per-group and shared categories) is drawn instead. The figure
    is saved at 300 DPI.

    Parameters:
    sets (dict): {group_name: set(protein_labels)}.
    output_file (str): Output image path.
    title (str): Figure title.

    Returns:
    str: The output_file path that was written.
    """
    n = len(sets)
    fig, ax = plt.subplots(figsize=(8, 7))
    if n == 2:
        _draw_two_circle_venn(ax, sets, title)
    elif n == 3:
        _draw_three_circle_venn(ax, sets, title)
    else:
        _draw_category_barplot(ax, sets, title)
    fig.tight_layout()
    fig.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return output_file


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Derive shared/unique protein sets from a results matrix, export "
            "membership and summary tables, and draw a Venn diagram."
        )
    )
    parser.add_argument(
        "--input", required=True, help="Input results matrix (CSV/TSV/Excel)"
    )
    parser.add_argument(
        "--id_columns",
        nargs="+",
        default=["Protein", "Gene"],
        help="Identifier (non-sample) columns (default: Protein Gene)",
    )
    parser.add_argument(
        "--group_regex",
        default=None,
        help=(
            "Optional regex whose first capture group maps sample columns to "
            "groups (e.g. '^(\\w+?)_' to group by prefix)."
        ),
    )
    parser.add_argument(
        "--output_dir", required=True, help="Directory for output files"
    )
    args = parser.parse_args()

    df = load_data(args.input)
    print(f"Loaded {len(df)} proteins with {len(df.columns)} columns")

    sets = build_sets(df, args.id_columns, group_regex=args.group_regex)
    print(f"Built {len(sets)} group(s): {list(sets.keys())}")

    os.makedirs(args.output_dir, exist_ok=True)
    membership = membership_table(sets)
    summary = summary_counts(sets)

    membership_path = os.path.join(args.output_dir, "membership_table.csv")
    summary_path = os.path.join(args.output_dir, "summary_counts.csv")
    venn_path = os.path.join(args.output_dir, "venn.png")

    membership.to_csv(membership_path, index=False)
    summary.to_csv(summary_path, index=False)
    draw_venn(sets, venn_path)

    print("\nPer-group summary:")
    print(summary.to_string(index=False))

    print("\nCategory counts:")
    print(membership["category"].value_counts().to_string())

    print("\nOutput files:")
    print(f"  {membership_path}")
    print(f"  {summary_path}")
    print(f"  {venn_path}")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"Error: {e}")
        sys.exit(1)
