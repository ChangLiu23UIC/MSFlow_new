#!/usr/bin/env python3
"""
Generic set-based Venn diagram from pre-made identifier sets.

This script renders 2- or 3-circle Venn diagrams from identifier sets that
are provided directly (one identifier per line in a text file per group).
It computes every intersection region, draws the diagram with matplotlib
Circle patches (no third-party Venn library), and can export per-identifier
membership as a CSV. For more than three sets a true Venn cannot be drawn,
so it falls back to a bar chart of set sizes and pairwise intersections.
"""

import argparse
import itertools
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle


def read_set(path):
    """
    Read a set of identifiers from a text file.

    One identifier per line. Whitespace is stripped, and blank lines or
    lines starting with '#' (comments) are ignored.

    Parameters:
    path (str): Path to the text file.

    Returns:
    set: Set of identifier strings.
    """
    identifiers = set()
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            token = line.strip()
            if not token or token.startswith("#"):
                continue
            identifiers.add(token)
    return identifiers


def _region_key(labels, present):
    """Build a human-readable region key from set membership."""
    inside = [label for label, flag in zip(labels, present) if flag]
    return " & ".join(inside)


def compute_regions(sets_dict):
    """
    Compute the count of identifiers in every intersection region.

    For n sets there are 2^n - 1 non-empty membership combinations. Each
    region is keyed by the labels of the sets an identifier belongs to
    (e.g. "A", "B", "A & B"). For more than three sets the full region
    breakdown is still returned, but callers should note that a true Venn
    diagram is not drawn (use the bar-chart fallback instead).

    Parameters:
    sets_dict (dict): Mapping of {label: set of identifiers}.

    Returns:
    dict: Mapping of {region label: count}.
    """
    labels = list(sets_dict.keys())
    sets = [sets_dict[label] for label in labels]
    counts = {}

    for present in itertools.product([True, False], repeat=len(labels)):
        if not any(present):
            continue
        included = [sets[i] for i, flag in enumerate(present) if flag]
        excluded = [sets[i] for i, flag in enumerate(present) if not flag]

        region = set.intersection(*included) if included else set()
        for other in excluded:
            region = region - other

        counts[_region_key(labels, present)] = len(region)

    return counts


def export_membership(sets_dict, output_csv):
    """
    Write a per-identifier membership table to CSV.

    The table contains one row per unique identifier with a 0/1 column for
    each set and a 'category' column listing the sets it belongs to.

    Parameters:
    sets_dict (dict): Mapping of {label: set of identifiers}.
    output_csv (str): Output CSV path.

    Returns:
    str: The output CSV path.
    """
    labels = list(sets_dict.keys())
    all_ids = sorted(set().union(*sets_dict.values()) if sets_dict else set())

    header = ["identifier"] + labels + ["category"]
    with open(output_csv, "w", encoding="utf-8", newline="") as handle:
        handle.write(",".join(header) + "\n")
        for identifier in all_ids:
            flags = [1 if identifier in sets_dict[label] else 0 for label in labels]
            category = " & ".join(label for label, flag in zip(labels, flags) if flag)
            row = [identifier] + [str(flag) for flag in flags] + [category]
            handle.write(",".join(row) + "\n")

    print(f"Membership table saved to: {output_csv}")
    return output_csv


def _draw_two_set_venn(ax, sets_dict, colors):
    """Draw a 2-circle Venn on the given axis."""
    labels = list(sets_dict.keys())
    sets = list(sets_dict.values())

    centers = [(-0.5, 0.0), (0.5, 0.0)]
    radius = 0.9
    for center, color in zip(centers, colors):
        ax.add_patch(
            Circle(center, radius, alpha=0.45, facecolor=color, edgecolor="black")
        )

    only_a = len(sets[0] - sets[1])
    only_b = len(sets[1] - sets[0])
    both = len(sets[0] & sets[1])

    ax.text(-0.95, 0.0, str(only_a), ha="center", va="center", fontsize=14)
    ax.text(0.95, 0.0, str(only_b), ha="center", va="center", fontsize=14)
    ax.text(0.0, 0.0, str(both), ha="center", va="center", fontsize=14)

    ax.text(-1.0, 1.0, labels[0], ha="center", va="center", fontweight="bold")
    ax.text(1.0, 1.0, labels[1], ha="center", va="center", fontweight="bold")

    ax.set_xlim(-2.0, 2.0)
    ax.set_ylim(-1.6, 1.6)


def _draw_three_set_venn(ax, sets_dict, colors):
    """Draw a 3-circle Venn on the given axis."""
    labels = list(sets_dict.keys())
    a, b, c = list(sets_dict.values())

    centers = [(-0.5, 0.35), (0.5, 0.35), (0.0, -0.55)]
    radius = 0.95
    for center, color in zip(centers, colors):
        ax.add_patch(
            Circle(center, radius, alpha=0.4, facecolor=color, edgecolor="black")
        )

    only_a = len(a - b - c)
    only_b = len(b - a - c)
    only_c = len(c - a - b)
    ab = len((a & b) - c)
    ac = len((a & c) - b)
    bc = len((b & c) - a)
    abc = len(a & b & c)

    positions = {
        (-0.95, 0.6): only_a,
        (0.95, 0.6): only_b,
        (0.0, -1.0): only_c,
        (0.0, 0.7): ab,
        (-0.6, -0.3): ac,
        (0.6, -0.3): bc,
        (0.0, 0.0): abc,
    }
    for (x, y), value in positions.items():
        ax.text(x, y, str(value), ha="center", va="center", fontsize=13)

    ax.text(-1.2, 1.3, labels[0], ha="center", va="center", fontweight="bold")
    ax.text(1.2, 1.3, labels[1], ha="center", va="center", fontweight="bold")
    ax.text(0.0, -1.7, labels[2], ha="center", va="center", fontweight="bold")

    ax.set_xlim(-2.0, 2.0)
    ax.set_ylim(-2.0, 2.0)


def _draw_bar_fallback(ax, sets_dict):
    """Draw a bar chart of set sizes and pairwise intersections."""
    labels = list(sets_dict.keys())
    names = []
    values = []

    for label in labels:
        names.append(label)
        values.append(len(sets_dict[label]))

    for first, second in itertools.combinations(labels, 2):
        names.append(f"{first} & {second}")
        values.append(len(sets_dict[first] & sets_dict[second]))

    colors = plt.cm.get_cmap("Set2")(np.linspace(0.1, 0.9, len(names)))
    ax.bar(names, values, color=colors, edgecolor="black", linewidth=0.5)
    for index, value in enumerate(values):
        ax.text(index, value, str(value), ha="center", va="bottom", fontsize=9)

    ax.set_ylabel("Count", fontweight="bold")
    ax.tick_params(axis="x", rotation=45)
    for label in ax.get_xticklabels():
        label.set_ha("right")


def draw_venn(sets_dict, output_file, title="Venn Diagram"):
    """
    Draw a 2- or 3-circle Venn diagram (or a bar-chart fallback).

    For two or three sets, draws overlapping Circle patches with the count
    of each region annotated. For more than three sets, a true Venn cannot
    be rendered, so a bar chart of set sizes and pairwise intersections is
    produced instead.

    Parameters:
    sets_dict (dict): Mapping of {label: set of identifiers}.
    output_file (str): Output image path.
    title (str): Figure title.

    Returns:
    str: The output image path.
    """
    n_sets = len(sets_dict)
    colors = plt.cm.get_cmap("Set2")(np.linspace(0.1, 0.9, max(n_sets, 1)))

    fig, ax = plt.subplots(figsize=(10, 8))

    if n_sets == 2:
        _draw_two_set_venn(ax, sets_dict, colors)
        ax.set_aspect("equal")
        ax.axis("off")
    elif n_sets == 3:
        _draw_three_set_venn(ax, sets_dict, colors)
        ax.set_aspect("equal")
        ax.axis("off")
    else:
        _draw_bar_fallback(ax, sets_dict)
        title = f"{title} (>3 sets: bar fallback)"

    ax.set_title(title, fontweight="bold", pad=15)
    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Venn diagram saved to: {output_file}")
    return output_file


def _build_sets(set_files, labels):
    """Load sets from files, assigning labels (derived from names if absent)."""
    if labels and len(labels) != len(set_files):
        raise ValueError(
            f"Number of labels ({len(labels)}) must match "
            f"number of sets ({len(set_files)})"
        )

    sets_dict = {}
    for index, path in enumerate(set_files):
        if labels:
            label = labels[index]
        else:
            label = os.path.splitext(os.path.basename(path))[0]
        sets_dict[label] = read_set(path)
    return sets_dict


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Render a generic set-based Venn diagram from pre-made "
            "identifier sets (one identifier per line per file)."
        )
    )
    parser.add_argument("--set1", required=True, help="First set file (one id/line)")
    parser.add_argument("--set2", required=True, help="Second set file")
    parser.add_argument("--set3", help="Optional third set file")
    parser.add_argument(
        "--labels",
        nargs="+",
        help="Optional names for the sets (default: derived from filenames)",
    )
    parser.add_argument("--output", required=True, help="Output PNG path")
    parser.add_argument(
        "--membership_output", help="Optional output CSV for membership table"
    )
    parser.add_argument("--title", default="Venn Diagram", help="Diagram title")

    args = parser.parse_args()

    set_files = [args.set1, args.set2]
    if args.set3:
        set_files.append(args.set3)

    try:
        sets_dict = _build_sets(set_files, args.labels)

        print("Set sizes:")
        for label, identifiers in sets_dict.items():
            print(f"  {label}: {len(identifiers)}")

        regions = compute_regions(sets_dict)
        print("\nRegion counts:")
        for region, count in regions.items():
            print(f"  {region}: {count}")

        draw_venn(sets_dict, args.output, title=args.title)

        if args.membership_output:
            export_membership(sets_dict, args.membership_output)

        print(f"\nVenn diagram successfully created: {args.output}")

    except Exception as exc:
        print(f"Error: {exc}")
        sys.exit(1)


if __name__ == "__main__":
    main()
