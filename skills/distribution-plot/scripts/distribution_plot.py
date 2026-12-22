#!/usr/bin/env python3
"""Distribution of the values in one or more numeric columns: histogram, kernel density, cumulative
distribution, box plot, ridgeline, or ranked abundance (dynamic range) curve.

The density is scipy.stats.gaussian_kde with Scott's bandwidth. The box plot numbers are
matplotlib.cbook.boxplot_stats (whiskers at the last point within 1.5 x IQR of the box).
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import cbook
from scipy import stats

PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, GREY, GRID = "#191919", "#666666", "#e7e7e7"
GRID_POINTS = 200


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def pieces(values):
    return [p.strip() for v in values or [] for p in str(v).split(",") if p.strip()]


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c2c2c2")
    ax.tick_params(colors=GREY, labelsize=9)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def density(values, grid):
    if len(values) < 2 or np.ptp(values) == 0:
        return np.full(len(grid), np.nan)      # a density needs two values that differ
    return stats.gaussian_kde(values)(grid)


def main():
    parser = argparse.ArgumentParser(description="Histogram, density, cumulative, box, ridgeline or rank plot of values")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--kind", default="histogram", choices=["histogram", "density", "cumulative", "box", "ridgeline", "rank"])
    parser.add_argument("--columns", nargs="+", help="Numeric columns to plot (default: every numeric column that is not an identifier)")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--group_dict", help='JSON of group -> sample columns, e.g. {"control": ["s1","s2"], "treated": ["s3","s4"]}')
    parser.add_argument("--pool_groups", action="store_true", help="One distribution per group instead of one per sample")
    parser.add_argument("--split_by", help="Category column of a long table: one distribution of the single value column per category")
    parser.add_argument("--transform", default="none", choices=["none", "log2", "log10"])
    parser.add_argument("--zero_is_missing", action="store_true", help="Treat zeros as missing values")
    parser.add_argument("--bins", type=int, default=50, help="Number of histogram bins")
    parser.add_argument("--label_ids", nargs="+", help="Identifiers to mark on the rank plot")
    parser.add_argument("--x_label")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"{Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]

    groups = {}
    if args.group_dict:
        try:
            groups = {str(g): pieces(s if isinstance(s, list) else [s]) for g, s in json.loads(args.group_dict).items()}
        except (ValueError, AttributeError) as e:
            sys.exit(f"Error: --group_dict is not JSON of group -> list of sample columns ({e}).")
    columns = pieces(args.columns) or [c for g in groups.values() for c in g]
    if not columns:
        columns = [c for c in table.columns if c not in ids and c != args.split_by and pd.api.types.is_numeric_dtype(table[c])]
    missing = [c for c in dict.fromkeys(columns + [c for g in groups.values() for c in g]) if c not in table.columns]
    if missing:
        sys.exit(f"Error: the table has no column {', '.join(repr(c) for c in missing)}. Its columns: {', '.join(map(str, table.columns[:15]))}")
    if not columns:
        sys.exit("Error: the table has no numeric column to plot; name them with --columns.")
    if args.bins < 1:
        sys.exit("Error: --bins must be 1 or more.")

    data = table[columns].apply(pd.to_numeric, errors="coerce")
    empty = [c for c in columns if data[c].notna().sum() == 0]
    if empty:
        sys.exit(f"Error: column {', '.join(repr(c) for c in empty)} holds no numbers.")
    if args.zero_is_missing:
        data = data.where(data != 0)
    if args.transform != "none":
        dropped = int(((data <= 0) & data.notna()).sum().sum())
        data = data.where(data > 0)
        data = np.log2(data) if args.transform == "log2" else np.log10(data)
        if dropped:
            print(f"{dropped} values of zero or less have no log and are left out")
    unit = args.x_label or ("value" if args.transform == "none" else f"{args.transform}(value)")

    # Each series is (name, values, row index of each value, group it is coloured by).
    series = []
    if args.split_by:
        if args.split_by not in table.columns:
            sys.exit(f"Error: the table has no column '{args.split_by}'. Its columns: {', '.join(map(str, table.columns[:15]))}")
        if len(columns) != 1:
            sys.exit(f"Error: --split_by needs exactly one value column in --columns; got {len(columns)}.")
        unit = args.x_label or (columns[0] if args.transform == "none" else f"{args.transform}({columns[0]})")
        for name, part in data[columns[0]].groupby(table[args.split_by].astype(str), sort=False):
            series.append((name, part.dropna(), name))
    elif groups and args.pool_groups:
        for group, samples in groups.items():
            if args.kind == "rank":      # a protein has one place in a ranking: its mean over the group's samples
                series.append((group, data[samples].mean(axis=1).dropna(), group))
            else:
                series.append((group, data[samples].stack().dropna().droplevel(1), group))
    else:
        of = {s: g for g, samples in groups.items() for s in samples}
        series = [(c, data[c].dropna(), of.get(c, c if not groups else "no group")) for c in columns]
    series = [(n, v, g) for n, v, g in series if len(v)]
    if not series:
        sys.exit("Error: no values left to plot.")
    shades = list(dict.fromkeys(g for _, _, g in series))
    colour = {g: (PALETTE[i] if len(shades) <= len(PALETTE) else plt.cm.Blues(0.35 + 0.6 * i / (len(shades) - 1)))
              for i, g in enumerate(shades)}
    if len(shades) > len(PALETTE):
        print(f"{len(shades)} series is more than the {len(PALETTE)} colours that can be told apart; shades of one colour are used. Group the samples with --group_dict.")

    summary = []
    for name, values, group in series:
        v = values.to_numpy(float)
        row = {"series": name}
        if groups and not (args.pool_groups or args.split_by):
            row["group"] = group
        row.update({"n_values": len(v), "mean": v.mean(), "sd": v.std(ddof=1) if len(v) > 1 else np.nan, "median": np.median(v),
                    "q1": np.percentile(v, 25), "q3": np.percentile(v, 75), "min": v.min(), "max": v.max()})
        summary.append(row)

    low = min(v.min() for _, v, _ in series)
    high = max(v.max() for _, v, _ in series)
    span = (high - low) or 1.0
    tall = args.kind == "ridgeline"
    fig, ax = plt.subplots(figsize=(7.2, max(4.4, 0.45 * len(series) + 1.5) if tall else 4.6))
    style(ax)
    seen = set()

    def label(group):
        """Legend entry for the first series of each colour only."""
        if group in seen:
            return None
        seen.add(group)
        return group

    if args.kind == "histogram":
        edges = np.linspace(low, high, args.bins + 1) if high > low else np.array([low - 0.5, low + 0.5])
        plotted = pd.DataFrame({"bin_left": edges[:-1], "bin_right": edges[1:]})
        for name, values, group in series:
            plotted[name] = np.histogram(values, bins=edges)[0]
            if len(series) == 1:
                ax.bar(edges[:-1], plotted[name], width=np.diff(edges), align="edge", color=colour[group], edgecolor="white", linewidth=0.4)
            else:      # outlines, so that overlapping samples can all be seen
                ax.stairs(plotted[name], edges, color=colour[group], linewidth=1.5, label=label(group))
        ax.set_ylabel("count", color=GREY)
    elif args.kind in ("density", "ridgeline"):
        grid = np.linspace(low - 0.1 * span, high + 0.1 * span, GRID_POINTS)
        plotted = pd.DataFrame({"x": grid})
        for name, values, _ in series:
            plotted[name] = density(values.to_numpy(float), grid)
        skipped = [n for n, _, _ in series if plotted[n].isna().all()]
        if skipped:
            print(f"No density for {', '.join(skipped)}: fewer than two different values")
        if args.kind == "density":
            for name, _, group in series:
                ax.plot(grid, plotted[name], color=colour[group], linewidth=2 if len(series) <= 8 else 1.2, label=label(group))
            ax.set_ylabel("density", color=GREY)
            ax.set_ylim(bottom=0)
        else:
            peak = np.nanmax(plotted.drop(columns="x").to_numpy()) or 1.0
            for row, (name, _, group) in enumerate(series):
                base = len(series) - 1 - row
                curve = plotted[name].fillna(0).to_numpy() / peak * 1.6      # tallest curve overlaps the row above by 0.6
                ax.fill_between(grid, base, base + curve, color=colour[group], alpha=0.75, zorder=row + 2)
                ax.plot(grid, base + curve, color="white", linewidth=1, zorder=row + 2)
            ax.set_yticks(range(len(series) - 1, -1, -1), [n for n, _, _ in series], fontsize=8)
            ax.grid(axis="x", visible=False)
    elif args.kind == "cumulative":
        grid = np.linspace(low, high, GRID_POINTS)
        plotted = pd.DataFrame({"x": grid})
        for name, values, group in series:
            ordered = np.sort(values.to_numpy(float))
            plotted[name] = np.searchsorted(ordered, grid, side="right") / len(ordered)
            ax.step(ordered, np.arange(1, len(ordered) + 1) / len(ordered), where="post", color=colour[group],
                    linewidth=2 if len(series) <= 8 else 1.2, label=label(group))
        ax.set_ylabel("fraction of values at or below x", color=GREY)
        ax.set_ylim(0, 1)
    elif args.kind == "box":
        found = cbook.boxplot_stats([v.to_numpy(float) for _, v, _ in series], labels=[n for n, _, _ in series])
        boxes = ax.bxp(found, patch_artist=True, flierprops={"markersize": 2, "markeredgecolor": GREY},
                       medianprops={"color": INK}, boxprops={"linewidth": 0})
        for patch, (_, _, group) in zip(boxes["boxes"], series):
            patch.set_facecolor(colour[group])
            patch.set_label(label(group))
        plotted = pd.DataFrame([{"series": f["label"], "whisker_low": f["whislo"], "q1": f["q1"], "median": f["med"], "q3": f["q3"],
                                 "whisker_high": f["whishi"], "n_outliers": len(f["fliers"])} for f in found])
        ax.tick_params(axis="x", rotation=90 if len(series) > 6 else 0)
        ax.set_ylabel(unit, color=GREY)
        ax.grid(axis="x", visible=False)
    else:      # rank
        wanted = pieces(args.label_ids)
        if wanted and not ids:
            sys.exit(f"Error: --label_ids needs an identifier column, and the table has none of: {args.id_columns}.")
        parts = []
        for n, (name, values, group) in enumerate(series):
            ordered = values.sort_values(ascending=False, kind="stable")
            part = table.loc[ordered.index, ids].copy()
            part.insert(0, "series", name)
            part["rank"], part["value"] = np.arange(1, len(ordered) + 1), ordered.to_numpy()
            ax.plot(part["rank"], part["value"], color=colour[group], linewidth=2 if len(series) <= 8 else 1.2, label=label(group))
            if wanted:
                hit = np.zeros(len(part), bool)
                for c in ids:
                    hit |= part[c].astype(str).isin(wanted).to_numpy()
                part["labelled"] = hit
                ax.scatter(part["rank"][hit], part["value"][hit], s=28, color=INK, zorder=5)
                if n == 0:      # names once, on the first curve; the dots mark the same proteins on the others
                    name_of = part[ids].astype(str).apply(lambda r: next((x for x in r if x in wanted), r.iloc[0]), axis=1)
                    for r, v, t in zip(part["rank"][hit], part["value"][hit], name_of[hit]):
                        ax.annotate(t, (r, v), xytext=(6, 4), textcoords="offset points", fontsize=8, color=INK)
            parts.append(part)
        plotted = pd.concat(parts, ignore_index=True)
        if wanted:
            absent = [w for w in wanted if not any(plotted[c].astype(str).eq(w).any() for c in ids)]
            print(f"Marked {int(plotted['labelled'].sum())} points" + (f"; not found: {', '.join(absent)}" if absent else ""))
        ax.set_xlabel("rank (1 = highest)", color=GREY)
        ax.set_ylabel(unit, color=GREY)
    if args.kind not in ("box", "rank"):
        ax.set_xlabel(unit, color=GREY)
    if len(series) > 1 and args.kind != "ridgeline" and 1 < len(seen) <= 12:
        ax.legend(fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1))
    if args.title:
        ax.set_title(args.title, color=INK)

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(out / "distribution_plot.png", dpi=200, bbox_inches="tight")
    plotted.to_csv(out / "distribution_data.csv", index=False)
    pd.DataFrame(summary).to_csv(out / "distribution_summary.csv", index=False)
    print(f"{args.kind} of {len(series)} series ({unit})")
    for row in summary[:10]:
        print(f"  {row['series']}: n = {row['n_values']}, median = {row['median']:.4g}, min = {row['min']:.4g}, max = {row['max']:.4g}")
    print("Wrote distribution_plot.png, distribution_data.csv, distribution_summary.csv")


if __name__ == "__main__":
    main()
