#!/usr/bin/env python3
"""Line plot of chosen proteins (or cluster means) across ordered conditions: time, dose, fraction.

With groups of replicates each point is the group mean and the bar its SD (n - 1) or SEM
(SD / sqrt(n)); missing values are left out. Scaling is per protein and uses the plotted means:
to the first point (as a ratio, or as a difference for log values), to the maximum, or as a
z-score over the conditions. Error bars are divided by the same number as the means.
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

COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def main():
    parser = argparse.ArgumentParser(description="Line plot of protein profiles across ordered conditions")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--proteins", nargs="+", default=[], help="Rows to plot, as written in any identifier column; all rows of a table of 30 or fewer")
    parser.add_argument("--group_dict", default="", help='JSON, conditions in order: {"0h": ["a1","a2"], "2h": ["b1","b2"]}; points are group means')
    parser.add_argument("--sample_order", nargs="+", default=[], help="Sample columns in order, when there is no --group_dict")
    parser.add_argument("--x_values", nargs="+", default=[], help="A number per condition (hours, dose, fraction) to place the points; default: evenly spaced")
    parser.add_argument("--log_x", action="store_true", help="Logarithmic x axis (needs positive --x_values)")
    parser.add_argument("--error", default="sd", choices=["sd", "sem", "none"])
    parser.add_argument("--scale", default="none", choices=["none", "first_ratio", "first_difference", "max", "zscore"])
    parser.add_argument("--small_multiples", action="store_true", help="One panel per protein")
    parser.add_argument("--show_points", action="store_true", help="Draw the individual replicates")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--xlabel", default="")
    parser.add_argument("--ylabel", default="")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
    if not ids:
        sys.exit(f"Error: none of the identifier columns '{args.id_columns}' is in the table. Its columns: {', '.join(map(str, table.columns[:20]))}")
    if args.group_dict:
        try:
            members = json.loads(args.group_dict)
        except ValueError as error:
            sys.exit(f"Error: --group_dict is not JSON ({error}). Write it as {{\"0h\": [\"a1\", \"a2\"], \"2h\": [\"b1\", \"b2\"]}}")
    else:
        order = [s.strip() for item in args.sample_order for s in item.split(",") if s.strip()]
        members = {c: [c] for c in (order or [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])])}
    absent = [s for columns in members.values() for s in columns if s not in table.columns]
    if absent:
        sys.exit(f"Error: these sample columns are not in the table: {', '.join(absent)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    conditions = list(members)
    if len(conditions) < 2:
        sys.exit(f"Error: a line needs at least 2 ordered conditions; found {len(conditions)}.")

    x = np.arange(len(conditions), dtype=float)
    if args.x_values:
        try:
            x = np.array([float(v) for item in args.x_values for v in item.split(",") if v.strip()])
        except ValueError:
            sys.exit(f"Error: --x_values must be numbers, one per condition; got {' '.join(args.x_values)}")
        if len(x) != len(conditions):
            sys.exit(f"Error: --x_values has {len(x)} numbers for {len(conditions)} conditions ({', '.join(conditions)}).")
    if args.log_x and (not args.x_values or (x <= 0).any()):
        sys.exit("Error: --log_x needs --x_values that are all above zero (a zero dose cannot be put on a log axis).")

    wanted = list(dict.fromkeys(p.strip() for item in args.proteins for p in item.split(",") if p.strip()))
    if wanted:
        rows, missing = [], []
        for name in wanted:
            hit = next((i for c in ids for i in table.index[table[c].astype(str).str.lower() == name.lower()]), None)
            if hit is None:
                missing.append(name)
            else:
                rows.append((name, hit))
        if missing:
            sys.exit(f"Error: not found in {', '.join(ids)}: {', '.join(missing)}. The first values there: {', '.join(table[ids[0]].astype(str).head(5))}")
    elif len(table) <= 30:
        rows = [(str(table.at[i, ids[0]]), i) for i in table.index]
    else:
        sys.exit(f"Error: the table has {len(table)} rows; name the ones to plot with --proteins.")
    if args.small_multiples and len(rows) > 30:
        sys.exit(f"Error: {len(rows)} proteins is too many panels for one figure; give 30 or fewer.")
    print(f"Read {Path(args.input).name}: {len(table)} rows; plotting {len(rows)} row(s) over {len(conditions)} conditions: {', '.join(conditions)}")

    columns = [s for c in conditions for s in members[c]]
    values = table[columns].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    records, lines = [], []
    for name, hit in rows:
        points = [values.loc[hit, members[c]].dropna().to_numpy(float) for c in conditions]
        n = np.array([len(p) for p in points])
        mean = np.array([p.mean() if len(p) else np.nan for p in points])
        sd = np.array([p.std(ddof=1) if len(p) > 1 else np.nan for p in points])
        sem = sd / np.sqrt(np.maximum(n, 1))
        shift, divide = 0.0, 1.0
        if args.scale == "first_ratio":
            divide = mean[0]
        elif args.scale == "first_difference":
            shift = mean[0]
        elif args.scale == "max":
            divide = np.nanmax(mean)
        elif args.scale == "zscore":
            shift, divide = np.nanmean(mean), np.nanstd(mean, ddof=1)
        if not np.isfinite(shift) or not np.isfinite(divide) or divide == 0:
            sys.exit(f"Error: cannot scale {name} with --scale {args.scale}: its {'first point' if 'first' in args.scale else 'profile'} is missing, zero or flat.")
        plotted = (mean - shift) / divide
        bar = None if args.error == "none" else (sd if args.error == "sd" else sem) / abs(divide)
        lines.append((name, plotted, bar, [(p - shift) / divide for p in points]))
        for i, c in enumerate(conditions):
            records.append({"protein": name, "condition": c, "x": x[i], "n": n[i], "mean": mean[i], "sd": sd[i], "sem": sem[i],
                            "plotted": plotted[i], "plotted_error": bar[i] if bar is not None else np.nan})

    ylabel = args.ylabel or {"none": "abundance", "first_ratio": f"relative to {conditions[0]}", "first_difference": f"change from {conditions[0]}",
                             "max": "fraction of maximum", "zscore": "z-score"}[args.scale]
    replicated = any(len(members[c]) > 1 for c in conditions)

    def draw(ax, line, colour, width=2.0):
        name, plotted, bar, points = line
        seen = np.isfinite(plotted)
        ax.plot(x[seen], plotted[seen], color=colour, linewidth=width, marker="o", markersize=5 if width > 1 else 0, label=name, zorder=3)
        if bar is not None and replicated:
            ax.errorbar(x[seen], plotted[seen], yerr=np.nan_to_num(bar[seen]), fmt="none", ecolor=colour, capsize=3, linewidth=1, zorder=2)
        if args.show_points and replicated:
            for xi, p in zip(x, points):
                ax.scatter(np.full(len(p), xi), p, s=12, color=colour, alpha=0.5, edgecolor="none", zorder=2)

    def dress(ax):
        if args.log_x:
            ax.set_xscale("log")
        long = max(map(len, conditions)) > 4
        ax.set_xticks(x, conditions, rotation=40 if long else 0, ha="right" if long else "center")
        ax.minorticks_off()
        ax.spines[["top", "right"]].set_visible(False)
        if args.scale in ("first_difference", "zscore"):
            ax.axhline(0, color="#e7e7e7", linewidth=0.8, zorder=1)

    if args.small_multiples:
        wide = min(4, len(lines))
        tall = int(np.ceil(len(lines) / wide))
        fig, axes = plt.subplots(tall, wide, figsize=(3.2 * wide, 2.8 * tall), squeeze=False)
        for line, ax in zip(lines, axes.flat):
            draw(ax, line, COLOURS[0])
            dress(ax)
            ax.set_title(line[0], fontsize=10)
        for ax in axes.flat[len(lines):]:
            ax.set_visible(False)
        for row in axes:
            row[0].set_ylabel(ylabel)
        for ax in axes[-1]:
            ax.set_xlabel(args.xlabel)
        if args.title:
            fig.suptitle(args.title)
    else:
        fig, ax = plt.subplots(figsize=(max(4.6, 0.55 * len(conditions) + 3.2), 4.2))
        many = len(lines) > 8             # more lines than colours that can be told apart: one colour, no legend
        if many:
            print(f"{len(lines)} lines: drawn in one colour without a legend; use --small_multiples to name each")
        for i, line in enumerate(lines):
            draw(ax, line, COLOURS[0] if many else COLOURS[i], 0.8 if many else 2.0)
        dress(ax)
        ax.set_xlabel(args.xlabel)
        ax.set_ylabel(ylabel)
        ax.set_title(args.title or (lines[0][0] if len(lines) == 1 else ""))
        if 1 < len(lines) <= 8:
            ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
    fig.tight_layout()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "profile_line_plot.png", dpi=200)
    plt.close(fig)
    pd.DataFrame(records).to_csv(out / "profile_line_plot_values.csv", index=False)
    print(f"Scale: {args.scale}; error bars: {args.error if replicated else 'none (one sample per condition)'}; "
          f"wrote to {out.name}: profile_line_plot.png, profile_line_plot_values.csv")


if __name__ == "__main__":
    main()
