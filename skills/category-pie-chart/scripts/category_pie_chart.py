#!/usr/bin/env python3
"""Pie, donut or bar chart of how many rows (or how much summed value) fall in each category of a column."""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
INK, GREY, MUTED = "#191919", "#666666", "#b5b5b5"
MAX_PANELS = 12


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


def need(table, column):
    if column not in table.columns:
        sys.exit(f"Error: the table has no column '{column}'. Its columns: {', '.join(map(str, table.columns[:15]))}")


def into_ranges(values, edges, column):
    """Numbers to ranges: edges 10, 50 give '< 10', '10 to 50', '>= 50'. Returns the labels and their order."""
    numbers = pd.to_numeric(values, errors="coerce")
    if numbers.notna().sum() == 0:
        sys.exit(f"Error: --bins needs numbers, and column '{column}' holds none.")
    names = [f"< {edges[0]:g}"] + [f"{a:g} to {b:g}" for a, b in zip(edges, edges[1:])] + [f">= {edges[-1]:g}"]
    cut = pd.cut(numbers, [-np.inf, *edges, np.inf], right=False, labels=names)
    return cut.astype(object), names


def tally(frame, value, top_n, min_percent, other, order):
    """Count (or sum) per category, largest first, the small ones merged into `other`."""
    totals = frame.groupby("category", sort=False)[value].sum() if value else frame["category"].value_counts()
    totals = totals.reindex([n for n in order if n in totals.index]) if order else totals.sort_values(ascending=False, kind="stable")
    total = totals.sum()
    if not order:
        small = [name for rank, (name, amount) in enumerate(totals.items())
                 if rank >= top_n or (total > 0 and 100 * amount / total < min_percent)]
        if len(small) > 1 or (small and other in totals.index):
            merged = totals[small].sum() + (totals[other] if other in totals.index and other not in small else 0)
            totals = totals.drop(index=list({*small, other} & set(totals.index)))
            totals[other] = merged
    return totals, total


def draw(ax, totals, kind, other, colours, measure):
    names, amounts = list(totals.index), totals.to_numpy(float)
    shares = 100 * amounts / amounts.sum() if amounts.sum() > 0 else amounts * 0
    if kind == "bar":
        y = np.arange(len(names))[::-1]
        ax.barh(y, amounts, color=[colours[n] for n in names], height=0.7)
        for yi, amount, share in zip(y, amounts, shares):
            ax.text(amount, yi, f" {amount:g} ({share:.1f}%)", va="center", fontsize=8, color=INK)
        ax.set_yticks(y, names, fontsize=8)
        ax.set_xlabel(measure, color=GREY)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#c2c2c2")
        ax.tick_params(colors=GREY)
        ax.margins(x=0.25)
        return
    wedges, _ = ax.pie(amounts, colors=[colours[n] for n in names], startangle=90, counterclock=False,
                       wedgeprops={"edgecolor": "white", "linewidth": 2, "width": 0.42 if kind == "donut" else 1})
    for wedge, share in zip(wedges, shares):
        if share >= 4:      # a thin slice has no room for a number; the legend carries it
            angle = np.deg2rad((wedge.theta1 + wedge.theta2) / 2)
            radius = 0.79 if kind == "donut" else 0.65
            ax.text(radius * np.cos(angle), radius * np.sin(angle), f"{share:.0f}%", ha="center", va="center",
                    fontsize=8, color="#0b0b0b" if wedge.get_facecolor()[:3] == matplotlib.colors.to_rgb(PALETTE[3]) else "white")
    if kind == "donut":
        ax.text(0, 0, f"{amounts.sum():g}", ha="center", va="center", fontsize=13, color=INK)
    ax.legend(wedges, [f"{n}: {a:g} ({s:.1f}%)" for n, a, s in zip(names, amounts, shares)], fontsize=8, frameon=False,
              loc="center left", bbox_to_anchor=(1.0, 0.5))


def main():
    parser = argparse.ArgumentParser(description="Pie, donut or bar chart of categories")
    parser.add_argument("--input", required=True)
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--category", required=True, help="Column holding the category of each row")
    parser.add_argument("--value", help="Numeric column to sum per category instead of counting rows")
    parser.add_argument("--kind", default="auto", choices=["auto", "pie", "donut", "bar"])
    parser.add_argument("--top_n", type=int, default=8, help="Keep this many largest categories; the rest become 'other'")
    parser.add_argument("--min_percent", type=float, default=0.0, help="Categories under this percent become 'other'")
    parser.add_argument("--other_label", default="other")
    parser.add_argument("--separator", help="Split cells holding several categories on this text, counting the row in each")
    parser.add_argument("--bins", nargs="+", help="Edges that cut a numeric category column into ranges")
    parser.add_argument("--drop_missing", action="store_true", help="Leave out rows with no category instead of counting them")
    parser.add_argument("--missing_label", default="not annotated")
    parser.add_argument("--split_by", help="Column of samples or groups: one chart per value")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"{Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    for column in filter(None, (args.category, args.value, args.split_by)):
        need(table, column)
    if args.top_n < 1:
        sys.exit("Error: --top_n must be 1 or more.")

    frame = pd.DataFrame({"category": table[args.category]})
    order = None
    if args.bins:
        try:
            edges = sorted(float(v) for v in pieces(args.bins))
        except ValueError as e:
            sys.exit(f"Error: --bins must be numbers ({e}).")
        frame["category"], order = into_ranges(frame["category"], edges, args.category)
    if args.value:
        frame[args.value] = pd.to_numeric(table[args.value], errors="coerce")
        if frame[args.value].notna().sum() == 0:
            sys.exit(f"Error: --value column '{args.value}' holds no numbers.")
        if (frame[args.value] < 0).any():
            sys.exit(f"Error: --value column '{args.value}' has negative numbers, which cannot be shares of a whole.")
        frame[args.value] = frame[args.value].fillna(0)
    if args.split_by:
        frame["panel"] = table[args.split_by].astype(str)

    text = frame["category"].astype(object).where(frame["category"].notna(), "").astype(str).str.strip()
    if args.separator:
        frame["category"] = text.str.split(args.separator, regex=False)
        frame = frame.explode("category")
        text = frame["category"].str.strip()
    missing = text.eq("") | text.str.lower().isin(["nan", "none"])
    print(f"{int(missing.sum())} of {len(frame)} entries have no category" + (" and are left out" if args.drop_missing else f", counted as '{args.missing_label}'"))
    frame["category"] = text.where(~missing, args.missing_label)
    if args.drop_missing:
        frame = frame[~missing]
    if order:
        order = order + [args.missing_label]
    if frame.empty:
        sys.exit(f"Error: column '{args.category}' has no category in any row.")

    panels = list(dict.fromkeys(frame["panel"])) if args.split_by else [None]
    if len(panels) > MAX_PANELS:
        sys.exit(f"Error: --split_by column '{args.split_by}' has {len(panels)} values; at most {MAX_PANELS} charts are drawn.")
    measure = f"sum of {args.value}" if args.value else "count"
    # With several charts the same categories are kept in each, chosen on the whole table, so a colour means one thing.
    overall, _ = tally(frame, args.value, args.top_n, args.min_percent, args.other_label, order)
    kept = set(overall.index)
    results, rows = [], []
    for panel in panels:
        part = frame if panel is None else frame[frame["panel"] == panel]
        if panel is None:
            totals, total = overall, overall.sum()
        else:
            part = part.assign(category=part["category"].where(part["category"].isin(kept), args.other_label))
            totals, total = tally(part, args.value, len(kept), 0, args.other_label, list(overall.index))
        results.append((panel, totals))
        for name, amount in totals.items():
            rows.append({**({args.split_by: panel} if panel is not None else {}), "category": name, measure.replace(" ", "_"): amount,
                         "percent": round(100 * amount / total, 2) if total else 0.0})

    names = list(overall.index)
    colours = {}
    free = iter(PALETTE)
    for name in names:
        colours[name] = MUTED if name in (args.other_label, args.missing_label) else next(free, MUTED)
    if sum(c != MUTED for c in colours.values()) < sum(n not in (args.other_label, args.missing_label) for n in names):
        print(f"More than {len(PALETTE)} categories are shown; those past the eighth are drawn grey. Lower --top_n to avoid this.")

    kind = args.kind
    if kind == "auto":
        kind = "bar" if len(names) > 8 else "pie"
    columns = min(len(results), 3)
    lines = -(-len(results) // columns)
    width = 6.5 if kind == "bar" else 6.2
    height = max(2.6, 0.32 * len(names) + 1.2) if kind == "bar" else 3.8
    fig, axes = plt.subplots(lines, columns, figsize=(width * columns, height * lines), squeeze=False)
    for ax in axes.flat[len(results):]:
        ax.set_axis_off()
    for ax, (panel, totals) in zip(axes.flat, results):
        draw(ax, totals, kind, args.other_label, colours, measure)
        if panel is not None:
            ax.set_title(str(panel), fontsize=10, color=INK)
    if args.title:
        fig.suptitle(args.title, color=INK)
    fig.tight_layout()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "category_chart.png", dpi=200, bbox_inches="tight")
    counts = pd.DataFrame(rows)
    counts.to_csv(out / "category_counts.csv", index=False)
    print(f"{kind} chart of {measure} per '{args.category}': {len(names)} categories shown" + (f", {len(results)} charts" if args.split_by else ""))
    for name, amount in overall.items():
        print(f"  {name}: {amount:g}")
    print("Wrote category_chart.png, category_counts.csv")


if __name__ == "__main__":
    main()
