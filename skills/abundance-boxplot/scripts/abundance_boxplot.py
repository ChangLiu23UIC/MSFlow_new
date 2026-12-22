#!/usr/bin/env python3
"""Box, violin or dot plot of abundance per group for chosen proteins, or of all values per sample.

Boxes are Tukey's: the box spans the quartiles, the line is the median, whiskers reach the last
value within 1.5 interquartile ranges. The dot plot shows every sample with the group mean and
its SD or SEM (SD with n - 1; SEM = SD / sqrt(n)). Significance marks are read from a results
table, never computed here.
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
P_COLUMNS = ["adj_p_value", "padj", "adj.P.Val", "q_value", "p_value", "pvalue", "P.Value"]


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def mark(p, how):
    if how == "p_value":
        return f"p = {p:.2g}"
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def draw(ax, sets, kind, error, show_points, rng, colours):
    """One box, violin or dot column per entry of `sets` (arrays of values) at x = 0, 1, ..."""
    for x, (values, colour) in enumerate(zip(sets, colours)):
        values = values[~np.isnan(values)]
        if not len(values):
            continue
        if kind == "violin" and len(values) >= 3 and np.ptp(values) > 0:
            body = ax.violinplot(values, positions=[x], widths=0.7, showextrema=False)["bodies"][0]
            body.set_facecolor(colour)
            body.set_edgecolor(colour)
            body.set_alpha(0.35)
            ax.hlines(np.median(values), x - 0.18, x + 0.18, color=colour, linewidth=2, zorder=3)
        elif kind in ("box", "violin"):
            ax.boxplot(values, positions=[x], widths=0.55, patch_artist=True, showfliers=not show_points, manage_ticks=False,
                       boxprops={"facecolor": colour + "40", "edgecolor": colour}, medianprops={"color": colour, "linewidth": 2},
                       whiskerprops={"color": colour}, capprops={"color": colour},
                       flierprops={"marker": "o", "markersize": 3, "markerfacecolor": colour, "markeredgecolor": "none"})
        else:
            mean = values.mean()
            spread = values.std(ddof=1) if len(values) > 1 else 0.0
            if error == "sem":
                spread = spread / np.sqrt(len(values))
            ax.errorbar(x, mean, yerr=spread, color="#333333", capsize=4, linewidth=1.2, zorder=4)
            ax.hlines(mean, x - 0.25, x + 0.25, color="#333333", linewidth=2, zorder=4)
        if show_points or kind == "dot":
            ax.scatter(x + rng.uniform(-0.12, 0.12, len(values)), values, s=20, color=colour, edgecolor="white", linewidth=0.5, zorder=3)
    ax.spines[["top", "right"]].set_visible(False)


def main():
    parser = argparse.ArgumentParser(description="Box, violin or dot plot of abundance per group or per sample")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--group_dict", default="", help='JSON {"control": ["s1","s2"], "treated": ["s3","s4"]}, groups in plotting order')
    parser.add_argument("--proteins", nargs="+", default=[], help="Proteins to plot, as written in any identifier column")
    parser.add_argument("--view", default="protein", choices=["protein", "sample"], help="protein = chosen proteins by group; sample = all values of each sample")
    parser.add_argument("--kind", default="box", choices=["box", "violin", "dot"])
    parser.add_argument("--error", default="sd", choices=["sd", "sem"], help="Error bar of the dot plot")
    parser.add_argument("--show_points", action="store_true", help="Draw the individual samples over boxes and violins")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--log2", action="store_true", help="Plot log2 of the values (zeros and negatives become missing)")
    parser.add_argument("--input_results", default="", help="Results table with a p-value per protein, for significance marks")
    parser.add_argument("--p_column", default="", help="p-value column of the results table; default: the first of adj_p_value, padj, p_value, pvalue it has")
    parser.add_argument("--marks", default="stars", choices=["stars", "p_value"])
    parser.add_argument("--ylabel", default="")
    parser.add_argument("--title", default="")
    parser.add_argument("--seed", type=int, default=0, help="For the sideways jitter of the points")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
    groups = {}
    if args.group_dict:
        try:
            groups = json.loads(args.group_dict)
        except ValueError as error:
            sys.exit(f"Error: --group_dict is not JSON ({error}). Write it as {{\"control\": [\"s1\", \"s2\"], \"treated\": [\"s3\", \"s4\"]}}")
        absent = [s for members in groups.values() for s in members if s not in table.columns]
        if absent:
            sys.exit(f"Error: --group_dict names columns the table does not have: {', '.join(absent)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    samples = ([s for members in groups.values() for s in members] if groups
               else [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])])
    if not samples:
        sys.exit(f"Error: no numeric sample columns found. The columns: {', '.join(map(str, table.columns[:20]))}")
    values = table[samples].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    if args.log2:
        values = np.log2(values.where(values > 0))
    ylabel = args.ylabel or ("log2 abundance" if args.log2 else "abundance")
    rng = np.random.default_rng(args.seed)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(samples)} samples" + (f" in {len(groups)} groups" if groups else ""))

    def summarise(numbers):
        numbers = numbers[~np.isnan(numbers)]
        if not len(numbers):
            return {"n": 0}
        sd = numbers.std(ddof=1) if len(numbers) > 1 else np.nan
        q1, median, q3 = np.percentile(numbers, [25, 50, 75])
        return {"n": len(numbers), "mean": numbers.mean(), "sd": sd, "sem": sd / np.sqrt(len(numbers)), "median": median,
                "q1": q1, "q3": q3, "min": numbers.min(), "max": numbers.max()}

    if args.view == "sample":
        group_of = {s: g for g, members in groups.items() for s in members}
        colour_of = {g: COLOURS[i % 8] for i, g in enumerate(groups)}
        sets = [values[s].to_numpy(float) for s in samples]
        fig, ax = plt.subplots(figsize=(max(4.5, 0.45 * len(samples) + 1.8), 4.2))
        draw(ax, sets, args.kind, args.error, args.show_points and len(table) <= 500, rng, [colour_of.get(group_of.get(s), COLOURS[0]) for s in samples])
        ax.set_xticks(range(len(samples)), samples, rotation=60, ha="right", fontsize=8)
        ax.set_ylabel(ylabel)
        ax.set_title(args.title or "Values per sample")
        if groups:
            ax.legend(handles=[plt.Line2D([], [], marker="s", linestyle="", color=c, label=g) for g, c in colour_of.items()],
                      frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
        fig.tight_layout()
        fig.savefig(out / "abundance_boxplot.png", dpi=200)
        plt.close(fig)
        summary = pd.DataFrame([{"sample": s, "group": group_of.get(s, ""), **summarise(v)} for s, v in zip(samples, sets)])
        summary.to_csv(out / "abundance_boxplot_summary.csv", index=False)
        print(f"{args.kind} plot of all values per sample; wrote to {out.name}: abundance_boxplot.png, abundance_boxplot_summary.csv")
        return

    wanted = [p.strip() for item in args.proteins for p in item.split(",") if p.strip()]
    if not wanted:
        sys.exit("Error: name the proteins to plot with --proteins (as written in an identifier column), or use --view sample for all values per sample.")
    if len(groups) < 1:
        sys.exit("Error: --view protein needs --group_dict, the groups whose samples are compared.")
    if not ids:
        sys.exit(f"Error: none of the identifier columns '{args.id_columns}' is in the table. Its columns: {', '.join(map(str, table.columns[:20]))}")
    rows, missing = [], []
    for name in wanted:
        hit = next((i for c in ids for i in table.index[table[c].astype(str).str.lower() == name.lower()]), None)
        if hit is None:
            missing.append(name)
        else:
            rows.append((name, hit))
    if missing:
        sys.exit(f"Error: not found in {', '.join(ids)}: {', '.join(missing)}. The first values there: {', '.join(table[ids[0]].astype(str).head(5))}")
    if len(rows) > 30:
        sys.exit(f"Error: {len(rows)} proteins is too many panels for one figure; give 30 or fewer.")

    marks = {}
    if args.input_results:
        results = read_table(args.input_results)
        key = next((c for c in ids if c in results.columns), None)
        p_column = args.p_column or next((c for c in P_COLUMNS if c in results.columns), None)
        if key is None or p_column not in results.columns:
            sys.exit(f"Error: the results table needs one of the identifier columns ({', '.join(ids)}) and a p-value column "
                     f"('{args.p_column or '/'.join(P_COLUMNS[:5])}'). Its columns: {', '.join(map(str, results.columns[:20]))}")
        pairs = {"group1", "group2"} <= set(results.columns)
        for name, hit in rows:
            found = results[results[key].astype(str) == str(table.at[hit, key])].dropna(subset=[p_column])
            marks[name] = [((r["group1"], r["group2"]) if pairs else None, float(r[p_column])) for _, r in found.iterrows()]
        print(f"Significance marks from {Path(args.input_results).name}, column {p_column}")

    names = list(groups)
    colours = [COLOURS[i % 8] for i in range(len(names))]
    wide = min(4, len(rows))
    tall = int(np.ceil(len(rows) / wide))
    fig, axes = plt.subplots(tall, wide, figsize=(max(2.6, 0.7 * len(names) + 1.2) * wide, 3.6 * tall), squeeze=False)
    long, summary, drawn = [], [], []
    for (name, hit), ax in zip(rows, axes.flat):
        sets = [values.loc[hit, groups[g]].to_numpy(float) for g in names]
        draw(ax, sets, args.kind, args.error, args.show_points, rng, colours)
        for g, numbers in zip(names, sets):
            long += [{"protein": name, "group": g, "sample": s, "value": v} for s, v in zip(groups[g], numbers)]
            summary.append({"protein": name, "group": g, **summarise(numbers)})
        low, high = np.nanmin(np.concatenate(sets)), np.nanmax(np.concatenate(sets))
        step, level = 0.09 * ((high - low) or 1.0), 0
        for pair, p in marks.get(name, []):
            if pair is None and len(names) == 2:
                pair = (names[0], names[1])
            if pair is None:                    # one p for several groups (ANOVA): written over the panel, not on a bracket
                ax.text(0.5, 0.99, mark(p, args.marks), transform=ax.transAxes, ha="center", va="top", fontsize=9, color="#333333")
                drawn.append({"protein": name, "group1": "all", "group2": "all", "p": p, "mark": mark(p, args.marks)})
                continue
            if pair[0] not in names or pair[1] not in names:
                continue
            level += 1
            y = high + step * level
            ax.plot([names.index(pair[0]), names.index(pair[1])], [y, y], color="#333333", linewidth=0.9)
            ax.text((names.index(pair[0]) + names.index(pair[1])) / 2, y, mark(p, args.marks), ha="center", va="bottom", fontsize=9, color="#333333")
            drawn.append({"protein": name, "group1": pair[0], "group2": pair[1], "p": p, "mark": mark(p, args.marks)})
        if level:
            ax.set_ylim(top=high + step * (level + 1.6))
        ax.set_xticks(range(len(names)), names, rotation=30 if max(map(len, names)) > 6 else 0, ha="right" if max(map(len, names)) > 6 else "center")
        ax.set_xlim(-0.6, len(names) - 0.4)
        ax.set_title(name, fontsize=10)
    for ax in axes.flat[len(rows):]:
        ax.set_visible(False)
    for row in axes:
        row[0].set_ylabel(ylabel)
    if args.title:
        fig.suptitle(args.title)
    fig.tight_layout()
    fig.savefig(out / "abundance_boxplot.png", dpi=200)
    plt.close(fig)
    pd.DataFrame(long).to_csv(out / "abundance_boxplot_values.csv", index=False)
    pd.DataFrame(summary).to_csv(out / "abundance_boxplot_summary.csv", index=False)
    if drawn:
        pd.DataFrame(drawn).to_csv(out / "abundance_boxplot_marks.csv", index=False)
    print(f"{args.kind} plot of {len(rows)} protein(s) over {len(names)} groups; wrote to {out.name}: "
          "abundance_boxplot.png, abundance_boxplot_values.csv, abundance_boxplot_summary.csv")


if __name__ == "__main__":
    main()
