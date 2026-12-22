#!/usr/bin/env python3
"""Bar chart of abundance per group, or of fold change per comparison, for chosen proteins.

Abundance bars are group means with SD (n - 1) or SEM (SD / sqrt(n)) error bars; missing values
are left out. Stacked bars put the proteins' means on top of each other within a group; the
percent form divides each by the group's total. Fold-change bars are the values of the named
columns as they stand in the table.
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
FC_COLUMNS = ["log2FC", "log2FoldChange", "logFC", "log2_fold_change"]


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
    parser = argparse.ArgumentParser(description="Bar chart of abundance per group or of fold change per comparison")
    parser.add_argument("--input", required=True, help="Abundance matrix, or a results table with fold-change columns")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--value", default="abundance", choices=["abundance", "fold_change"])
    parser.add_argument("--proteins", nargs="+", default=[], help="Proteins to plot, as written in any identifier column")
    parser.add_argument("--top_n", type=int, default=0, help="Without --proteins: the rows with the largest absolute value (fold change) or mean (abundance)")
    parser.add_argument("--group_dict", default="", help='JSON {"control": ["s1","s2"], "treated": ["s3","s4"]}; without it each sample is a bar')
    parser.add_argument("--fc_columns", nargs="+", default=[], help="Fold-change (or score) columns, one per comparison")
    parser.add_argument("--layout", default="grouped", choices=["grouped", "stacked", "percent"])
    parser.add_argument("--error", default="sd", choices=["sd", "sem", "none"])
    parser.add_argument("--show_points", action="store_true", help="Draw the individual samples over the bars")
    parser.add_argument("--sort", action="store_true", help="Order the proteins by value, largest first")
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns, space-separated")
    parser.add_argument("--log2", action="store_true", help="Take log2 of the abundances first (zeros and negatives become missing)")
    parser.add_argument("--ylabel", default="")
    parser.add_argument("--title", default="")
    parser.add_argument("--seed", type=int, default=0, help="For the sideways jitter of the points")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in args.id_columns.replace(",", " ").split() if c in table.columns]
    if not ids:
        sys.exit(f"Error: none of the identifier columns '{args.id_columns}' is in the table. Its columns: {', '.join(map(str, table.columns[:20]))}")

    # The series: groups of samples (abundance) or columns of fold changes.
    if args.value == "fold_change":
        series = [c.strip() for item in args.fc_columns for c in item.split(",") if c.strip()] or [c for c in FC_COLUMNS if c in table.columns][:1]
        absent = [c for c in series if c not in table.columns]
        if absent or not series:
            sys.exit(f"Error: no fold-change column {'named ' + ', '.join(absent) if absent else 'found (looked for ' + ', '.join(FC_COLUMNS) + ')'}; "
                     f"name them with --fc_columns. The columns: {', '.join(map(str, table.columns[:20]))}")
        if args.layout != "grouped":
            sys.exit(f"Error: --layout {args.layout} is for abundances; fold changes of both signs cannot be stacked.")
        members = {c: [c] for c in series}
    else:
        if args.group_dict:
            try:
                members = json.loads(args.group_dict)
            except ValueError as error:
                sys.exit(f"Error: --group_dict is not JSON ({error}). Write it as {{\"control\": [\"s1\", \"s2\"], \"treated\": [\"s3\", \"s4\"]}}")
        else:
            members = {c: [c] for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])}
        absent = [s for columns in members.values() for s in columns if s not in table.columns]
        if absent or not members:
            sys.exit(f"Error: {'--group_dict names columns the table does not have: ' + ', '.join(absent) if absent else 'no numeric sample columns found'}. "
                     f"The columns: {', '.join(map(str, table.columns[:20]))}")
        series = list(members)
    columns = [s for name in series for s in members[name]]
    values = table[columns].apply(pd.to_numeric, errors="coerce").replace([np.inf, -np.inf], np.nan)
    if args.log2 and args.value == "abundance":
        values = np.log2(values.where(values > 0))

    # The rows: the proteins named, or the top ones.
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
    else:
        size = values[members[series[0]]].mean(axis=1)
        size = (size.abs() if args.value == "fold_change" else size).dropna().sort_values(ascending=False)
        if not args.top_n and len(size) > 40:
            sys.exit(f"Error: the table has {len(size)} rows; name the ones to plot with --proteins, or take the largest with --top_n.")
        rows = [(str(table.at[i, ids[0]]), i) for i in (size.index[:args.top_n] if args.top_n else sorted(size.index))]
        repeated = pd.Series([name for name, _ in rows]).duplicated(keep=False).tolist()
        rows = [(f"{name} (row {i + 1})" if again else name, i) for (name, i), again in zip(rows, repeated)]
    if not rows:
        sys.exit("Error: no rows to plot.")
    print(f"Read {Path(args.input).name}: {len(table)} rows; plotting {len(rows)} row(s) over {len(series)} {'comparison(s)' if args.value == 'fold_change' else 'group(s)'}")

    records = []
    for name, hit in rows:
        for s in series:
            numbers = values.loc[hit, members[s]].to_numpy(float)
            numbers = numbers[~np.isnan(numbers)]
            sd = numbers.std(ddof=1) if len(numbers) > 1 else np.nan
            records.append({"protein": name, "group": s, "n": len(numbers), "mean": numbers.mean() if len(numbers) else np.nan,
                            "sd": sd, "sem": sd / np.sqrt(len(numbers)) if len(numbers) > 1 else np.nan})
    bars = pd.DataFrame(records)
    if args.sort:
        first = bars[bars["group"] == series[0]].sort_values("mean", ascending=False)["protein"].tolist()
        rows = sorted(rows, key=lambda r: first.index(r[0]))
    names = [name for name, _ in rows]
    mean = bars.pivot(index="protein", columns="group", values="mean").loc[names, series]
    spread = None if args.error == "none" or args.value == "fold_change" else bars.pivot(index="protein", columns="group", values=args.error).loc[names, series]

    rng = np.random.default_rng(args.seed)
    stacked = args.layout in ("stacked", "percent")
    if stacked:
        if (mean.fillna(0) < 0).to_numpy().any():
            sys.exit("Error: stacked bars need non-negative values, and some means are negative (log ratios?). Use --layout grouped.")
        if len(names) > 8:
            sys.exit(f"Error: {len(names)} proteins cannot be told apart in one stack; give 8 or fewer, or use --layout grouped.")
        shown = mean.fillna(0)
        if args.layout == "percent":
            shown = 100 * shown / shown.sum(axis=0)
            bars["percent"] = [shown.at[p, g] for p, g in zip(bars["protein"], bars["group"])]
        fig, ax = plt.subplots(figsize=(max(3.6, 0.7 * len(series) + 2.4), 4.2))
        bottom = np.zeros(len(series))
        for i, name in enumerate(names):
            ax.bar(range(len(series)), shown.loc[name], bottom=bottom, width=0.6, color=COLOURS[i], edgecolor="white", linewidth=1.2, label=name)
            bottom += shown.loc[name].to_numpy()
        ax.set_xticks(range(len(series)), series, rotation=30 if max(map(len, series)) > 6 else 0, ha="right" if max(map(len, series)) > 6 else "center")
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(handles[::-1], labels[::-1], frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
        default_label = "share of the total (%)" if args.layout == "percent" else "abundance"
    else:
        single = len(names) == 1 or len(series) == 1      # one bar per tick: no legend needed
        if not single and len(series) > 8:
            sys.exit(f"Error: {len(series)} bars per protein cannot be told apart by colour; group the samples with --group_dict or plot one protein.")
        width = 0.8 / (1 if len(series) == 1 else len(series))
        ticks, labels = [], []
        fig, ax = plt.subplots(figsize=(max(3.6, 0.42 * len(names) * len(series) + 2.0), 4.2))
        for i, (name, hit) in enumerate(rows):
            for j, s in enumerate(series):
                x = i + (j - (len(series) - 1) / 2) * width
                colour = COLOURS[0] if len(series) == 1 or (len(names) == 1 and len(series) > 8) else COLOURS[j % 8]
                ax.bar(x, mean.at[name, s], width=width * 0.9, color=colour, edgecolor="white", linewidth=1.2, label=s if i == 0 else None, zorder=2)
                if spread is not None and np.isfinite(spread.at[name, s]):
                    ax.errorbar(x, mean.at[name, s], yerr=spread.at[name, s], color="#333333", capsize=3, linewidth=1, zorder=3)
                if args.show_points and args.value == "abundance" and len(members[s]) > 1:
                    points = values.loc[hit, members[s]].dropna().to_numpy(float)
                    ax.scatter(x + rng.uniform(-width * 0.2, width * 0.2, len(points)), points, s=14, color="#333333", edgecolor="white", linewidth=0.4, zorder=4)
                if len(names) == 1:
                    ticks.append(x)
                    labels.append(s)
            if len(names) > 1:
                ticks.append(i)
                labels.append(name)
        long = max(map(len, labels)) > 6
        ax.set_xticks(ticks, labels, rotation=40 if long else 0, ha="right" if long else "center", fontsize=8 if len(ticks) > 12 else 10)
        ax.axhline(0, color="#555555", linewidth=0.8)
        if not single:
            ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.0, 0.5))
        default_label = (series[0] if len(series) == 1 else "log2 fold change") if args.value == "fold_change" else ("log2 abundance" if args.log2 else "abundance")
        if spread is not None:
            default_label += f" (mean ± {args.error.upper()})"
    ax.set_ylabel(args.ylabel or default_label)
    ax.set_title(args.title or (names[0] if len(names) == 1 else ""))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "abundance_barplot.png", dpi=200)
    plt.close(fig)
    if args.value == "fold_change":
        bars = bars.rename(columns={"group": "comparison", "mean": "value"})[["protein", "comparison", "value"]]
    bars.to_csv(out / "abundance_barplot_values.csv", index=False)
    print(f"{args.layout} bar chart of {args.value.replace('_', ' ')}; wrote to {out.name}: abundance_barplot.png, abundance_barplot_values.csv")


if __name__ == "__main__":
    main()
