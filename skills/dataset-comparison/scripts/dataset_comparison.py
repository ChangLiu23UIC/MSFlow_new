#!/usr/bin/env python3
"""Compare the fold changes of two results tables that share an identifier (protein vs mRNA,
two comparisons, own data vs published): correlation, regression line, quadrant counts.

Pearson, Spearman and the least-squares line are scipy's. With more than two tables a matrix of
pairwise correlations is written as well.
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

PADJ_NAMES = ["adj_p_value", "padj", "adj.P.Val", "FDR", "q_value", "qvalue"]
QUADRANTS = ["up_up", "down_down", "up_down", "down_up", "only_first", "only_other", "unchanged"]
COLOURS = {"up_up": "#c0392b", "down_down": "#2c6fb0", "up_down": "#e69f00", "down_up": "#8e44ad",
           "only_first": "#7fb77e", "only_other": "#5fb3b3", "unchanged": "#c8c8c8"}


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def split_list(values):
    return [v.strip() for item in values or [] for v in str(item).split(",") if v.strip()]


def load(path, id_column, value_column, args, padj_column=None):
    """One table as a frame indexed by identifier, with `value` and, if the table has one, `padj`."""
    table = read_table(path)
    for name, what in ((id_column, "the shared identifier"), (value_column, "the values to compare")):
        if name not in table.columns:
            sys.exit(f"Error: {Path(path).name} has no column '{name}' for {what}. "
                     f"Its columns: {', '.join(map(str, table.columns[:15]))}")
    ids = table[id_column].astype(str).str.strip()
    if args.ignore_case:
        ids = ids.str.upper()
    frame = pd.DataFrame({"id": ids, "value": pd.to_numeric(table[value_column], errors="coerce")})
    padj = padj_column if padj_column in table.columns else next((c for c in PADJ_NAMES if c in table.columns), None)
    if padj:
        frame["padj"] = pd.to_numeric(table[padj], errors="coerce")
    if args.log2:
        frame["value"] = np.log2(frame["value"].where(frame["value"] > 0))
    frame = frame[frame["value"].notna() & table[id_column].notna().values & (frame["id"] != "")]
    repeated = int(frame["id"].duplicated().sum())
    if repeated and args.duplicates == "error":
        sys.exit(f"Error: '{id_column}' has {repeated} repeated values in {Path(path).name}. Use --duplicates mean or first, or join on another column.")
    frame = frame.groupby("id", sort=False).mean() if args.duplicates == "mean" else frame.drop_duplicates("id").set_index("id")
    print(f"{Path(path).name}: {len(table)} rows, {len(frame)} identifiers with a number in '{value_column}'"
          + (f" ({repeated} repeated identifiers: {args.duplicates})" if repeated else ""))
    return frame


def changed(frame, side, threshold, args):
    """+1 up, -1 down, 0 not changed, for one table's column of the joined frame."""
    value = frame[f"value_{side}"]
    passes = value.abs() >= threshold
    if args.padj_threshold is not None:
        if f"padj_{side}" not in frame.columns:
            sys.exit(f"Error: --padj_threshold was given but the {side} table has no adjusted p-value column "
                     f"('{args.padj_column}' or one of {', '.join(PADJ_NAMES)}).")
        passes &= frame[f"padj_{side}"] <= args.padj_threshold
    return (np.sign(value) * passes).astype(int)


def main():
    parser = argparse.ArgumentParser(description="Compare fold changes between two results tables joined on a shared identifier")
    parser.add_argument("--input", required=True, help="First results table (x axis)")
    parser.add_argument("--input_other", required=True, help="Second results table (y axis)")
    parser.add_argument("--input_more", nargs="+", help="Further tables, for the correlation matrix")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--id_column", default="Gene", help="Identifier column shared by the tables")
    parser.add_argument("--id_column_other", help="Identifier column of the second table, if named differently")
    parser.add_argument("--logfc_column", default="log2FC", help="Numeric column to compare")
    parser.add_argument("--logfc_column_other", help="That column in the second table, if named differently")
    parser.add_argument("--label", help="Name of the first dataset on the plot (default: its file name)")
    parser.add_argument("--label_other", help="Name of the second dataset")
    parser.add_argument("--fc_threshold", type=float, default=1.0, help="Absolute value from which a protein counts as changed")
    parser.add_argument("--fc_threshold_other", type=float, default=None, help="Threshold for the second table (default: the same)")
    parser.add_argument("--padj_column", default="adj_p_value")
    parser.add_argument("--padj_threshold", type=float, default=None, help="Also require this adjusted p-value in a table for a change to count")
    parser.add_argument("--correlation_method", default="pearson", choices=["pearson", "spearman"])
    parser.add_argument("--duplicates", default="mean", choices=["mean", "first", "error"])
    parser.add_argument("--ignore_case", action="store_true", help="Match identifiers without regard to letter case")
    parser.add_argument("--log2", action="store_true", help="Take log2 of the compared columns first (abundances, counts)")
    parser.add_argument("--label_top", type=int, default=0, help="Name this many points farthest from the origin on the scatter")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    id_other = args.id_column_other or args.id_column
    value_other = args.logfc_column_other or args.logfc_column
    more = split_list(args.input_more)
    paths = [args.input, args.input_other] + more
    labels = [args.label or Path(args.input).stem, args.label_other or Path(args.input_other).stem] + [Path(p).stem for p in more]
    if len(set(labels)) < len(labels):       # two files of the same name from different folders
        labels = [f"{name}_{n + 1}" for n, name in enumerate(labels)]
    first = load(args.input, args.id_column, args.logfc_column, args, args.padj_column)
    other = load(args.input_other, id_other, value_other, args, args.padj_column)
    joined = first.add_suffix("_first").join(other.add_suffix("_other"), how="inner")
    if len(joined) < 3:
        sys.exit(f"Error: only {len(joined)} identifiers are in both tables, too few to compare. '{args.id_column}' holds for example "
                 f"'{first.index[0] if len(first) else ''}' in the first and '{id_other}' holds '{other.index[0] if len(other) else ''}' "
                 "in the second; they must be the same kind of identifier (try --ignore_case for mouse against human symbols).")
    x, y = joined["value_first"], joined["value_other"]
    if x.nunique() < 2 or y.nunique() < 2:
        sys.exit("Error: one of the compared columns has the same value for every shared identifier, so no correlation can be computed.")

    threshold_other = args.fc_threshold if args.fc_threshold_other is None else args.fc_threshold_other
    a, b = changed(joined, "first", args.fc_threshold, args), changed(joined, "other", threshold_other, args)
    names = {(1, 1): "up_up", (-1, -1): "down_down", (1, -1): "up_down", (-1, 1): "down_up", (0, 0): "unchanged"}
    joined["quadrant"] = [names.get((i, j), "only_first" if i else "only_other") for i, j in zip(a, b)]

    pearson, spearman, line = stats.pearsonr(x, y), stats.spearmanr(x, y), stats.linregress(x, y)
    both = joined["quadrant"].isin(["up_up", "down_down", "up_down", "down_up"])
    same = joined["quadrant"].isin(["up_up", "down_down"])
    summary = {"first": labels[0], "other": labels[1], "n_first": len(first), "n_other": len(other), "n_shared": len(joined),
               "pearson_r": pearson.statistic, "pearson_p": pearson.pvalue, "spearman_rho": spearman.statistic, "spearman_p": spearman.pvalue,
               "slope": line.slope, "intercept": line.intercept, "r_squared": line.rvalue ** 2, "slope_stderr": line.stderr,
               "n_same_sign": int((np.sign(x) == np.sign(y)).sum()), "percent_same_sign": 100 * float((np.sign(x) == np.sign(y)).mean()),
               "n_changed_in_both": int(both.sum()), "n_concordant": int(same.sum()),
               "percent_concordant_of_changed_in_both": 100 * same.sum() / both.sum() if both.sum() else np.nan}

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    table = joined.rename(columns={"value_first": f"{args.logfc_column}_{labels[0]}", "value_other": f"{value_other}_{labels[1]}",
                                   "padj_first": f"adj_p_value_{labels[0]}", "padj_other": f"adj_p_value_{labels[1]}"}).rename_axis(args.id_column).reset_index()
    table.to_csv(out / "comparison_table.csv", index=False)
    pd.DataFrame([summary]).to_csv(out / "comparison_stats.csv", index=False)
    tally = joined["quadrant"].value_counts().reindex(QUADRANTS, fill_value=0)
    meaning = {"up_up": "concordant", "down_down": "concordant", "up_down": "discordant", "down_up": "discordant",
               "only_first": "changed in first only", "only_other": "changed in other only", "unchanged": "changed in neither"}
    pd.DataFrame({"quadrant": QUADRANTS, "meaning": [meaning[q] for q in QUADRANTS], "n": tally.values,
                  "percent": 100 * tally.values / len(joined)}).to_csv(out / "quadrant_counts.csv", index=False)
    written = ["comparison_table.csv", "comparison_stats.csv", "quadrant_counts.csv"]
    for quadrant in QUADRANTS[:6]:
        if tally[quadrant]:
            table[table["quadrant"] == quadrant].to_csv(out / f"quadrant_{quadrant}.csv", index=False)
            written.append(f"quadrant_{quadrant}.csv")

    fig, ax = plt.subplots(figsize=(6, 6))
    for quadrant in reversed(QUADRANTS):
        part = joined[joined["quadrant"] == quadrant]
        if len(part):
            ax.scatter(part["value_first"], part["value_other"], s=10, color=COLOURS[quadrant], alpha=0.75, lw=0, label=f"{quadrant} ({len(part)})")
    ends = np.array([x.min(), x.max()])
    ax.plot(ends, line.intercept + line.slope * ends, color="black", lw=1.2)
    for value in (args.fc_threshold, -args.fc_threshold):
        ax.axvline(value, color="grey", lw=0.6, ls="--")
    for value in (threshold_other, -threshold_other):
        ax.axhline(value, color="grey", lw=0.6, ls="--")
    if args.label_top > 0:
        far = (x ** 2 + y ** 2).sort_values(ascending=False).index[:args.label_top]
        for name in far:
            ax.annotate(str(name), (x[name], y[name]), fontsize=6, xytext=(2, 2), textcoords="offset points")
    unit = "log2 " if args.log2 else ""
    ax.set_xlabel(f"{unit}{args.logfc_column}, {labels[0]}")
    ax.set_ylabel(f"{unit}{value_other}, {labels[1]}")
    ax.set_title(args.title or f"n = {len(joined)}, Pearson r = {pearson.statistic:.3f}, Spearman rho = {spearman.statistic:.3f}\n"
                               f"y = {line.slope:.3f} x + {line.intercept:.3f}", fontsize=9)
    ax.legend(frameon=False, fontsize=7, loc="best")
    fig.savefig(out / "comparison_scatter.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    written.append("comparison_scatter.png")
    print(f"{len(joined)} shared identifiers: Pearson r {pearson.statistic:.3f} (p {pearson.pvalue:.3g}), Spearman rho {spearman.statistic:.3f}, "
          f"slope {line.slope:.3f}; changed in both {int(both.sum())}, of which concordant {int(same.sum())}")

    if more:
        columns = {labels[0]: first["value"], labels[1]: other["value"]}
        for path, name in zip(more, labels[2:]):
            columns[name] = load(path, args.id_column, args.logfc_column, args)["value"]
        wide = pd.DataFrame(columns)
        matrix = wide.corr(method=args.correlation_method, min_periods=3)
        shared = wide.notna().astype(int).T @ wide.notna().astype(int)
        matrix.rename_axis("dataset").to_csv(out / "correlation_matrix.csv")
        shared.rename_axis("dataset").to_csv(out / "correlation_matrix_n.csv")
        fig, ax = plt.subplots(figsize=(1.1 * len(labels) + 2.5, 1.1 * len(labels) + 1.5))
        image = ax.imshow(matrix.values, cmap="RdBu_r", vmin=-1, vmax=1)
        ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right", fontsize=8)
        ax.set_yticks(range(len(labels)), labels, fontsize=8)
        for i in range(len(labels)):
            for j in range(len(labels)):
                if not np.isnan(matrix.values[i, j]):
                    ax.text(j, i, f"{matrix.values[i, j]:.2f}", ha="center", va="center", fontsize=8)
        fig.colorbar(image, ax=ax, label=f"{args.correlation_method.capitalize()} correlation", shrink=0.8)
        fig.savefig(out / "correlation_matrix.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        written += ["correlation_matrix.csv", "correlation_matrix_n.csv", "correlation_matrix.png"]
    print(f"Wrote to {out}: {', '.join(written)}")


if __name__ == "__main__":
    main()
