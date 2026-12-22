#!/usr/bin/env python3
"""z-score of each log2 fold change against the distribution of all fold changes in the table.

  mean_sd     z = (x - mean) / SD
  median_mad  z = (x - median) / (1.4826 * MAD), the robust form: a few strongly changed
              proteins do not widen the scale they are measured against
  p = 2 * P(Z > |z|) from the standard normal.

This asks "is this fold change unusual among the fold changes of this experiment", so it works
without replicates; it assumes most proteins do not change and that their fold changes are
roughly normal.
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

LOGFC_NAMES = ["log2FC", "log2FoldChange", "logFC", "log2_fold_change", "log2fc", "log2 ratio", "log2_ratio"]
WRITTEN = ["z_score", "p_value", "adj_p_value", "padj", "significant", "direction"]


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def samples(items, table, what):
    found = []
    for item in items or []:
        found += [item] if item in table.columns else [c for c in re.split(r"[,\s]+", item) if c]
    missing = [c for c in found if c not in table.columns]
    if missing:
        sys.exit(f"Error: {what} not in the table: {', '.join(missing)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    return found


def main():
    parser = argparse.ArgumentParser(description="z-score and normal p-value of each fold change against all fold changes")
    parser.add_argument("--input", required=True, help="Table with a log2 fold change column, or a log2 intensity matrix with two groups")
    parser.add_argument("--output", required=True, help="The input table with the z-score columns added (.csv)")
    parser.add_argument("--logfc_col", default=None, help="Column of log2 fold changes (default: log2FC, log2FoldChange, logFC, whichever exists)")
    parser.add_argument("--ratio_is_linear", action="store_true", help="The column holds plain ratios (1 = no change); log2 is taken first")
    parser.add_argument("--group1_samples", nargs="+", default=None, help="No fold change column: reference sample columns of a log2 matrix")
    parser.add_argument("--group2_samples", nargs="+", default=None, help="No fold change column: the other group; log2FC = mean(group2) - mean(group1)")
    parser.add_argument("--method", default="mean_sd", choices=["mean_sd", "median_mad"], help="Centre and scale of the fold change distribution")
    parser.add_argument("--z_threshold", type=float, default=1.96, help="|z| at or above this is significant")
    parser.add_argument("--pvalue_col", default=None, help="An existing p-value column to use as a second cutoff")
    parser.add_argument("--pvalue_threshold", type=float, default=0.05, help="With --pvalue_col: that p-value must be below this as well")
    parser.add_argument("--correction_method", default="fdr_bh", choices=["fdr_bh", "fdr_by", "bonferroni", "holm", "none"], help="For adj_p_value of the z-test")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")

    # An existing p-value column is read before the names this script writes are freed.
    other_p = None
    if args.pvalue_col:
        if args.pvalue_col not in table.columns:
            sys.exit(f"Error: --pvalue_col '{args.pvalue_col}' is not in the table. Its columns: {', '.join(map(str, table.columns[:20]))}")
        other_p = pd.to_numeric(table[args.pvalue_col], errors="coerce").to_numpy(float)

    g1, g2 = samples(args.group1_samples, table, "--group1_samples"), samples(args.group2_samples, table, "--group2_samples")
    column = args.logfc_col or next((c for c in LOGFC_NAMES if c in table.columns), None)
    if args.logfc_col and args.logfc_col not in table.columns:
        sys.exit(f"Error: --logfc_col '{args.logfc_col}' is not in the table. Its columns: {', '.join(map(str, table.columns[:20]))}")
    if g1 and g2 and not args.logfc_col:
        block1 = table[g1].apply(pd.to_numeric, errors="coerce")
        block2 = table[g2].apply(pd.to_numeric, errors="coerce")
        fc = (block2.mean(axis=1) - block1.mean(axis=1)).to_numpy(float)
        print(f"log2FC = mean of {len(g2)} group2 columns - mean of {len(g1)} group1 columns (the matrix is taken to be log2)")
        column = "log2FC"
        if column in table.columns:
            table = table.rename(columns={column: "log2FC_input"})
            print("The input's own log2FC column is kept as log2FC_input")
        table[column] = fc
    elif column:
        fc = pd.to_numeric(table[column], errors="coerce").to_numpy(float)
        if args.ratio_is_linear:
            if (fc[np.isfinite(fc)] <= 0).any():
                sys.exit(f"Error: --ratio_is_linear, but '{column}' has values of zero or below, which have no log2.")
            fc = np.log2(fc)
        elif np.isfinite(fc).any() and np.nanmin(fc) >= 0:
            print(f"Note: no value of '{column}' is negative. If these are plain ratios and not log2, add --ratio_is_linear.")
    else:
        sys.exit("Error: no fold change column found. Name it with --logfc_col, or give --group1_samples and --group2_samples "
                 f"of a log2 matrix. The table's columns: {', '.join(map(str, table.columns[:20]))}")

    ok = np.isfinite(fc)
    if ok.sum() < 3:
        sys.exit(f"Error: '{column}' has {int(ok.sum())} usable numbers; a distribution needs at least 3.")
    if args.method == "mean_sd":
        centre, scale = fc[ok].mean(), fc[ok].std(ddof=1)
    else:
        centre = np.median(fc[ok])
        scale = stats.median_abs_deviation(fc[ok], scale="normal")      # 1.4826 * MAD
    if not scale > 0:
        sys.exit(f"Error: the spread of '{column}' is zero ({args.method}), so no z-score can be formed."
                 + (" More than half of the values are identical; try --method mean_sd." if args.method == "median_mad" else ""))
    z = (fc - centre) / scale
    p = 2 * stats.norm.sf(np.abs(z))
    adjusted = np.full(len(table), np.nan)
    adjusted[ok] = p[ok] if args.correction_method == "none" else multipletests(p[ok], method=args.correction_method)[1]
    significant = np.abs(z) >= args.z_threshold
    if other_p is not None:
        significant &= other_p < args.pvalue_threshold

    clash = [c for c in WRITTEN if c in table.columns]
    if clash:      # the input's own columns of these names are kept, under another name
        table = table.rename(columns={c: f"{c}_input" for c in clash})
        print(f"Columns of the input renamed with _input: {', '.join(clash)}")
    if args.ratio_is_linear:
        table["log2FC_from_ratio"] = fc
    table["z_score"] = z
    table["p_value"] = p
    table["adj_p_value"] = adjusted
    table["padj"] = adjusted            # the name deg-volcano-plot and deg-heatmap read
    table["significant"] = significant
    table["direction"] = np.where(~significant, "NS", np.where(z > 0, "Up", "Down"))

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, index=False)
    print(f"'{column}': {int(ok.sum())} fold changes, {'mean' if args.method == 'mean_sd' else 'median'} {centre:.4g}, "
          f"{'SD' if args.method == 'mean_sd' else '1.4826 x MAD'} {scale:.4g}")
    rule = f"|z| >= {args.z_threshold:g}" + (f" and {args.pvalue_col} < {args.pvalue_threshold:g}" if other_p is not None else "")
    print(f"Significant ({rule}): {int(significant.sum())} ({int((significant & (z > 0)).sum())} up, {int((significant & (z < 0)).sum())} down)")
    print(f"Wrote {out.name}: {len(table)} rows")


if __name__ == "__main__":
    main()
