#!/usr/bin/env python3
"""Scale each protein (row) or each sample (column) of a matrix: z-score, centring on the mean or
median, Pareto scaling (van den Berg et al. 2006, BMC Genomics 7:142), division by the maximum or
the sum, min-max. Missing values are skipped and stay missing."""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    return pd.read_csv(path, sep="," if path.suffix.lower() == ".csv" else "\t")


def names(items, columns):
    """Column names from the command line: separated by commas, or by spaces when the whole is not itself a column."""
    out = []
    for item in [p.strip() for given in items or [] for p in given.split(",") if p.strip()]:
        out += [item] if item in columns else item.split()
    return out


def main():
    parser = argparse.ArgumentParser(description="Z-score or otherwise scale the rows or columns of a matrix")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output", required=True, help="Scaled matrix (CSV)")
    parser.add_argument("--method", default="zscore", choices=["zscore", "mean-center", "median-center", "pareto", "max", "min-max", "sum"])
    parser.add_argument("--axis", default="row", choices=["row", "column"], help="row: each protein across its samples. column: each sample across its proteins")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"], help="Identifier columns; those that exist are used")
    parser.add_argument("--sample_columns", nargs="+", default=None, help="Columns to scale, if not every numeric column")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in names(args.id_columns, table.columns) if c in table.columns]
    samples = names(args.sample_columns, table.columns) or [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])]
    unknown = [c for c in samples if c not in table.columns]
    if unknown:
        sys.exit(f"Error: no column(s) {', '.join(unknown)} in {Path(args.input).name}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    if not samples or (args.axis == "row" and len(samples) < 2):
        sys.exit(f"Error: scaling by row needs two or more numeric sample columns; found {len(samples)} in {Path(args.input).name}.")
    x = table[samples].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    x[~np.isfinite(x)] = np.nan
    seen = np.isfinite(x)
    axis = 1 if args.axis == "row" else 0
    what = "rows" if axis == 1 else "columns"
    print(f"{Path(args.input).name}: {len(table)} rows, {len(samples)} sample columns, {int((~seen).sum())} missing values")

    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)          # all-missing rows give NaN and stay missing
        mean = np.nanmean(x, axis=axis, keepdims=True)
        sd = np.nanstd(x, axis=axis, ddof=1, keepdims=True)
        flat = None
        if args.method == "zscore":
            out, flat = (x - mean) / sd, ~(sd > 0)
        elif args.method == "pareto":
            out, flat = (x - mean) / np.sqrt(sd), ~(sd > 0)
        elif args.method == "mean-center":
            out = x - mean
        elif args.method == "median-center":
            out = x - np.nanmedian(x, axis=axis, keepdims=True)
        elif args.method == "max":
            top = np.nanmax(x, axis=axis, keepdims=True)
            out, flat = x / top, top == 0
        elif args.method == "sum":
            total = np.nansum(x, axis=axis, keepdims=True)
            out, flat = x / total, total == 0
        else:
            low, high = np.nanmin(x, axis=axis, keepdims=True), np.nanmax(x, axis=axis, keepdims=True)
            out, flat = (x - low) / (high - low), ~(high - low > 0)
    if flat is not None:
        # No spread (one value, or all the same): the centred value is 0. A zero maximum or sum leaves nothing to divide by.
        stuck = np.broadcast_to(flat, x.shape) & seen
        out[stuck] = 0.0 if args.method in ("zscore", "pareto", "min-max") else np.nan
        count = int((flat.ravel() & seen.any(axis=axis)).sum())
        if count:
            print(f"{count} {what} have no spread (or a zero {args.method}) and are set to "
                  + ("0" if args.method in ("zscore", "pareto", "min-max") else "missing"))
    out = np.where(seen, out, np.nan)

    result = table.copy()
    result[samples] = out
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)
    print(f"method: {args.method} by {args.axis}; wrote {output.name}")


if __name__ == "__main__":
    main()
