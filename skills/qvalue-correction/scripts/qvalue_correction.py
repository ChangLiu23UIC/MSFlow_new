#!/usr/bin/env python3
"""Add multiple-testing corrections to the p-value column of a results table: Storey q-values,
Benjamini-Hochberg, Benjamini-Yekutieli, Bonferroni and Holm.

Storey q-value: Storey & Tibshirani (2003) "Statistical significance for genomewide studies",
PNAS 100:9440, computed as the R package qvalue does. The share of true nulls, pi0, is estimated
from the p-values above a cutoff lambda, pi0(lambda) = #{p >= lambda} / (m * (1 - lambda)), over
lambda = 0.05 ... 0.95, and the q-value is pi0 times the Benjamini-Hochberg adjusted p-value.
The other corrections come from statsmodels.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import make_smoothing_spline
from scipy.optimize import brentq
from statsmodels.stats.multitest import multipletests

P_NAMES = ["p_value", "pvalue", "P.Value", "PValue", "p.value", "pval", "p", "P"]
COLUMN = {"storey": "q_value", "bh": "padj_bh", "by": "padj_by", "bonferroni": "padj_bonferroni", "holm": "padj_holm"}
STATSMODELS = {"bh": "fdr_bh", "by": "fdr_by", "bonferroni": "bonferroni", "holm": "holm"}


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def smooth_at_end(x, y, df=3.0):
    """A cubic smoothing spline of y on x with `df` effective degrees of freedom, read at the last x.

    This is R's smooth.spline(x, y, df = 3) in the qvalue package. The penalty is searched for
    until the trace of the smoother matrix is `df`; the matrix does not depend on y, so it is
    found by smoothing each unit vector.
    """
    unit = np.eye(len(x))

    def trace(log_penalty):
        return sum(make_smoothing_spline(x, unit[i], lam=np.exp(log_penalty))(x[i]) for i in range(len(x))) - df

    penalty = np.exp(brentq(trace, np.log(1e-12), np.log(1e6), xtol=1e-10))
    return float(make_smoothing_spline(x, y, lam=penalty)(x[-1]))


def estimate_pi0(p, method, fixed_lambda):
    m = len(p)
    if method == "fixed":
        return min(float((p >= fixed_lambda).mean() / (1 - fixed_lambda)), 1.0)
    lambdas = np.arange(0.05, 0.951, 0.05)
    pi0 = np.array([(p >= lam).mean() / (1 - lam) for lam in lambdas])
    if method == "smoother":
        return min(smooth_at_end(lambdas, pi0), 1.0)
    # "bootstrap" in qvalue 2.x: the lambda whose estimate has the smallest mean squared error about
    # the 10% quantile of the estimates, with the variance in closed form (no resampling is drawn)
    above = np.array([(p >= lam).sum() for lam in lambdas])
    mse = above / (m ** 2 * (1 - lambdas) ** 2) * (1 - above / m) + (pi0 - np.quantile(pi0, 0.1)) ** 2
    return min(float(pi0[mse == mse.min()].min()), 1.0)


def storey(p, pi0):
    """pi0 * m * p / rank, made monotone from the largest p-value down, capped at 1."""
    m = len(p)
    order = np.argsort(-p, kind="stable")
    q = np.empty(m)
    q[order] = np.minimum(1.0, np.minimum.accumulate(pi0 * m * p[order] / np.arange(m, 0, -1)))
    return q


def main():
    parser = argparse.ArgumentParser(description="Add Storey q-values and other corrections to a p-value column")
    parser.add_argument("--input", required=True, help="Results table with a column of p-values")
    parser.add_argument("--output", required=True)
    parser.add_argument("--p_column", help="Column of raw p-values; default: the first of p_value, pvalue, P.Value, ... that is there")
    parser.add_argument("--methods", nargs="+", default=["storey"], help="Any of storey, bh, by, bonferroni, holm, or all")
    parser.add_argument("--pi0_method", default="smoother", choices=["smoother", "bootstrap", "fixed"])
    parser.add_argument("--pi0_lambda", type=float, default=0.5, help="The cutoff lambda when --pi0_method is fixed")
    parser.add_argument("--threshold", type=float, default=0.05, help="Level for the 'significant' column, on the first method")
    parser.add_argument("--group_column", help="Correct separately within each value of this column (for example 'contrast')")
    args = parser.parse_args()

    table = read_table(args.input)
    table.columns = [str(c) for c in table.columns]
    p_column = args.p_column or next((c for c in P_NAMES if c in table.columns), None)
    if p_column is None or p_column not in table.columns:
        sys.exit(f"Error: no p-value column {repr(args.p_column) if args.p_column else '(looked for ' + ', '.join(P_NAMES) + ')'} "
                 f"in {Path(args.input).name}. Its columns: {', '.join(table.columns[:20])}")
    methods = [m.strip().lower() for item in args.methods for m in str(item).split(",") if m.strip()]
    if "all" in methods:
        methods = list(COLUMN)
    methods = list(dict.fromkeys(methods))
    unknown = [m for m in methods if m not in COLUMN]
    if unknown or not methods:
        sys.exit(f"Error: unknown method(s) {', '.join(unknown) or '(none given)'}. Choose from: {', '.join(COLUMN)}, all")
    if not 0 <= args.pi0_lambda < 1:
        sys.exit("Error: --pi0_lambda must be at least 0 and below 1.")
    if args.group_column and args.group_column not in table.columns:
        sys.exit(f"Error: no column '{args.group_column}' to group by. The columns: {', '.join(table.columns[:20])}")
    p_all = pd.to_numeric(table[p_column], errors="coerce").to_numpy(dtype=float)
    if np.nanmin(p_all, initial=0) < 0 or np.nanmax(p_all, initial=0) > 1:
        sys.exit(f"Error: column '{p_column}' has values outside 0 to 1, so it is not a column of p-values.")
    if not np.isfinite(p_all).any():
        sys.exit(f"Error: column '{p_column}' has no numbers in it.")
    print(f"{Path(args.input).name}: {len(table)} rows, p-values from '{p_column}' ({int(np.isfinite(p_all).sum())} numbers)")

    keys = table[args.group_column].astype(str).to_numpy() if args.group_column else np.full(len(table), "")
    added = {m: np.full(len(table), np.nan) for m in methods}
    for key in dict.fromkeys(keys):
        rows = np.flatnonzero((keys == key) & np.isfinite(p_all))
        if not len(rows):
            continue
        p = p_all[rows]
        for method in methods:
            if method == "storey":
                pi0 = estimate_pi0(p, args.pi0_method, args.pi0_lambda)
                if not pi0 > 0:
                    sys.exit(f"Error: the estimate of pi0 is {pi0:.3g}, not above 0{' for ' + key if key else ''}: there are too few "
                             "large p-values for --pi0_method " + args.pi0_method + ". Try bootstrap, or fixed with a smaller --pi0_lambda, or method bh.")
                added[method][rows] = storey(p, pi0)
                print(f"Storey{' (' + key + ')' if key else ''}: pi0 = {pi0:.4f} by {args.pi0_method}, {len(p)} tests")
            else:
                added[method][rows] = multipletests(p, method=STATSMODELS[method])[1]
    for method in methods:
        if COLUMN[method] in table.columns:
            print(f"Column '{COLUMN[method]}' was already there and is replaced.")
        table[COLUMN[method]] = added[method]
        print(f"{COLUMN[method]}: {int((added[method] <= args.threshold).sum())} at or below {args.threshold:g}")
    table["significant"] = added[methods[0]] <= args.threshold

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out, index=False)
    print(f"Wrote {out.name}: {len(table)} rows; 'significant' is {COLUMN[methods[0]]} <= {args.threshold:g}")


if __name__ == "__main__":
    main()
