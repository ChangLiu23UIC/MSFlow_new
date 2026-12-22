#!/usr/bin/env python3
"""Tests about the shape of distributions, not about protein abundance differences.

ks          two-sample Kolmogorov-Smirnov test (scipy.stats.ks_2samp)
f_test      F-test of two variances: F = s1^2 / s2^2 with n1-1 and n2-1 degrees of freedom
shapiro     Shapiro-Wilk normality test (scipy.stats.shapiro)
dagostino   D'Agostino-Pearson omnibus normality test (scipy.stats.normaltest)
chi_squared Pearson chi-squared test of independence on a contingency table (scipy.stats.chi2_contingency)
grubbs      Grubbs' test for one outlier (Grubbs FE, 1969, Technometrics 11:1-21), two-sided:
            G = max|x - mean| / SD,  t^2 = n(n-2)G^2 / ((n-1)^2 - nG^2),  p = min(1, 2n * P(T_{n-2} > t)).
            With --iterative the most extreme value is removed and the test repeated while p < alpha.
"""

import argparse
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

TWO_SAMPLE = ("ks", "f_test")
ONE_SAMPLE = ("shapiro", "dagostino", "grubbs")


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def names(items, table, what):
    """Column names given as several values, or as one value with commas or spaces between them."""
    found = []
    for item in items or []:
        found += [item] if item in table.columns else [c for c in re.split(r"[,\s]+", item) if c]
    missing = [c for c in found if c not in table.columns]
    if missing:
        sys.exit(f"Error: {what} not in the table: {', '.join(missing)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    return found


def numbers(table, columns):
    block = table[columns].apply(pd.to_numeric, errors="coerce")
    bad = [c for c in columns if block[c].isna().sum() > table[c].isna().sum()]
    if bad:
        sys.exit(f"Error: columns with values that are not numbers: {', '.join(bad)}")
    return block.to_numpy(float)


def clean(x):
    x = np.asarray(x, float).ravel()
    return x[np.isfinite(x)]


def f_test(a, b, alternative):
    if len(a) < 2 or len(b) < 2:
        return np.nan, np.nan
    va, vb = np.var(a, ddof=1), np.var(b, ddof=1)
    if vb == 0 or va == 0:
        return np.nan, np.nan
    f = va / vb
    lower, upper = stats.f.cdf(f, len(a) - 1, len(b) - 1), stats.f.sf(f, len(a) - 1, len(b) - 1)
    return f, {"greater": upper, "less": lower}.get(alternative, min(1.0, 2 * min(lower, upper)))


def two_sample(test, a, b, alternative):
    a, b = clean(a), clean(b)
    row = {"n1": len(a), "n2": len(b), "statistic": np.nan, "p_value": np.nan}
    if test == "f_test":
        row["variance1"] = np.var(a, ddof=1) if len(a) > 1 else np.nan
        row["variance2"] = np.var(b, ddof=1) if len(b) > 1 else np.nan
        row["statistic"], row["p_value"] = f_test(a, b, alternative)
    elif len(a) and len(b):
        r = stats.ks_2samp(a, b, alternative=alternative)
        row["statistic"], row["p_value"] = float(r.statistic), float(r.pvalue)
    return row


def grubbs_once(x):
    """(G, p, position of the most extreme value) for values x."""
    n = len(x)
    sd = np.std(x, ddof=1)
    if n < 3 or sd == 0:
        return np.nan, np.nan, -1
    gaps = np.abs(x - x.mean())
    at = int(gaps.argmax())
    g = gaps[at] / sd
    rest = (n - 1) ** 2 - n * g * g
    if rest <= 0:                # G at its largest possible value, (n-1)/sqrt(n)
        return g, 0.0, at
    t = np.sqrt(n * (n - 2) * g * g / rest)
    return g, min(1.0, 2 * n * stats.t.sf(t, n - 2)), at


def one_sample(test, x, labels, alpha, iterative):
    keep = np.isfinite(np.asarray(x, float))
    x, labels = np.asarray(x, float)[keep], [l for l, k in zip(labels, keep) if k]
    row = {"n": len(x), "statistic": np.nan, "p_value": np.nan}
    if test == "grubbs":
        g, p, at = grubbs_once(x)
        row.update(statistic=g, p_value=p, extreme_value=x[at] if at >= 0 else np.nan,
                   extreme_label=labels[at] if at >= 0 else "", is_outlier=bool(p < alpha))
        if iterative:
            out = []
            while at >= 0 and p < alpha:
                out.append(str(labels[at]))
                x, labels = np.delete(x, at), labels[:at] + labels[at + 1:]
                g, p, at = grubbs_once(x)
            row.update(n_outliers=len(out), outliers=";".join(out))
        return row
    need = 3 if test == "shapiro" else 8
    if len(x) >= need and np.ptp(x) > 0:
        r = stats.shapiro(x) if test == "shapiro" else stats.normaltest(x)
        row["statistic"], row["p_value"] = float(r.statistic), float(r.pvalue)
    row["normal"] = bool(row["p_value"] >= alpha) if np.isfinite(row["p_value"]) else ""
    return row


def main():
    parser = argparse.ArgumentParser(description="Kolmogorov-Smirnov, F-test, normality, chi-squared and Grubbs' outlier tests")
    parser.add_argument("--input", required=True, help="Table (.csv, .tsv, .txt, .xlsx)")
    parser.add_argument("--output", required=True, help="Results table (.csv)")
    parser.add_argument("--test", required=True, choices=["ks", "f_test", "shapiro", "dagostino", "chi_squared", "grubbs"])
    parser.add_argument("--per", default=None, choices=["sample", "protein", "pooled"], help="One test per sample column, per protein row, or one for all values together")
    parser.add_argument("--columns", nargs="+", default=None, help="Columns to use: the two to compare (ks, f_test), those to test (shapiro, dagostino, grubbs), the count columns (chi_squared)")
    parser.add_argument("--group1_samples", nargs="+", default=None, help="ks, f_test: sample columns of the first group")
    parser.add_argument("--group2_samples", nargs="+", default=None, help="ks, f_test: sample columns of the second group")
    parser.add_argument("--value_column", default=None, help="ks, f_test on a long table: the column of values")
    parser.add_argument("--label_column", default=None, help="ks, f_test on a long table: the column that says which of two sets a row is in; chi_squared: see --row_column")
    parser.add_argument("--row_column", default=None, help="chi_squared: build the contingency table by counting rows over this column and --label_column")
    parser.add_argument("--alternative", default="two-sided", choices=["two-sided", "greater", "less"], help="ks and f_test")
    parser.add_argument("--yates", action="store_true", help="chi_squared: Yates' continuity correction on a 2x2 table")
    parser.add_argument("--iterative", action="store_true", help="grubbs: remove the outlier and test again until none is left")
    parser.add_argument("--alpha", type=float, default=0.05, help="Level for the normal / is_outlier / significant columns")
    parser.add_argument("--correction_method", default="fdr_bh", choices=["fdr_bh", "fdr_by", "bonferroni", "holm", "none"], help="Across proteins, with --per protein")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"], help="Identifier columns; those that exist are used")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    ids = [c for item in args.id_columns for c in ([item] if item in table.columns else re.split(r"[,\s]+", item)) if c in table.columns]
    columns = names(args.columns, table, "--columns")
    test, rows = args.test, []

    def row_labels():
        return table[ids[0]].astype(str).tolist() if ids else [str(i + 1) for i in range(len(table))]

    if test == "chi_squared":
        if args.row_column or args.label_column:
            if not (args.row_column and args.label_column):
                sys.exit("Error: to count rows into a contingency table give both --row_column and --label_column.")
            names([args.row_column, args.label_column], table, "column")
            counts = pd.crosstab(table[args.row_column], table[args.label_column])
        else:
            use = columns or [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])]
            counts = pd.DataFrame(numbers(table, use), columns=use)
            if counts.isna().any().any() or (counts < 0).any().any():
                sys.exit("Error: a contingency table holds counts; this one has empty or negative cells.")
        counts = counts.loc[counts.sum(axis=1) > 0, counts.sum(axis=0) > 0]
        if counts.shape[0] < 2 or counts.shape[1] < 2:
            sys.exit(f"Error: the contingency table is {counts.shape[0]} x {counts.shape[1]} after dropping empty rows and columns; "
                     "it needs at least 2 x 2.")
        chi2, p, dof, expected = stats.chi2_contingency(counts.to_numpy(), correction=args.yates)
        if expected.min() < 5:
            print(f"Note: the smallest expected count is {expected.min():.2f}; below 5 the chi-squared p-value is approximate "
                  "(Fisher's exact test is the usual choice for a small 2x2 table).")
        rows.append({"test": "chi-squared", "set": f"{counts.shape[0]} x {counts.shape[1]} table", "n": float(counts.to_numpy().sum()),
                     "statistic": chi2, "dof": dof, "p_value": p, "min_expected": expected.min(),
                     "yates": bool(args.yates and counts.shape == (2, 2)), "significant": bool(p < args.alpha)})

    elif test in TWO_SAMPLE:
        per = args.per or "pooled"
        g1, g2 = names(args.group1_samples, table, "--group1_samples"), names(args.group2_samples, table, "--group2_samples")
        if args.value_column:
            if not args.label_column:
                sys.exit("Error: --value_column needs --label_column, the column that splits the rows into two sets.")
            names([args.value_column, args.label_column], table, "column")
            labels = table[args.label_column].dropna().astype(str)
            kinds = sorted(labels.unique())
            if len(kinds) != 2:
                sys.exit(f"Error: --label_column '{args.label_column}' must hold exactly two different values; it has {len(kinds)}: "
                         f"{', '.join(kinds[:8])}")
            x = pd.to_numeric(table[args.value_column], errors="coerce")
            sets = [(f"{args.value_column}: {kinds[0]} vs {kinds[1]}",
                     x[table[args.label_column].astype(str) == kinds[0]], x[table[args.label_column].astype(str) == kinds[1]])]
        elif g1 and g2:
            a, b = numbers(table, g1), numbers(table, g2)
            if per == "protein":
                sets = [(label, a[i], b[i]) for i, label in enumerate(row_labels())]
            elif per == "pooled":
                sets = [("group1 vs group2", a, b)]
            else:
                sys.exit("Error: with two groups of samples --per is 'pooled' (one test on all values) or 'protein' (one per row).")
        elif len(columns) == 2:
            block = numbers(table, columns)
            sets = [(f"{columns[0]} vs {columns[1]}", block[:, 0], block[:, 1])]
        else:
            sys.exit(f"Error: --test {test} compares two sets of values. Give two --columns, or --group1_samples and "
                     "--group2_samples, or --value_column with --label_column.")
        for label, a, b in sets:
            rows.append({"test": "Kolmogorov-Smirnov" if test == "ks" else "F-test of variances", "set": label,
                         **two_sample(test, a, b, args.alternative)})
        for row in rows:
            row["significant"] = bool(row["p_value"] < args.alpha)

    else:
        per = args.per or "sample"
        use = columns or [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])]
        if not use:
            sys.exit("Error: no numeric columns to test. Name them with --columns.")
        block = numbers(table, use)
        if per == "sample":
            sets = [(c, block[:, j], row_labels()) for j, c in enumerate(use)]
        elif per == "protein":
            sets = [(label, block[i], use) for i, label in enumerate(row_labels())]
        else:
            sets = [("all values", block.ravel(), [f"{r}:{c}" for r in row_labels() for c in use])]
        title = {"shapiro": "Shapiro-Wilk", "dagostino": "D'Agostino-Pearson", "grubbs": "Grubbs"}[test]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")      # scipy warns once per small sample; n is in the table
            for label, x, labels in sets:
                rows.append({"test": title, "set": label, **one_sample(test, x, labels, args.alpha, args.iterative)})
        if test == "shapiro" and max(r["n"] for r in rows) > 5000:
            print("Note: above 5000 values the Shapiro-Wilk p-value is approximate, and with that many values "
                  "any small departure from normal is significant.")

    result = pd.DataFrame(rows)
    per_protein = test != "chi_squared" and (args.per == "protein") and not args.value_column
    if per_protein:
        ok = result["p_value"].notna().to_numpy()
        adjusted = np.full(len(result), np.nan)
        if ok.any():
            p = result["p_value"].to_numpy(float)[ok]
            adjusted[ok] = p if args.correction_method == "none" else multipletests(p, method=args.correction_method)[1]
        result.insert(result.columns.get_loc("p_value") + 1, "adj_p_value", adjusted)
        for n, c in enumerate(ids):                     # the identifier columns lead, as in the input
            result.insert(n, c, table[c].to_numpy())
        if ids:
            result = result.drop(columns="set")

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out, index=False)
    tested = int(result["p_value"].notna().sum())
    print(f"{rows[0]['test']}: {len(result)} test(s), {tested} with a p-value, {int((result['p_value'] < args.alpha).sum())} below {args.alpha:g}")
    if tested < len(result):
        print(f"  {len(result) - tested} could not be tested (too few values, or all values the same)")
    print(f"Wrote {out.name}: {len(result)} rows")


if __name__ == "__main__":
    main()
