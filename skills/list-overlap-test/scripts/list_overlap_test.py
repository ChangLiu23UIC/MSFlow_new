#!/usr/bin/env python3
"""Is the overlap of two identifier lists larger than chance? Every pair of the lists given.

With N identifiers in the background, list A of size a, list B of size b and k in both:
  expected overlap       a * b / N
  representation factor  k / (a * b / N)       (above 1: more overlap than expected)
  p (greater)            P(X >= k), X hypergeometric(N, a, b); the same as a one-sided Fisher's exact test
  Jaccard index          k / |A or B|
"""

import argparse
import re
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def read_table(path, header=True):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such file: {path}")
    first = 0 if header else None
    if path.suffix.lower() in (".xlsx", ".xls"):
        table = pd.read_excel(path, dtype=str, header=first)
    elif path.suffix.lower() == ".csv":
        table = pd.read_csv(path, dtype=str, header=first)
    else:
        table = pd.read_csv(path, sep="\t", dtype=str, header=first)
    table.columns = [str(c) for c in table.columns]
    return table


def identifiers(values, separator, ignore_case):
    found = set()
    for value in values.dropna():
        for piece in (str(value).split(separator) if separator else [str(value)]):
            piece = piece.strip()
            if piece:
                found.add(piece.upper() if ignore_case else piece)
    return found


def main():
    parser = argparse.ArgumentParser(description="Hypergeometric test, representation factor and Jaccard index for the overlap of lists")
    parser.add_argument("--inputs", nargs="+", required=True, help="Two or more tables, one list each; or one table whose columns are the lists")
    parser.add_argument("--output", required=True, help="Results table (.csv), one row per pair of lists")
    parser.add_argument("--column", default=None, help="Several tables: the identifier column in each (default: the first column)")
    parser.add_argument("--columns", nargs="+", default=None, help="One table: the columns that are the lists (default: all)")
    parser.add_argument("--background_size", type=int, default=None, help="Number of identifiers that could have been in a list (e.g. all proteins quantified)")
    parser.add_argument("--input_background", default=None, help="Table whose first column (or --column) lists the background identifiers")
    parser.add_argument("--alternative", default="greater", choices=["greater", "less", "two-sided"], help="greater = more overlap than chance")
    parser.add_argument("--correction_method", default="fdr_bh", choices=["fdr_bh", "fdr_by", "bonferroni", "holm", "none"], help="Across the pairs of lists")
    parser.add_argument("--separator", default=None, help="Split each cell on this, e.g. ';' for protein groups")
    parser.add_argument("--ignore_case", action="store_true", help="Compare identifiers without regard to upper and lower case")
    parser.add_argument("--no_header", action="store_true", help="The files have no header line: the first line is already an identifier")
    parser.add_argument("--list_shared", action="store_true", help="Add a column with the shared identifiers")
    args = parser.parse_args()

    paths = [p.strip() for item in args.inputs for p in item.split(",") if p.strip()]
    lists = {}
    if len(paths) == 1:
        table = read_table(paths[0], not args.no_header)
        wanted = [c for item in args.columns or [] for c in ([item] if item in table.columns else re.split(r"[,\s]+", item)) if c]
        missing = [c for c in wanted if c not in table.columns]
        if missing:
            sys.exit(f"Error: --columns not in {Path(paths[0]).name}: {', '.join(missing)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
        for c in wanted or list(table.columns):
            lists[str(c)] = identifiers(table[c], args.separator, args.ignore_case)
        if len(lists) < 2:
            sys.exit(f"Error: {Path(paths[0]).name} gives one list. Give two or more tables, or one table with a column per list.")
    else:
        for path in paths:
            table = read_table(path, not args.no_header)
            column = args.column or table.columns[0]
            if column not in table.columns:
                sys.exit(f"Error: {Path(path).name} has no column '{column}'. Its columns: {', '.join(map(str, table.columns[:20]))}")
            name, n = Path(path).stem, 2
            while name in lists:                       # two files of the same name from different steps
                name, n = f"{Path(path).stem}_{n}", n + 1
            lists[name] = identifiers(table[column], args.separator, args.ignore_case)
    empty = [name for name, items in lists.items() if not items]
    if empty:
        sys.exit(f"Error: no identifiers in: {', '.join(empty)}")

    background = None
    if args.input_background:
        table = read_table(args.input_background, not args.no_header)
        column = args.column if args.column in table.columns else table.columns[0]
        universe = identifiers(table[column], args.separator, args.ignore_case)
        for name in lists:
            outside = lists[name] - universe
            if outside:
                print(f"  {name}: {len(outside)} of {len(lists[name])} identifiers are not in the background and are left out")
                lists[name] &= universe
        background = len(universe)
        print(f"Background: {background} identifiers from {Path(args.input_background).name}")
    elif args.background_size is not None:
        background = args.background_size
        everything = set().union(*lists.values())
        if background < len(everything):
            sys.exit(f"Error: --background_size {background} is smaller than the {len(everything)} different identifiers in the lists. "
                     "The background is everything that could have been listed, e.g. all proteins quantified.")
    else:
        print("No background given (--background_size or --input_background): only overlap counts and the Jaccard index "
              "are computed; the test and the representation factor need one.")
    for name, items in lists.items():
        print(f"  {name}: {len(items)} identifiers")

    rows = []
    for a, b in combinations(lists, 2):
        A, B = lists[a], lists[b]
        shared = A & B
        k, union = len(shared), len(A | B)
        row = {"list_a": a, "list_b": b, "size_a": len(A), "size_b": len(B), "overlap": k, "union": union,
               "jaccard": k / union if union else np.nan, "background": background,
               "expected_overlap": np.nan, "representation_factor": np.nan, "p_value": np.nan}
        if background and A and B:
            expected = len(A) * len(B) / background
            row["expected_overlap"] = expected
            row["representation_factor"] = k / expected
            upper = stats.hypergeom.sf(k - 1, background, len(A), len(B))
            lower = stats.hypergeom.cdf(k, background, len(A), len(B))
            if args.alternative == "two-sided":   # Fisher's exact: every table as unlikely as this one, or less
                both, only_a, only_b = k, len(A) - k, len(B) - k
                row["p_value"] = stats.fisher_exact([[both, only_a], [only_b, background - both - only_a - only_b]]).pvalue
            else:
                row["p_value"] = upper if args.alternative == "greater" else lower
        if args.list_shared:
            row["shared"] = ";".join(sorted(shared))
        rows.append(row)

    result = pd.DataFrame(rows)
    ok = result["p_value"].notna().to_numpy()
    adjusted = np.full(len(result), np.nan)
    if ok.any():
        p = result["p_value"].to_numpy(float)[ok]
        adjusted[ok] = p if args.correction_method == "none" else multipletests(p, method=args.correction_method)[1]
    result.insert(result.columns.get_loc("p_value") + 1, "adj_p_value", adjusted)

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out, index=False)
    for row in rows[:10]:
        line = f"  {row['list_a']} / {row['list_b']}: {row['overlap']} shared, Jaccard {row['jaccard']:.3f}"
        if np.isfinite(row["p_value"]):
            line += f", expected {row['expected_overlap']:.1f}, representation factor {row['representation_factor']:.2f}, p = {row['p_value']:.3g}"
        print(line)
    print(f"Wrote {out.name}: {len(result)} pair(s) of {len(lists)} lists")


if __name__ == "__main__":
    main()
