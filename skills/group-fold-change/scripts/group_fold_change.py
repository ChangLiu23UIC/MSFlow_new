#!/usr/bin/env python3
"""Mean or median of the replicates of each group, and the fold change between groups. No test is run."""

import argparse
import json
import re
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
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def read_groups(text, table):
    """--group_dict as JSON text or a JSON file: {"control": ["s1", "s2"], "treated": ["s3", "s4"]}."""
    try:
        groups = json.loads(Path(text).read_text(encoding="utf-8") if not text.lstrip().startswith("{") and Path(text).is_file() else text)
        assert isinstance(groups, dict) and groups
    except (ValueError, AssertionError, OSError):
        sys.exit('Error: --group_dict must be JSON like {"control": ["s1", "s2"], "treated": ["s3", "s4"]}; got: ' + text[:200])
    groups = {str(g): [samples] if isinstance(samples, str) else [str(s) for s in samples] for g, samples in groups.items()}
    missing = [s for samples in groups.values() for s in samples if s not in table.columns]
    if missing:
        sys.exit(f"Error: --group_dict names sample column(s) that are not in the table: {', '.join(missing)}. "
                 f"Its columns: {', '.join(map(str, table.columns[:20]))}")
    return groups


def read_comparisons(values, groups):
    """'A vs B' (also 'A/B', 'A_vs_B'), several separated by commas. A is the numerator."""
    def pair(item):
        return next(((a, b) for a in groups for b in groups
                     if re.fullmatch(re.escape(a) + r"\s*(vs\.?|versus|_vs_|/|:)\s*" + re.escape(b), item, re.I)), None)

    items = [i.strip() for value in values for i in value.split(",") if i.strip()]
    if any(pair(i) is None for i in items):         # typed without quotes, 'A vs B' arrives as three words
        items = [i.strip() for i in " ".join(values).split(",") if i.strip()]
    for item in items:
        if pair(item) is None:
            sys.exit(f"Error: cannot read the comparison '{item}'. Write it as 'A vs B' with two of the groups: {', '.join(groups)}")
    return [pair(i) for i in items]


def main():
    parser = argparse.ArgumentParser(description="Group means or medians and fold changes between groups")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output", required=True, help="Output table (CSV)")
    parser.add_argument("--group_dict", required=True, help='JSON: group name -> sample columns')
    parser.add_argument("--comparisons", nargs="+", default=[], help="'A vs B' (A over B), several separated by commas")
    parser.add_argument("--reference_group", help="Compare every other group with this one")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    parser.add_argument("--center", default="mean", choices=["mean", "median"])
    parser.add_argument("--input_scale", default="raw", choices=["raw", "log2", "log10"])
    parser.add_argument("--average_in", default="input", choices=["input", "raw", "log"])
    parser.add_argument("--paired", action="store_true")
    parser.add_argument("--relative_to", help="Group whose mean is 100 per cent")
    parser.add_argument("--relative_as", default="percent", choices=["percent", "fraction"])
    parser.add_argument("--zero_reference", default="empty", choices=["empty", "lowest_mean"])
    parser.add_argument("--min_valid", type=int, default=1)
    parser.add_argument("--zero_is_missing", action="store_true")
    parser.add_argument("--collapse_only", action="store_true")
    args = parser.parse_args()
    warnings.simplefilter("ignore", RuntimeWarning)     # a group with no values has no mean; that is written as empty

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    groups = read_groups(args.group_dict, table)
    samples = list(dict.fromkeys(s for members in groups.values() for s in members))
    ids = [c for item in args.id_columns for c in re.split(r"[,\s]+", item) if c in table.columns and c not in samples]
    if not ids:
        ids = [c for c in table.columns if c not in samples and not pd.api.types.is_numeric_dtype(table[c])]
    for name, value in (("--reference_group", args.reference_group), ("--relative_to", args.relative_to)):
        if value and value not in groups:
            sys.exit(f"Error: {name} '{value}' is not a group. Groups: {', '.join(groups)}")
    comparisons = read_comparisons(args.comparisons, groups)
    if args.reference_group:
        comparisons += [(g, args.reference_group) for g in groups if g != args.reference_group and (g, args.reference_group) not in comparisons]
    if args.paired:
        for a, b in comparisons:
            if len(groups[a]) != len(groups[b]):
                sys.exit(f"Error: --paired needs as many samples in '{a}' ({len(groups[a])}) as in '{b}' ({len(groups[b])}); "
                         "they are paired in the order listed.")

    values = table[samples].apply(pd.to_numeric, errors="coerce")
    if args.input_scale == "raw":
        if args.zero_is_missing:
            values = values.where(values != 0)
        raw = values
    else:
        raw = (2.0 if args.input_scale == "log2" else 10.0) ** values
    in_log = args.average_in == "log" or (args.average_in == "input" and args.input_scale != "raw")
    if not in_log:
        work = raw
    elif args.average_in == "input":
        work = values                               # log2 or log10, as given
    else:
        work = np.log2(raw.where(raw > 0))
    log_base = 10.0 if in_log and args.average_in == "input" and args.input_scale == "log10" else 2.0
    to_log2 = np.log2(log_base)                     # turns a difference on the working log scale into log2

    out = table[ids].copy()
    centers = {}
    for group, members in groups.items():
        n = work[members].notna().sum(axis=1)
        center = work[members].agg(args.center, axis=1).where(n >= max(args.min_valid, 1))
        centers[group] = center
        if args.collapse_only:
            out[group] = center
            continue
        out[f"{group}_{args.center}"] = center
        out[f"{group}_sd"] = work[members].std(axis=1, ddof=1)
        out[f"{group}_cv_pct"] = 100 * raw[members].std(axis=1, ddof=1) / raw[members].mean(axis=1)   # always on the raw scale
        out[f"{group}_n"] = n
    scale = f"log{log_base:g}" if in_log else "raw scale"
    print(f"{len(groups)} groups ({', '.join(f'{g}: {len(m)}' for g, m in groups.items())}); {args.center} taken on {scale}")

    def denominator(group):
        """The centre of the reference group. On the raw scale a zero cannot be divided by."""
        center = centers[group]
        if in_log:
            return center
        zero = center == 0
        if zero.any() and args.zero_reference == "lowest_mean":
            lowest = center[center > 0].min()
            print(f"{int(zero.sum())} rows have {args.center} 0 in '{group}': replaced by its lowest observed {args.center}, {lowest:g}")
            return center.mask(zero, lowest)
        if zero.any():
            print(f"{int(zero.sum())} rows have {args.center} 0 in '{group}': their ratio is left empty")
        return center.mask(zero)

    def log2_ratio(top, bottom):
        if in_log:
            return (top - bottom) * to_log2
        ratio = top / bottom
        return np.log2(ratio.where(ratio > 0))

    if not args.collapse_only:
        for a, b in comparisons:
            tag = "" if len(comparisons) == 1 else f"_{a}_vs_{b}"
            if args.paired:
                # One ratio per pair, then their mean or median: in log space unless the averaging is on the raw scale.
                pairs = pd.concat([(work[x] - work[y]) if in_log else (work[x] / work[y].where(work[y] != 0))
                                   for x, y in zip(groups[a], groups[b])], axis=1)
                pairs = pairs.replace([np.inf, -np.inf], np.nan)
                middle = pairs.agg(args.center, axis=1)
                log2fc = middle * to_log2 if in_log else np.log2(middle.where(middle > 0))
                out[f"n_pairs{tag}"] = pairs.notna().sum(axis=1)
            else:
                log2fc = log2_ratio(centers[a], denominator(b))
            out[f"log2FC{tag}"] = log2fc
            out[f"fold_change{tag}"] = 2.0 ** log2fc
            if not args.paired and not in_log:      # a numerator of 0 is a ratio of 0, which has no log2
                out[f"fold_change{tag}"] = centers[a] / denominator(b)
            print(f"{a} vs {b}: {int(log2fc.notna().sum())} of {len(out)} rows have a fold change")
        if args.relative_to:
            bottom = denominator(args.relative_to)
            for group in groups:
                share = 2.0 ** ((centers[group] - bottom) * to_log2) if in_log else centers[group] / bottom
                unit = "pct" if args.relative_as == "percent" else "fraction"
                out[f"{group}_{unit}_of_{args.relative_to}"] = share * (100 if args.relative_as == "percent" else 1)

    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(path, index=False)
    print(f"Wrote {path.name}: {len(out)} rows, {len(out.columns)} columns")


if __name__ == "__main__":
    main()
