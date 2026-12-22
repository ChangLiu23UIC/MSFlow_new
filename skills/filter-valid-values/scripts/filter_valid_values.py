#!/usr/bin/env python3
"""Keep the proteins that have enough valid (non-missing) values: in every group, in at least
one group, in a number of groups, or over all samples. Can first drop samples with too few values."""

import argparse
import json
import math
import sys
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
    """Names from the command line: separated by commas, or by spaces when the whole is not itself one of `columns`."""
    out = []
    for item in [p.strip() for given in items or [] for p in given.split(",") if p.strip()]:
        out += [item] if item in columns else item.split()
    return out


def needed(text, size, option):
    """How many valid values `text` asks for out of `size`: a count (2), a fraction below 1 (0.7),
    a percentage (70%) or 'all'. A fraction is rounded up: 0.5 of 5 is 3."""
    text = str(text).strip().lower()
    try:
        if text == "all":
            return size
        share = float(text[:-1]) / 100 if text.endswith("%") else float(text)
    except ValueError:
        sys.exit(f"Error: {option} must be a count (2), a fraction below 1 (0.7), a percentage (70%) or 'all'; got '{text}'.")
    if share < 0 or (text.endswith("%") and share > 1):
        sys.exit(f"Error: {option} cannot be negative or above 100%; got '{text}'.")
    if text.endswith("%") or share < 1:
        return math.ceil(share * size - 1e-9)
    if share != int(share):
        sys.exit(f"Error: {option} of 1 or more must be a whole number of values; got '{text}'.")
    return int(share)


def main():
    parser = argparse.ArgumentParser(description="Valid-value filter: keep proteins found in N of M replicates")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output", required=True, help="Filtered matrix (CSV)")
    parser.add_argument("--min_valid", default="2", help="Valid values needed: a count (2), a fraction below 1 (0.7), a percentage (70%%) or 'all'")
    parser.add_argument("--mode", default="any_group", choices=["every_group", "any_group", "min_groups", "overall"],
                        help="Where the values are needed: in every group, in at least one group, in at least --min_groups groups, or over all samples")
    parser.add_argument("--min_groups", type=int, default=1, help="For mode min_groups: how many groups must reach --min_valid")
    parser.add_argument("--group_dict", default=None, help='Groups of samples as JSON, {"control": ["s1","s2"], "treated": ["s3","s4"]}')
    parser.add_argument("--absent_in_groups", nargs="+", default=None, help="Groups (such as a negative control) in which a kept protein must have no value at all")
    parser.add_argument("--min_valid_per_sample", default=None, help="Drop samples with fewer valid values than this: a count, a fraction of the proteins, a percentage")
    parser.add_argument("--zeros_as_missing", action="store_true", help="Read zeros as missing values (they are written back as empty cells)")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"], help="Identifier columns; those that exist are used")
    parser.add_argument("--sample_columns", nargs="+", default=None, help="Sample columns, if not every numeric column is a sample")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in names(args.id_columns, table.columns) if c in table.columns]
    groups = {}
    if args.group_dict:
        try:
            text = Path(args.group_dict).read_text(encoding="utf-8") if not args.group_dict.lstrip().startswith("{") else args.group_dict
            groups = {str(g): [str(s) for s in members] for g, members in json.loads(text).items()}
        except (OSError, ValueError, AttributeError, TypeError) as problem:
            sys.exit(f"Error: --group_dict must be JSON like {{\"control\": [\"s1\", \"s2\"]}}: {problem}")
    grouped = list(dict.fromkeys(s for members in groups.values() for s in members))
    samples = names(args.sample_columns, table.columns) or grouped or [
        c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])]
    unknown = [c for c in dict.fromkeys(samples + grouped) if c not in table.columns]
    if unknown:
        sys.exit(f"Error: no sample column(s) {', '.join(unknown)} in {Path(args.input).name}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    if not samples:
        sys.exit(f"Error: no numeric sample columns in {Path(args.input).name}.")
    if args.mode != "overall" and not groups:
        sys.exit(f"Error: mode {args.mode} needs --group_dict to say which samples form a group (or use --mode overall).")
    absent = names(args.absent_in_groups, list(groups))
    if [g for g in absent if g not in groups]:
        sys.exit(f"Error: --absent_in_groups names {', '.join(g for g in absent if g not in groups)}, not in --group_dict ({', '.join(groups) or 'no groups'}).")

    values = table[samples].apply(pd.to_numeric, errors="coerce")
    values = values.where(np.isfinite(values))
    if args.zeros_as_missing:
        values = values.mask(values == 0)
    valid = values.notna()
    print(f"{Path(args.input).name}: {len(table)} rows, {len(samples)} samples, {int((~valid).to_numpy().sum())} missing values")
    report = [{"rule": "input", "rows_removed": 0, "rows_left": len(table), "samples_left": len(samples)}]

    dropped = []
    if args.min_valid_per_sample is not None:
        floor = needed(args.min_valid_per_sample, len(table), "--min_valid_per_sample")
        dropped = [s for s in samples if valid[s].sum() < floor]
        for s in dropped:
            print(f"sample {s} dropped: {int(valid[s].sum())} valid values, fewer than {floor}")
        samples = [s for s in samples if s not in dropped]
        groups = {g: [s for s in members if s not in dropped] for g, members in groups.items()}
        empty = [g for g, members in groups.items() if not members]
        if not samples or empty:
            sys.exit("Error: --min_valid_per_sample removes " + (f"every sample of group(s) {', '.join(empty)}." if empty else "every sample."))
        valid = valid[samples]
        report.append({"rule": f"samples with fewer than {floor} valid values: {', '.join(dropped) or 'none'}",
                       "rows_removed": 0, "rows_left": len(table), "samples_left": len(samples)})

    keep = pd.Series(True, index=table.index)
    if absent:
        seen_in_control = valid[[s for g in absent for s in groups[g]]].any(axis=1)
        report.append({"rule": f"has a value in {', '.join(absent)}", "rows_removed": int((keep & seen_in_control).sum()),
                       "rows_left": int((keep & ~seen_in_control).sum()), "samples_left": len(samples)})
        keep &= ~seen_in_control
    counted = {g: members for g, members in groups.items() if g not in absent}
    if args.mode == "overall":
        used = [s for s in samples if not any(s in groups[g] for g in absent)]
        need = needed(args.min_valid, len(used), "--min_valid")
        if need > len(used):
            sys.exit(f"Error: --min_valid {args.min_valid} asks for more values than the {len(used)} samples.")
        passes = valid[used].sum(axis=1) >= need
        rule = f"fewer than {need} valid values in {len(used)} samples"
    else:
        if not counted:
            sys.exit("Error: every group is named in --absent_in_groups, so no group is left to count valid values in.")
        reached = pd.DataFrame(index=table.index)
        for g, members in counted.items():
            need = needed(args.min_valid, len(members), "--min_valid")
            if need > len(members):
                sys.exit(f"Error: --min_valid {args.min_valid} asks for more values than group {g} has samples ({len(members)}).")
            reached[g] = valid[members].sum(axis=1) >= need
            print(f"group {g}: needs {need} of {len(members)}; {int(reached[g].sum())} of {len(table)} rows reach it")
        wanted = {"every_group": len(counted), "any_group": 1, "min_groups": args.min_groups}[args.mode]
        if not 1 <= wanted <= len(counted):
            sys.exit(f"Error: --min_groups must be between 1 and the {len(counted)} groups counted; got {wanted}.")
        passes = reached.sum(axis=1) >= wanted
        rule = f"--min_valid {args.min_valid} reached in fewer than {wanted} of {len(counted)} group(s)"
    report.append({"rule": rule, "rows_removed": int((keep & ~passes).sum()), "rows_left": int((keep & passes).sum()), "samples_left": len(samples)})
    keep &= passes

    result = table.drop(columns=dropped)
    if args.zeros_as_missing:
        result[samples] = values[samples]
    result = result[keep]
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)
    summary = output.with_name(output.stem + "_filter_summary.csv")
    pd.DataFrame(report).to_csv(summary, index=False)
    for line in report[1:]:
        print(f"{line['rule']}: {line['rows_removed']} rows removed, {line['rows_left']} left")
    print(f"kept {len(result)} of {len(table)} rows and {len(samples)} samples; wrote {output.name}, {summary.name}")


if __name__ == "__main__":
    main()
