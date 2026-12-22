#!/usr/bin/env python3
"""Proteins found in one group and not in another: presence / absence calls from the valid values of each group."""

import argparse
import json
import math
import re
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
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def read_groups(text, table):
    """--group_dict as JSON text or a JSON file: {"control": ["s1", "s2"], "bait": ["s3", "s4"]}."""
    try:
        groups = json.loads(Path(text).read_text(encoding="utf-8") if not text.lstrip().startswith("{") and Path(text).is_file() else text)
        assert isinstance(groups, dict) and len(groups) >= 2
    except (ValueError, AssertionError, OSError):
        sys.exit('Error: --group_dict must be JSON with two or more groups, like {"control": ["s1", "s2"], "bait": ["s3", "s4"]}; got: ' + text[:200])
    groups = {str(g): [samples] if isinstance(samples, str) else [str(s) for s in samples] for g, samples in groups.items()}
    missing = [s for samples in groups.values() for s in samples if s not in table.columns]
    if missing:
        sys.exit(f"Error: --group_dict names sample column(s) that are not in the table: {', '.join(missing)}. "
                 f"Its columns: {', '.join(map(str, table.columns[:20]))}")
    return groups


def main():
    parser = argparse.ArgumentParser(description="Presence / absence of proteins between groups")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--group_dict", required=True, help="JSON: group name -> sample columns")
    parser.add_argument("--min_present", type=int, default=2)
    parser.add_argument("--min_present_fraction", type=float)
    parser.add_argument("--max_absent", type=int, default=0)
    parser.add_argument("--min_value", type=float)
    parser.add_argument("--input_scale", default="raw", choices=["raw", "log2"])
    parser.add_argument("--pseudo_fc", action="store_true")
    parser.add_argument("--fill_value", default="min", help="min, half_min or a number")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    groups = read_groups(args.group_dict, table)
    samples = list(dict.fromkeys(s for members in groups.values() for s in members))
    ids = [c for item in args.id_columns for c in re.split(r"[,\s]+", item) if c in table.columns and c not in samples]
    if not ids:
        ids = [c for c in table.columns if c not in samples and not pd.api.types.is_numeric_dtype(table[c])]
    if args.min_present_fraction is not None and not 0 < args.min_present_fraction <= 1:
        sys.exit(f"Error: --min_present_fraction is a share of the replicates, above 0 and at most 1; got {args.min_present_fraction:g}")
    if args.min_present < 1 or args.max_absent < 0:
        sys.exit("Error: --min_present must be 1 or more and --max_absent 0 or more.")

    values = table[samples].apply(pd.to_numeric, errors="coerce")
    if args.min_value is not None:
        valid = values >= args.min_value
    elif args.input_scale == "raw":
        valid = values.notna() & (values != 0)          # a 0 intensity or count is "not detected"
    else:
        valid = values.notna()
    values = values.where(valid)

    out = table[ids].copy()
    present, absent, means = {}, {}, {}
    for group, members in groups.items():
        n = valid[members].sum(axis=1)
        need = math.ceil(args.min_present_fraction * len(members) - 1e-9) if args.min_present_fraction is not None else args.min_present
        if need > len(members):
            print(f"'{group}' has {len(members)} samples, fewer than --min_present {need}: present there means valid in all {len(members)}")
            need = len(members)
        if args.max_absent >= need:
            sys.exit(f"Error: --max_absent {args.max_absent} is not below the {need} valid values that make a protein present in "
                     f"'{group}', so a protein could be present and absent at once.")
        present[group], absent[group] = n >= need, n <= args.max_absent
        means[group] = values[members].mean(axis=1)
        out[f"{group}_n_valid"] = n
        out[f"{group}_call"] = np.select([present[group], absent[group]], ["present", "absent"], "unclear")
        print(f"{group}: present = valid in >= {need} of {len(members)}, absent = valid in <= {args.max_absent}; "
              f"{int(present[group].sum())} present, {int(absent[group].sum())} absent")

    is_present = pd.DataFrame(present)
    out["pattern"] = [" + ".join(g for g in groups if row[g]) or "none" for row in is_present.to_dict("records")]
    exclusive = pd.Series("", index=table.index)
    for group in groups:
        only = present[group] & pd.DataFrame({g: absent[g] for g in groups if g != group}).all(axis=1)
        exclusive[only] = group
    out["exclusive_to"] = exclusive

    if args.pseudo_fc:
        # Not a measurement: the group where the protein is absent is given one fixed low value.
        lowest = np.nanmin(values.to_numpy(dtype=float)) if valid.to_numpy().any() else np.nan
        if args.fill_value == "min":
            fill = lowest
        elif args.fill_value == "half_min":
            fill = lowest / 2 if args.input_scale == "raw" else lowest - 1
        else:
            try:
                fill = float(args.fill_value)
            except ValueError:
                sys.exit(f"Error: --fill_value must be min, half_min or a number; got '{args.fill_value}'")
        if args.input_scale == "raw" and not fill > 0:
            sys.exit(f"Error: the value standing in for 'absent' must be above 0 on the raw scale; it is {fill:g}")
        names = list(groups)
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                top = means[a].where(present[a] & absent[b], fill).where((present[a] & absent[b]) | (present[b] & absent[a]))
                bottom = means[b].where(present[b] & absent[a], fill)
                out[f"pseudo_log2FC_{a}_vs_{b}"] = np.log2(top / bottom) if args.input_scale == "raw" else top - bottom
        print(f"Pseudo fold changes for on/off proteins: absent groups stand at {fill:g}")

    folder = Path(args.output_dir)
    folder.mkdir(parents=True, exist_ok=True)
    out.to_csv(folder / "presence_membership.csv", index=False)
    written = ["presence_membership.csv"]
    for group, members in groups.items():
        chosen = exclusive == group
        only = pd.concat([table.loc[chosen, ids], out.loc[chosen, [f"{group}_n_valid"]], means[group][chosen].rename(f"{group}_mean")], axis=1)
        name = f"only_in_{re.sub(r'[^A-Za-z0-9_.-]+', '_', group)}.csv"
        only.to_csv(folder / name, index=False)
        written.append(name)
        print(f"Only in {group}: {len(only)}")
    summary = out["pattern"].value_counts().rename_axis("pattern").reset_index(name="count")
    summary["exclusive"] = [int(((out["pattern"] == p) & (exclusive != "")).sum()) for p in summary["pattern"]]
    summary.to_csv(folder / "presence_summary.csv", index=False)
    print(f"Wrote {', '.join(written)} and presence_summary.csv in {folder.name}")


if __name__ == "__main__":
    main()
