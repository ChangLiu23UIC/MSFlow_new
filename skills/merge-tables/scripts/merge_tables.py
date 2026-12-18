#!/usr/bin/env python3
"""Join two or more tables on a key column, or stack their rows."""

import argparse
import sys
from pathlib import Path

import pandas as pd


def read(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def main():
    parser = argparse.ArgumentParser(description="Merge tables on a key column, or stack their rows")
    parser.add_argument("--inputs", nargs="+", required=True, help="Two or more tables")
    parser.add_argument("--output", required=True)
    parser.add_argument("--on", default="Protein", help="Key column, in every table")
    parser.add_argument("--how", default="outer", choices=["inner", "outer", "left", "right"])
    parser.add_argument("--mode", default="join", choices=["join", "concat"])
    parser.add_argument("--suffixes", default="_x,_y", help="Endings for columns two tables share, one per table")
    args = parser.parse_args()

    paths = [p for item in args.inputs for p in item.split(",") if p.strip()]
    if len(paths) < 2:
        sys.exit("Error: give two or more tables to merge.")
    tables = [read(p) for p in paths]
    for path, table in zip(paths, tables):
        print(f"{Path(path).name}: {len(table)} rows, {len(table.columns)} columns")

    if args.mode == "concat":
        merged = pd.concat(tables, ignore_index=True)
    else:
        for path, table in zip(paths, tables):
            if args.on not in table.columns:
                sys.exit(f"Error: {Path(path).name} has no column '{args.on}'. Its columns: {', '.join(map(str, table.columns[:12]))}")
            if table[args.on].duplicated().any():
                sys.exit(f"Error: '{args.on}' has repeated values in {Path(path).name}, so its rows cannot be matched one to one.")
        endings = [s for s in args.suffixes.split(",") if s]
        endings += [f"_{n}" for n in range(len(endings) + 1, len(tables) + 1)]      # past the ones given: _3, _4, ...
        shared = {c for i, t in enumerate(tables) for c in t.columns if c != args.on and any(c in o.columns for j, o in enumerate(tables) if j != i)}
        # A column of text that several tables share (a gene name, a description) is one column: the first table
        # that has a value gives it. A shared column of numbers is kept once per table, with the table's ending.
        text = {c for c in shared if all(not pd.api.types.is_numeric_dtype(t[c]) for t in tables if c in t.columns)}
        notes = {}
        for c in text:
            notes[c] = pd.concat([t.set_index(args.on)[c] for t in tables if c in t.columns]).dropna()
            notes[c] = notes[c][~notes[c].index.duplicated()]
        tables = [t.drop(columns=[c for c in text if c in t.columns]).rename(
            columns={c: f"{c}{endings[i]}" for c in shared - text if c in t.columns}) for i, t in enumerate(tables)]
        merged = tables[0]
        for table in tables[1:]:
            merged = merged.merge(table, on=args.on, how=args.how)
        for n, c in enumerate(sorted(text)):
            merged.insert(1 + n, c, merged[args.on].map(notes[c]))

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(out, index=False)
    print(f"Wrote {out.name}: {len(merged)} rows, {len(merged.columns)} columns")


if __name__ == "__main__":
    main()
