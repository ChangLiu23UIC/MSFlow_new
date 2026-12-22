#!/usr/bin/env python3
"""Normalise every sample to a reference: the value of named rows (bait, housekeeping protein, spike-in, tag)
in that sample, a per-sample factor from a file (protein amount, UV absorbance, cell count), or a control sample."""

import argparse
import json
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


def columns_named(values, table, what):
    """Column names given as separate values, comma-separated, or space-separated in one value."""
    names = []
    for value in [v.strip() for item in values or [] for v in str(item).split(",") if v.strip()]:
        pieces = value.split()
        names += pieces if value not in table.columns and all(p in table.columns for p in pieces) else [value]
    missing = [n for n in names if n not in table.columns]
    if missing:
        sys.exit(f"Error: {what} names column(s) that are not in the table: {', '.join(missing)}. "
                 f"Its columns: {', '.join(map(str, table.columns[:20]))}")
    return names


def reference_rows(table, wanted, columns):
    """Rows whose identifier is one of the wanted names: exact first, then without regard to case."""
    text = table[columns].astype(str).apply(lambda c: c.str.strip())
    rows = pd.Series(False, index=table.index)
    for name in wanted:
        hit = (text == name).any(axis=1)
        if not hit.any():
            hit = (text.apply(lambda c: c.str.lower()) == name.lower()).any(axis=1)
        if not hit.any():
            near = sorted({v for c in columns for v in text[c] if name.lower() in v.lower()})[:8]
            sys.exit(f"Error: reference '{name}' is not in column(s) {', '.join(columns)}."
                     + (f" Values that contain it: {', '.join(near)}" if near else f" First values: {', '.join(text[columns[0]].head(5))}"))
        rows |= hit
    return rows


def main():
    parser = argparse.ArgumentParser(description="Normalise samples to a reference row, a factor file or a control sample")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output", required=True, help="Normalised matrix (CSV)")
    parser.add_argument("--reference", nargs="+", help="Identifier(s) of the reference row(s): bait, housekeeping protein, spike-in")
    parser.add_argument("--reference_column", help="Column to look the reference up in (default: every identifier column)")
    parser.add_argument("--reference_combine", default="sum", choices=["sum", "mean", "median", "geometric_mean"])
    parser.add_argument("--input_factors", help="Table with one factor per sample (sample name, factor)")
    parser.add_argument("--factor_column", help="Column of the factor table to use (default: its first numeric column)")
    parser.add_argument("--background_samples", nargs="+", help="Control sample columns whose mean is subtracted from every sample first")
    parser.add_argument("--control_map", help='JSON: control sample -> the samples divided by it, e.g. {"ctrl_b1": ["a_b1","b_b1"]}')
    parser.add_argument("--input_scale", default="raw", choices=["raw", "log2"])
    parser.add_argument("--keep_scale", action="store_true")
    parser.add_argument("--drop_reference", action="store_true")
    parser.add_argument("--sample_columns", nargs="+", help="Sample columns (default: every numeric column that is not an identifier)")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    args = parser.parse_args()
    warnings.simplefilter("ignore", RuntimeWarning)

    reference = [v.strip() for item in args.reference or [] for v in item.split(",") if v.strip()]
    if not (reference or args.input_factors or args.control_map or args.background_samples):
        sys.exit("Error: nothing to normalise to. Give --reference (row names), --input_factors (a per-sample factor file), "
                 "--control_map (control samples) or --background_samples.")
    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    ids = [c for item in args.id_columns for c in item.replace(",", " ").split() if c in table.columns]
    if args.sample_columns:
        samples = columns_named(args.sample_columns, table, "--sample_columns")
    else:
        samples = [c for c in table.columns if c not in ids and c != args.reference_column and pd.api.types.is_numeric_dtype(table[c])]
    if not ids:
        ids = [c for c in table.columns if c not in samples]
    if not samples:
        sys.exit(f"Error: no numeric sample columns found. Name them with --sample_columns. Columns: {', '.join(map(str, table.columns[:20]))}")
    log = args.input_scale == "log2"
    values = table[samples].apply(pd.to_numeric, errors="coerce")
    raw = 2.0 ** values if log else values
    dropped = []

    if args.background_samples:
        background = columns_named(args.background_samples, table, "--background_samples")
        level = raw[background].mean(axis=1).fillna(0)          # not seen in the control: nothing to subtract
        raw = raw.sub(level, axis=0).clip(lower=0)              # signal not above the control counts as none
        dropped += background
        print(f"Subtracted the mean of {', '.join(background)} from every sample ({int((level > 0).sum())} rows had background)")

    report = pd.DataFrame({"sample": [s for s in samples if s not in dropped]}).set_index("sample")
    factor = pd.Series(1.0, index=report.index)
    rows = pd.Series(False, index=table.index)
    if reference:
        where = [args.reference_column] if args.reference_column else ids
        if args.reference_column and args.reference_column not in table.columns:
            sys.exit(f"Error: no column '{args.reference_column}' (--reference_column). Columns: {', '.join(map(str, table.columns[:20]))}")
        rows = reference_rows(table, reference, where)
        block = raw.loc[rows, report.index]
        block = block.where(block > 0)
        if args.reference_combine == "geometric_mean":
            level = 2.0 ** np.log2(block).mean()
        else:
            level = block.sum(min_count=1) if args.reference_combine == "sum" else block.agg(args.reference_combine)
        report["reference_value"] = level
        factor *= level
        print(f"Reference: {int(rows.sum())} row(s) for {', '.join(reference)}, combined by {args.reference_combine}")
    if args.input_factors:
        factors = read_table(args.input_factors)
        numeric = [c for c in factors.columns[1:] if pd.api.types.is_numeric_dtype(factors[c])]
        name = args.factor_column or (numeric[0] if numeric else None)
        if name not in factors.columns:
            sys.exit(f"Error: the factor table {Path(args.input_factors).name} has no "
                     + (f"column '{name}'" if name else "numeric column after the sample names")
                     + f". Its columns: {', '.join(map(str, factors.columns))}")
        given = pd.to_numeric(factors.set_index(factors[factors.columns[0]].astype(str))[name], errors="coerce")
        absent = [s for s in report.index if s not in given.index]
        if absent:
            sys.exit(f"Error: the factor table has no row for sample(s) {', '.join(absent)}. "
                     f"Its first column ('{factors.columns[0]}') holds: {', '.join(given.index[:10])}")
        report["external_factor"] = given.reindex(report.index)
        factor *= report["external_factor"]
        print(f"Factors read from column '{name}' of {Path(args.input_factors).name}")
    factor = factor.where(factor > 0)
    report["factor"] = factor
    unusable = factor.index[factor.isna()].tolist()
    if unusable and len(unusable) == len(factor):
        sys.exit("Error: the reference has no value above 0 in any sample, so nothing can be normalised to it.")
    if unusable:
        print(f"No reference value in {', '.join(unusable)}: these samples are left empty")
    kept = list(report.index)
    result = raw[kept].div(factor, axis=1)
    if args.keep_scale:
        # Put the numbers back near the original scale: the factors are divided by their own mean
        # (the geometric mean on log2 data, so that it is a plain shift there).
        scale = 2.0 ** np.log2(factor).mean() if log else factor.mean()
        result *= scale
        report["factor"] = factor / scale

    if args.control_map:
        try:
            control_map = json.loads(args.control_map)
            assert isinstance(control_map, dict) and control_map
        except (ValueError, AssertionError):
            sys.exit('Error: --control_map must be JSON like {"ctrl_b1": ["a_b1", "b_b1"], "ctrl_b2": ["a_b2", "b_b2"]}; got: ' + args.control_map[:200])
        ratios = {}
        for control, members in control_map.items():
            members = [members] if isinstance(members, str) else [str(m) for m in members]
            unknown = [s for s in [control, *members] if s not in kept]
            if unknown:
                sys.exit(f"Error: --control_map names {', '.join(unknown)}, which is not among the sample columns: {', '.join(kept[:20])}")
            bottom = result[control].where(result[control] > 0)
            for member in members:
                ratios[member] = result[member] / bottom
        result = pd.DataFrame(ratios, index=table.index)
        dropped += [s for s in kept if s not in ratios]
        kept = [s for s in kept if s in ratios]
        result = result[kept]
        print(f"Each sample divided by its control sample ({len(control_map)} controls); the control columns are left out")

    if log:
        result = np.log2(result.where(result > 0))
    out = table.drop(columns=dropped).copy()
    out[kept] = result
    if args.drop_reference:
        out = out[~rows]
    path = Path(args.output)
    path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(path, index=False)
    factors_path = path.with_name(path.stem + "_factors.csv")
    report.reset_index().to_csv(factors_path, index=False)
    for sample, value in report["factor"].head(12).items():
        print(f"  {sample}: divided by {value:.6g}")
    print(f"Wrote {path.name} ({len(out)} rows, {len(kept)} samples, {'log2' if log else 'raw scale'}) and {factors_path.name}")


if __name__ == "__main__":
    main()
