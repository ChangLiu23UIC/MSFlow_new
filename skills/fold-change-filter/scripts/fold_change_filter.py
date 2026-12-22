#!/usr/bin/env python3
"""Call proteins up or down by a fold change cutoff, alone or together with a p or q column that is already there.

The fold change comes from a column of a results table, or is computed here from two groups of sample
columns (treatment over control, bait over the highest of several controls). No test is run.
The rank score written when a p column is given is log2FC x -log10(p) (the pi-value of Xiao et al. 2014,
Bioinformatics 30:801).
"""

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

FC_NAMES = ["log2FC", "log2FoldChange", "logFC", "log2_fold_change", "log2fc", "log2 ratio", "Log2 Ratio"]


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


def column(table, name, what):
    if name not in table.columns:
        sys.exit(f"Error: no column '{name}' ({what}). Columns: {', '.join(map(str, table.columns[:20]))}")
    return pd.to_numeric(table[name], errors="coerce")


def main():
    parser = argparse.ArgumentParser(description="Up / down calls from a fold change cutoff")
    parser.add_argument("--input", required=True, help="Results table with a fold change column, or a sample matrix")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--fc_column", help="Column with the fold change (default: log2FC or a like name)")
    parser.add_argument("--fc_scale", default="log2", choices=["log2", "ratio"])
    parser.add_argument("--reverse_fc_column", help="Fold change of the label-swap experiment")
    parser.add_argument("--group1_samples", nargs="+", help="Control (denominator) sample columns")
    parser.add_argument("--group2_samples", nargs="+", help="Treatment or bait (numerator) sample columns")
    parser.add_argument("--more_controls", help='JSON: further control groups, e.g. {"beads": ["b1","b2"], "IgG": ["i1","i2"]}')
    parser.add_argument("--input_scale", default="raw", choices=["raw", "log2"])
    parser.add_argument("--rule", default="group_mean", choices=["group_mean", "every_pair"])
    parser.add_argument("--fc_threshold", type=float, default=2.0)
    parser.add_argument("--fc_threshold_down", type=float)
    parser.add_argument("--threshold_scale", default="ratio", choices=["ratio", "log2"])
    parser.add_argument("--direction", default="both", choices=["both", "up", "down"])
    parser.add_argument("--p_column", help="Existing p-value column to require as well")
    parser.add_argument("--p_threshold", type=float, default=0.05)
    parser.add_argument("--q_column", help="Existing q-value / adjusted p column to require as well")
    parser.add_argument("--q_threshold", type=float, default=0.05)
    parser.add_argument("--min_value", type=float)
    parser.add_argument("--min_value_replicates", type=int)
    parser.add_argument("--pseudocount", type=float, default=0.0)
    parser.add_argument("--missing_as_zero", action="store_true")
    parser.add_argument("--top_n", type=int)
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    args = parser.parse_args()
    warnings.simplefilter("ignore", RuntimeWarning)     # 0/0 and log2(0) are meant to come out empty or infinite

    if args.threshold_scale == "ratio":
        if args.fc_threshold <= 0 or (args.fc_threshold_down is not None and args.fc_threshold_down <= 0):
            sys.exit("Error: a fold change threshold given as a ratio must be above 0 (for example 2 and 0.5). "
                     "For log2 thresholds set --threshold_scale log2.")
        up = abs(np.log2(args.fc_threshold))
        down = -abs(np.log2(args.fc_threshold_down)) if args.fc_threshold_down is not None else -up
    else:
        up = abs(args.fc_threshold)
        down = -abs(args.fc_threshold_down) if args.fc_threshold_down is not None else -up

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    from_matrix = bool(args.group1_samples or args.group2_samples)
    pair_up = pair_down = enough_up = enough_down = None

    if from_matrix:
        if not (args.group1_samples and args.group2_samples):
            sys.exit("Error: give both --group1_samples (control) and --group2_samples (treatment or bait).")
        control = columns_named(args.group1_samples, table, "--group1_samples")
        treated = columns_named(args.group2_samples, table, "--group2_samples")
        controls = {"group1": control}
        if args.more_controls:
            try:
                more = json.loads(args.more_controls)
                more = more if isinstance(more, dict) else {f"control{i + 2}": m for i, m in enumerate(more)}
            except ValueError:
                sys.exit('Error: --more_controls must be JSON like {"beads": ["b1","b2"], "IgG": ["i1","i2"]}; got: ' + args.more_controls[:200])
            for name, members in more.items():
                controls[str(name)] = columns_named([members] if isinstance(members, str) else members, table, f"--more_controls '{name}'")
        samples = list(dict.fromkeys(treated + [s for members in controls.values() for s in members]))
        ids = [c for item in args.id_columns for c in item.replace(",", " ").split() if c in table.columns and c not in samples]
        if not ids:
            ids = [c for c in table.columns if c not in samples and not pd.api.types.is_numeric_dtype(table[c])]
        values = table[samples].apply(pd.to_numeric, errors="coerce")
        if args.missing_as_zero and args.input_scale == "raw":
            values = values.fillna(0)
        raw = values if args.input_scale == "raw" else 2.0 ** values
        out = table[ids].copy()
        mean_treated = values[treated].mean(axis=1)
        control_means = pd.DataFrame({name: values[members].mean(axis=1) for name, members in controls.items()})
        mean_control = control_means.max(axis=1)        # several controls: the highest is the one to beat
        out["mean_group2"], out["mean_group1"] = mean_treated, control_means["group1"]
        if len(controls) > 1:
            for name in list(controls)[1:]:
                out[f"mean_{name}"] = control_means[name]
            out["control_used"] = control_means.idxmax(axis=1).where(mean_control.notna())
        if args.input_scale == "raw":
            log2fc = np.log2((mean_treated + args.pseudocount) / (mean_control + args.pseudocount))
        else:
            log2fc = mean_treated - mean_control
        if args.rule == "every_pair":
            if len(controls) > 1 or len(treated) != len(control):
                sys.exit(f"Error: --rule every_pair pairs the samples in the order listed, so it needs one control group with as many "
                         f"samples as group 2 (group1: {len(control)}, group2: {len(treated)}, control groups: {len(controls)}).")
            pairs = pd.DataFrame({f"log2FC_pair{i + 1}": np.log2((raw[t] + args.pseudocount) / (raw[c] + args.pseudocount))
                                  if args.input_scale == "raw" else values[t] - values[c]
                                  for i, (t, c) in enumerate(zip(treated, control))})
            out = pd.concat([out, pairs], axis=1)
            pair_up, pair_down = (pairs >= up).all(axis=1), (pairs <= down).all(axis=1)
        if args.min_value is not None:
            need_up = args.min_value_replicates or len(treated)
            need_down = args.min_value_replicates or len(control)
            enough_up = (raw[treated] >= args.min_value).sum(axis=1) >= min(need_up, len(treated))
            enough_down = (raw[control] >= args.min_value).sum(axis=1) >= min(need_down, len(control))
        print(f"Fold change of group 2 ({len(treated)} samples) over " +
              (f"the highest of {len(controls)} control groups" if len(controls) > 1 else f"group 1 ({len(control)} samples)"))
    else:
        if args.rule == "every_pair" or args.min_value is not None or args.more_controls:
            sys.exit("Error: --rule every_pair, --min_value and --more_controls work on sample columns: "
                     "give --group1_samples and --group2_samples.")
        name = args.fc_column or next((c for c in FC_NAMES if c in table.columns), None)
        if not name:
            sys.exit("Error: no fold change column found. Name it with --fc_column (and --fc_scale ratio if it is not log2), "
                     f"or give --group1_samples and --group2_samples. Columns: {', '.join(map(str, table.columns[:20]))}")

        def as_log2(column_name, what):
            numbers = column(table, column_name, what)
            return numbers if args.fc_scale == "log2" else np.log2(numbers.where(numbers > 0))

        out = table.copy()
        log2fc = as_log2(name, "--fc_column")
        print(f"Fold change read from column '{name}' ({args.fc_scale})")
        if args.reverse_fc_column:
            # Label swap: a real change is above the cutoff one way and below it the other way.
            reverse = as_log2(args.reverse_fc_column, "--reverse_fc_column")
            out["log2FC_forward"], out["log2FC_reverse"] = log2fc, reverse
            pair_up, pair_down = (log2fc >= up) & (reverse <= down), (log2fc <= down) & (reverse >= up)
            log2fc = (log2fc - reverse) / 2
            print(f"Label swap: '{args.reverse_fc_column}' must point the other way")

    is_up, is_down = log2fc >= up, log2fc <= down
    if pair_up is not None:
        is_up, is_down = is_up & pair_up, is_down & pair_down
    if enough_up is not None:
        is_up, is_down = is_up & enough_up, is_down & enough_down
    for name, limit, standard in ((args.p_column, args.p_threshold, "p_value"), (args.q_column, args.q_threshold, "adj_p_value")):
        if name:
            numbers = column(table, name, standard.replace("_", " ") + " column")
            passes = numbers <= limit
            is_up, is_down = is_up & passes, is_down & passes
            if standard not in out.columns:
                out[standard] = numbers
    if args.direction == "up":
        is_down &= False
    if args.direction == "down":
        is_up &= False

    regulation = pd.Series("unchanged", index=table.index)
    regulation[is_up], regulation[is_down] = "up", "down"
    regulation[log2fc.isna()] = "not_quantified"
    if args.top_n:
        changed = log2fc[regulation.isin(["up", "down"])].abs().sort_values(ascending=False, kind="stable")
        regulation[changed.index[args.top_n:]] = "unchanged"
    for name in ("log2FC", "fold_change", "regulation", "significant", "rank_score"):
        out = out.drop(columns=name, errors="ignore")
    out["log2FC"], out["fold_change"] = log2fc, 2.0 ** log2fc
    if args.p_column:
        out["rank_score"] = log2fc * -np.log10(column(table, args.p_column, "--p_column"))
    out["regulation"] = regulation
    out["significant"] = regulation.isin(["up", "down"])

    counts = regulation.value_counts().reindex(["up", "down", "unchanged", "not_quantified"], fill_value=0)
    summary = pd.DataFrame({"regulation": [*counts.index, "total"], "count": [*counts.values, len(out)]})
    folder = Path(args.output_dir)
    folder.mkdir(parents=True, exist_ok=True)
    out.to_csv(folder / "fold_change_calls.csv", index=False)
    summary.to_csv(folder / "fold_change_summary.csv", index=False)
    print(f"Cutoffs: up at log2FC >= {up:.4g} (x{2 ** up:.3g}), down at log2FC <= {down:.4g} (x{2 ** down:.3g})"
          + (f", {args.p_column} <= {args.p_threshold:g}" if args.p_column else "")
          + (f", {args.q_column} <= {args.q_threshold:g}" if args.q_column else ""))
    print(", ".join(f"{k}: {v}" for k, v in counts.items()))
    print(f"Wrote fold_change_calls.csv ({len(out)} rows) and fold_change_summary.csv in {folder.name}")


if __name__ == "__main__":
    main()
