#!/usr/bin/env python3
"""Annotate a results table or protein list against reference tables, and count the categories.

Each reference (MitoCarta, the matrisome, ExoCarta, a localisation table, a marker list, a published
hit list) is matched on an identifier column. Counts per category are given overall and among the
regulated proteins, with Fisher's exact test of each category among the regulated against the rest
of the table, and the log2 fold changes of a category are compared with all other proteins by the
Mann-Whitney U test (both from scipy), corrected by Benjamini-Hochberg.
"""

import argparse
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

PADJ_NAMES = ["adj_p_value", "padj", "adj.P.Val", "FDR", "q_value", "qvalue"]


def read_table(path, sheet=None):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        if sheet is None:
            return pd.read_excel(path)
        try:
            return pd.read_excel(path, sheet_name=int(sheet) if str(sheet).isdigit() else sheet)
        except ValueError as error:
            sys.exit(f"Error: {path.name} has no sheet '{sheet}': {error}")
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    table = pd.read_csv(path, sep="\t")
    if len(table.columns) == 1 and path.suffix.lower() == ".txt":      # a bare list of names, one per line: no header
        first = str(table.columns[0])
        if not re.search(r"(?i)gene|protein|symbol|name|accession|^id$|identifier", first):
            table = pd.read_csv(path, sep="\t", header=None, names=["id"])
    return table


def split_list(values):
    return [v.strip() for item in values or [] for v in str(item).split(",") if v.strip()]


def keys(value, separator, ignore_case):
    """The identifiers in one cell: 'P1;P2' names two."""
    if pd.isna(value):
        return []
    parts = [p.strip() for p in (str(value).split(separator) if separator else [str(value)])]
    return [p.upper() if ignore_case else p for p in parts if p and p.lower() != "nan"]


def safe(name):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(name)).strip("_") or "reference"


def bh(p):
    p = pd.Series(p, dtype=float)
    adjusted = pd.Series(np.nan, index=p.index)
    if p.notna().any():
        adjusted[p.notna()] = multipletests(p[p.notna()], method="fdr_bh")[1]
    return adjusted.values


def regulated_rows(table, args):
    """Which rows are regulated, and how that was decided. None if the table has nothing to decide by."""
    fold = pd.to_numeric(table[args.logfc_column], errors="coerce") if args.logfc_column in table.columns else None
    if args.significant_column in table.columns:
        flag = table[args.significant_column]
        if flag.dtype != bool:
            flag = flag.astype(str).str.strip().str.lower().isin(["true", "1", "yes", "+", "up", "down"])
        return flag.astype(bool), fold, f"column '{args.significant_column}'"
    padj = args.padj_column if args.padj_column in table.columns else next((c for c in PADJ_NAMES if c in table.columns), None)
    if padj and fold is not None:
        flag = (pd.to_numeric(table[padj], errors="coerce") <= args.padj_threshold) & (fold.abs() >= args.fc_threshold)
        return flag, fold, f"{padj} <= {args.padj_threshold:g} and |{args.logfc_column}| >= {args.fc_threshold:g}"
    return None, fold, ""


def main():
    parser = argparse.ArgumentParser(description="Annotate proteins against reference lists and count the categories")
    parser.add_argument("--input", required=True, help="Results table or protein list")
    parser.add_argument("--input_references", nargs="+", required=True, help="One or more reference tables")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--id_column", default="Gene", help="Column of the input to match on")
    parser.add_argument("--reference_id_column", help="Column of the reference to match on (default: id_column if it has one, else its first column)")
    parser.add_argument("--annotation_columns", nargs="+", help="Reference columns to add (default: all its other columns)")
    parser.add_argument("--category_columns", nargs="+", help="Annotation columns to count by (default: text columns with few distinct values)")
    parser.add_argument("--reference_names", nargs="+", help="A short name per reference (default: the file name)")
    parser.add_argument("--reference_sheet", help="Sheet of an Excel reference, by name or number from 0")
    parser.add_argument("--id_separator", default=";", help="Separator between several identifiers in one cell")
    parser.add_argument("--ignore_case", action="store_true", help="Match identifiers without regard to letter case")
    parser.add_argument("--max_categories", type=int, default=25, help="Most distinct values for a column to be counted by default")
    parser.add_argument("--significant_column", default="significant")
    parser.add_argument("--logfc_column", default="log2FC")
    parser.add_argument("--padj_column", default="adj_p_value")
    parser.add_argument("--padj_threshold", type=float, default=0.05)
    parser.add_argument("--fc_threshold", type=float, default=1.0, help="Absolute log2 fold change, used when there is no significant column")
    args = parser.parse_args()

    table = read_table(args.input)
    if args.id_column not in table.columns and len(table.columns) == 1:      # a bare protein list: its one column is the identifier
        args.id_column = table.columns[0]
    if args.id_column not in table.columns:
        sys.exit(f"Error: {Path(args.input).name} has no column '{args.id_column}' to match on. "
                 f"Its columns: {', '.join(map(str, table.columns[:15]))}")
    print(f"{Path(args.input).name}: {len(table)} rows")
    row_keys = [keys(v, args.id_separator, args.ignore_case) for v in table[args.id_column]]

    paths = split_list(args.input_references)
    names = split_list(args.reference_names) or [safe(Path(p).stem) for p in paths]
    if len(names) != len(paths) or len(set(names)) != len(names):
        sys.exit(f"Error: {len(paths)} reference table(s) but the names are {names}; give one distinct --reference_names per table.")
    wanted, count_by = split_list(args.annotation_columns), split_list(args.category_columns)
    annotated = table.copy()
    categories = []          # (source, column, is a membership column)
    coverage, absent = [], []
    for path, name in zip(paths, names):
        reference = read_table(path, args.reference_sheet)
        id_col = args.reference_id_column or (args.id_column if args.id_column in reference.columns else reference.columns[0])
        if id_col not in reference.columns:
            sys.exit(f"Error: {Path(path).name} has no column '{id_col}' to match on. "
                     f"Its columns: {', '.join(map(str, reference.columns[:15]))}")
        extra = [c for c in (wanted or reference.columns) if c != id_col and c in reference.columns]
        missing = [c for c in wanted if c not in reference.columns]
        if missing and len(paths) == 1:
            sys.exit(f"Error: {Path(path).name} has no annotation column(s) {', '.join(missing)}. "
                     f"Its columns: {', '.join(map(str, reference.columns[:15]))}")
        lookup = {}                                  # identifier -> the reference row that names it first
        for n, value in enumerate(reference[id_col]):
            for key in keys(value, args.id_separator, args.ignore_case):
                lookup.setdefault(key, n)
        hits = [list(dict.fromkeys(lookup[k] for k in ks if k in lookup)) for ks in row_keys]
        member = f"in_{name}"
        annotated[member] = [bool(h) for h in hits]
        categories.append((name, member, True))
        for col in extra:
            new = col if col not in annotated.columns else f"{col}_{name}"
            values = reference[col].tolist()
            # a protein group that matches several reference rows takes each distinct value, joined by ';'
            annotated[new] = [";".join(dict.fromkeys(str(values[i]) for i in h if pd.notna(values[i]))) or np.nan for h in hits]
            text = not pd.api.types.is_numeric_dtype(reference[col])
            if new in count_by or col in count_by or (not count_by and text and annotated[new].nunique() <= args.max_categories):
                categories.append((name, new, False))
        seen = {k for ks in row_keys for k in ks}
        found = [k for k in lookup if k in seen]
        coverage.append({"reference": name, "file": Path(path).name, "n_reference_ids": len(lookup), "n_found_in_input": len(found),
                         "percent_of_reference_found": 100 * len(found) / len(lookup) if lookup else np.nan,
                         "n_input_rows": len(table), "n_input_rows_matched": int(annotated[member].sum()),
                         "percent_of_input_matched": 100 * annotated[member].mean()})
        absent += [{"reference": name, "id": k} for k in lookup if k not in seen]
        print(f"{Path(path).name} ({name}): {len(reference)} rows matched on '{id_col}'; {int(annotated[member].sum())} of {len(table)} "
              f"input rows are in it; adds {len(extra)} column(s)")
    unknown = [c for c in count_by if c not in annotated.columns]
    if unknown:
        sys.exit(f"Error: --category_columns names {', '.join(unknown)}, which no reference added. "
                 f"Annotation columns: {', '.join(c for c in annotated.columns if c not in table.columns)}")

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    annotated.to_csv(out / "annotated_table.csv", index=False)
    pd.DataFrame(coverage).to_csv(out / "reference_coverage.csv", index=False)
    pd.DataFrame(absent, columns=["reference", "id"]).to_csv(out / "reference_not_found.csv", index=False)
    written = ["annotated_table.csv", "reference_coverage.csv", "reference_not_found.csv"]

    regulated, fold, how = regulated_rows(table, args)
    print(f"Regulated: {int(regulated.sum())} of {len(table)} rows ({how})" if regulated is not None
          else f"No '{args.significant_column}' column and no adjusted p-value with '{args.logfc_column}': counts are given for all rows only")
    counts, spread = [], []
    for source, col, membership in categories:
        if membership:
            groups = {source: annotated[col]}
        else:       # a row annotated 'a;b' belongs to both categories
            cells = annotated[col].map(lambda v: [] if pd.isna(v) else [x for x in str(v).split(";") if x])
            groups = {value: cells.map(lambda c, value=value: value in c) for value in sorted({x for c in cells for x in c})}
        for value, inside in groups.items():
            inside = inside.astype(bool)
            row = {"reference": source, "column": col, "category": value, "n_total": int(inside.sum()), "percent_of_total": 100 * inside.mean()}
            if regulated is not None:
                both = int((inside & regulated).sum())
                row.update({"n_regulated": both, "percent_of_regulated": 100 * both / regulated.sum() if regulated.sum() else np.nan})
                if fold is not None:
                    row.update({"n_up": int((inside & regulated & (fold > 0)).sum()), "n_down": int((inside & regulated & (fold < 0)).sum())})
                square = [[both, int((inside & ~regulated).sum())], [int((~inside & regulated).sum()), int((~inside & ~regulated).sum())]]
                row["odds_ratio"], row["p_value"] = stats.fisher_exact(square)
            counts.append(row)
            if fold is not None:
                here, rest = fold[inside].dropna(), fold[~inside].dropna()
                if len(here):
                    spread.append({"reference": source, "column": col, "category": value, "n": len(here), "mean_log2FC": here.mean(),
                                   "median_log2FC": here.median(), "sd_log2FC": here.std(ddof=1) if len(here) > 1 else np.nan,
                                   "q25": here.quantile(0.25), "q75": here.quantile(0.75), "min": here.min(), "max": here.max(),
                                   "median_log2FC_rest": rest.median() if len(rest) else np.nan,
                                   "p_value": stats.mannwhitneyu(here, rest, alternative="two-sided").pvalue if len(rest) else np.nan,
                                   "_values": here.values})
    counts = pd.DataFrame(counts)
    if "p_value" in counts.columns:
        counts["adj_p_value"] = bh(counts["p_value"])
    counts.to_csv(out / "category_counts.csv", index=False)
    written.append("category_counts.csv")

    if len(counts):
        shown = counts.sort_values("n_total").tail(40)
        labels = [c if m else f"{c} ({r})" for c, r, m in zip(shown["category"], shown["reference"], shown["column"].str.startswith("in_"))]
        fig, ax = plt.subplots(figsize=(7, max(2.2, 0.28 * len(shown) + 1.2)))
        ax.barh(range(len(shown)), shown["n_total"], color="#b8c4d0", label="all rows")
        if "n_regulated" in shown.columns:
            ax.barh(range(len(shown)), shown["n_regulated"], color="#c0392b", label="regulated")
            ax.legend(frameon=False, fontsize=8)
        ax.set_yticks(range(len(shown)), labels, fontsize=8)
        ax.set_xlabel("Number of proteins")
        fig.savefig(out / "category_counts.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        written.append("category_counts.png")

    if spread:
        spread = pd.DataFrame(spread)
        spread["adj_p_value"] = bh(spread["p_value"])
        spread.drop(columns="_values").to_csv(out / "category_log2fc.csv", index=False)
        shown = spread.sort_values("n").tail(40).sort_values("median_log2FC")
        fig, ax = plt.subplots(figsize=(7, max(2.2, 0.3 * len(shown) + 1.4)))
        ax.boxplot(list(shown["_values"]), vert=False, widths=0.6, flierprops={"markersize": 2}, medianprops={"color": "#c0392b"})
        ax.set_yticks(range(1, len(shown) + 1), [f"{c} (n={n})" for c, n in zip(shown["category"], shown["n"])], fontsize=8)
        ax.axvline(float(fold.median()), color="grey", lw=0.8, ls="--")
        ax.set_xlabel(f"{args.logfc_column} (dashed: median of all rows)")
        fig.savefig(out / "category_log2fc.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        written += ["category_log2fc.csv", "category_log2fc.png"]
    print(f"Wrote to {out}: {', '.join(written)}")


if __name__ == "__main__":
    main()
