#!/usr/bin/env python3
"""Summarise a peptide, precursor or PSM table to one row per protein (or per site).

Methods and where they come from:
  sum, mean, median, max   plain column statistics over the peptides of a protein
  topn                     Top3 / Hi3: mean of the N most intense peptides (Silva et al. 2006,
                           Mol Cell Proteomics 5:144)
  median_polish            Tukey median polish on log2 values (Tukey 1977; same steps and stopping
                           rule as R's medpolish with na.rm=TRUE); the protein value of a sample is
                           overall + column effect
  ibaq                     summed intensity divided by the number of theoretically observable
                           peptides (Schwanhaeusser et al. 2011, Nature 473:337; counted the way
                           MaxQuant does: in-silico digest without missed cleavages, 6 to 30 residues)
  best_row                 the single row with the fewest missing values, ties broken by the highest
                           total intensity (used to collapse precursors to one phosphosite)
"""

import argparse
import json
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

# Numeric columns of a peptide table that are not samples.
NOT_SAMPLES = {"charge", "length", "mass", "m/z", "mz", "score", "pep", "q-value", "qvalue", "q_value", "rt",
               "retention time", "missed cleavages", "start", "end", "position", "site"}
CUT = {"trypsin": r"(?<=[KR])(?!P)", "trypsin_p": r"(?<=[KR])", "lysc": r"(?<=K)"}
# Average residue masses in Da, for the mass fraction.
RESIDUE_MASS = {"G": 57.0513, "A": 71.0779, "S": 87.0773, "P": 97.1152, "V": 99.1311, "T": 101.1039, "C": 103.1429,
                "L": 113.1576, "I": 113.1576, "N": 114.1026, "D": 115.0874, "Q": 128.1292, "K": 128.1723,
                "E": 129.1140, "M": 131.1961, "H": 137.1393, "F": 147.1739, "R": 156.1857, "Y": 163.1733,
                "W": 186.2099, "U": 150.0379}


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


def read_fasta(path):
    """Sequence by every name a table might use: the whole first word of the header and each of its '|' parts."""
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such FASTA file: {path}")
    sequences, names, parts = {}, [], []

    def keep():
        for name in names:
            sequences.setdefault(name, "".join(parts))

    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(">"):
            keep()
            first = line[1:].split()[0] if line[1:].split() else ""
            names, parts = [first, *[p for p in first.split("|") if p]], []
        else:
            parts.append(line.strip().upper())
    keep()
    if not sequences:
        sys.exit(f"Error: {path.name} holds no FASTA entries (no line starts with '>').")
    return sequences


def sequence_of(protein, sequences):
    """The sequence of a protein cell. For a protein group ('P1;P2') the first member found is used."""
    for member in [str(protein), *re.split(r"[;,]\s*", str(protein))]:
        for name in [member.strip(), *member.strip().split("|")]:
            if name in sequences:
                return sequences[name]
    return None


def count_peptides(sequence, enzyme, shortest, longest):
    return sum(shortest <= len(p) <= longest for p in re.split(CUT[enzyme], sequence) if p)


def molecular_weight(sequence):
    return sum(RESIDUE_MASS.get(a, 118.9) for a in sequence) + 18.015   # 118.9: mean residue, for X and the like


def median_polish(z, max_iter=10, eps=0.01):
    """Overall + column effect of a peptides-by-samples block, as R's medpolish(z, na.rm=TRUE)."""
    z = z[~np.isnan(z).all(axis=1)].copy()
    if not len(z):
        return np.full(z.shape[1], np.nan)
    overall, row, col, old = 0.0, np.zeros(z.shape[0]), np.zeros(z.shape[1]), 0.0
    for _ in range(max_iter):
        step = np.nanmedian(z, axis=1)
        z -= step[:, None]
        row += step
        shift = np.nanmedian(col) if not np.isnan(col).all() else 0.0
        col -= shift
        overall += shift
        step = np.nanmedian(z, axis=0)
        z -= step
        col += step
        shift = np.nanmedian(row)
        row -= shift
        overall += shift
        new = np.nansum(np.abs(z))
        if new == 0 or abs(new - old) < eps * new:
            break
        old = new
    return overall + col


def top_n(block, n, same_peptides, strict):
    """Mean of the n highest values of each sample, or of the n peptides that are highest on average."""
    if same_peptides:
        chosen = block[np.argsort(-np.nan_to_num(np.nanmean(block, axis=1), nan=-np.inf))[:n]]
        return np.nanmean(chosen, axis=0)
    ordered = -np.sort(-np.nan_to_num(block, nan=-np.inf), axis=0)[:n]
    ordered[np.isinf(ordered)] = np.nan
    value = np.nanmean(ordered, axis=0)
    if strict:
        value[np.sum(~np.isnan(ordered), axis=0) < n] = np.nan
    return value


def best_row(block):
    valid = (~np.isnan(block)).sum(axis=1)
    total = np.nansum(block, axis=1)
    return block[np.lexsort((-total, -valid))[0]]


def main():
    parser = argparse.ArgumentParser(description="Summarise peptides, precursors or PSMs to proteins or sites")
    parser.add_argument("--input", required=True, help="Peptide / precursor / PSM table")
    parser.add_argument("--output", required=True, help="Protein (or site) table, CSV")
    parser.add_argument("--input_fasta", help="FASTA with the protein sequences, for iBAQ and the mass fraction")
    parser.add_argument("--method", default="sum", choices=["sum", "mean", "median", "max", "topn", "median_polish", "ibaq", "best_row"])
    parser.add_argument("--by", nargs="+", default=["Protein"], help="Column(s) that define one output row")
    parser.add_argument("--peptide_column", default="Peptide", help="Column with the peptide sequence")
    parser.add_argument("--sample_columns", nargs="+", help="Sample columns; default every numeric column that is not an identifier")
    parser.add_argument("--keep_columns", nargs="+", default=["Gene"], help="Other columns to carry over (first value per row)")
    parser.add_argument("--sample_column", help="Long format: column with the sample or run name")
    parser.add_argument("--value_column", help="Long format: column with the intensity")
    parser.add_argument("--peptide_collapse", default="sum", choices=["sum", "max", "none"])
    parser.add_argument("--top_n", type=int, default=3)
    parser.add_argument("--topn_same_peptides", action="store_true")
    parser.add_argument("--topn_strict", action="store_true")
    parser.add_argument("--unique_only", action="store_true")
    parser.add_argument("--unmodified_only", action="store_true")
    parser.add_argument("--modification_column", help="Column that is empty for unmodified peptides")
    parser.add_argument("--min_peptides", type=int, default=1)
    parser.add_argument("--enzyme", default="trypsin_p", choices=sorted(CUT))
    parser.add_argument("--ibaq_min_length", type=int, default=6)
    parser.add_argument("--ibaq_max_length", type=int, default=30)
    parser.add_argument("--theoretical_peptides_column", help="Column with the number of theoretical peptides, instead of a FASTA")
    parser.add_argument("--ibaq_fraction", default="none", choices=["none", "molar", "mass"])
    parser.add_argument("--combine", help='JSON: new row name -> proteins to add up, e.g. {"HSP70": ["P0DMV8", "P0DMV9"]}')
    parser.add_argument("--log2_input", action="store_true")
    parser.add_argument("--log2_output", action="store_true")
    args = parser.parse_args()
    warnings.simplefilter("ignore", RuntimeWarning)     # medians and means of all-missing slices are meant to be missing

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    by = columns_named(args.by, table, "--by")
    protein = by[0]
    peptide = args.peptide_column if args.peptide_column in table.columns else None
    keep = [c for item in args.keep_columns for c in re.split(r"[,\s]+", item) if c in table.columns and c not in by]
    count_column = args.theoretical_peptides_column
    if count_column and count_column not in table.columns:
        sys.exit(f"Error: no column '{count_column}' for the number of theoretical peptides. "
                 f"Columns: {', '.join(map(str, table.columns[:20]))}")
    if args.modification_column and args.modification_column not in table.columns:
        sys.exit(f"Error: no column '{args.modification_column}' (--modification_column). "
                 f"Columns: {', '.join(map(str, table.columns[:20]))}")
    if args.top_n < 1 or args.min_peptides < 1:
        sys.exit("Error: --top_n and --min_peptides must be 1 or more.")

    missing_key = table[by].isna().any(axis=1)
    if missing_key.any():
        print(f"Left out {int(missing_key.sum())} rows with no value in {', '.join(by)}")
        table = table[~missing_key]

    # Filters on the peptides come first, while the modification and peptide columns are still there.
    if args.unmodified_only:
        if not peptide and not args.modification_column:
            sys.exit(f"Error: --unmodified_only needs the peptide column ('{args.peptide_column}' is not in the table) "
                     "or --modification_column.")
        modified = pd.Series(False, index=table.index)
        if peptide:
            modified |= ~table[peptide].astype(str).str.fullmatch(r"[A-Z]+")
        if args.modification_column:
            modified |= table[args.modification_column].fillna("").astype(str).str.strip().ne("")
        print(f"Left out {int(modified.sum())} rows of modified peptides")
        table = table[~modified]
    if args.unique_only:
        shared = table[protein].astype(str).str.contains(r"[;,]")
        if peptide:
            shared |= table.groupby(peptide)[protein].transform("nunique") > 1
        print(f"Left out {int(shared.sum())} rows of peptides shared between proteins")
        table = table[~shared]
    if table.empty:
        sys.exit("Error: no rows are left after the peptide filters.")

    if bool(args.sample_column) != bool(args.value_column):
        sys.exit("Error: a long table needs both --sample_column and --value_column.")
    if args.value_column:
        for column in (args.sample_column, args.value_column):
            if column not in table.columns:
                sys.exit(f"Error: no column '{column}' in the table. Columns: {', '.join(map(str, table.columns[:20]))}")
        table = table.copy()
        table[args.value_column] = pd.to_numeric(table[args.value_column], errors="coerce")
        if args.log2_input:
            table[args.value_column] = 2.0 ** table[args.value_column]
        index = by + ([peptide] if peptide else []) + keep + ([count_column] if count_column else [])
        table[index] = table[index].fillna("")
        wide = table.pivot_table(index=index, columns=args.sample_column, values=args.value_column, aggfunc="sum")
        samples = [str(c) for c in wide.columns]
        wide.columns = samples
        table = wide.reset_index()
        if args.log2_input:
            table[samples] = np.log2(table[samples].where(table[samples] > 0))
    elif args.sample_columns:
        samples = columns_named(args.sample_columns, table, "--sample_columns")
    else:
        fixed = set(by) | set(keep) | {peptide, count_column, args.modification_column}
        samples = [c for c in table.columns if c not in fixed and str(c).lower() not in NOT_SAMPLES
                   and pd.api.types.is_numeric_dtype(table[c])]
    if not samples:
        sys.exit("Error: no numeric sample columns found. Name them with --sample_columns. "
                 f"Columns: {', '.join(map(str, table.columns[:20]))}")
    print(f"Samples ({len(samples)}): {', '.join(samples[:8])}{' ...' if len(samples) > 8 else ''}")

    values = table[samples].apply(pd.to_numeric, errors="coerce")
    raw = 2.0 ** values if args.log2_input else values.where(values > 0)    # on the raw scale 0 means not measured
    work = pd.concat([table[by + ([peptide] if peptide else []) + keep + ([count_column] if count_column else [])], raw], axis=1)

    if peptide and args.peptide_collapse != "none":
        keys = by + [peptide]
        first = work.groupby(keys, sort=False)[keep + ([count_column] if count_column else [])].first()
        grouped = work.groupby(keys, sort=False)[samples]
        collapsed = grouped.sum(min_count=1) if args.peptide_collapse == "sum" else grouped.max()
        before = len(work)
        work = pd.concat([first, collapsed], axis=1).reset_index()
        if len(work) < before:
            print(f"Rows of the same peptide ({args.peptide_collapse}): {before} -> {len(work)} peptides")

    work = work[work[samples].notna().any(axis=1)]
    groups = work.groupby(by, sort=False)
    n_peptides = groups.size().rename("n_peptides")
    method = args.method
    if method in ("sum", "ibaq"):
        result = groups[samples].sum(min_count=1)
    elif method in ("mean", "median", "max"):
        # Taken on the scale the table came in, as the papers do.
        given = work[samples] if not args.log2_input else np.log2(work[samples])
        on_input_scale = pd.concat([work[by], given], axis=1).groupby(by, sort=False)[samples].agg(method)
        result = 2.0 ** on_input_scale if args.log2_input else on_input_scale
    else:
        rows = {}
        for key, block in groups[samples]:
            block = block.to_numpy(dtype=float)
            if method == "topn":
                rows[key] = top_n(block, args.top_n, args.topn_same_peptides, args.topn_strict)
            elif method == "median_polish":
                rows[key] = 2.0 ** median_polish(np.log2(block))
            else:
                rows[key] = best_row(block)
        result = pd.DataFrame.from_dict(rows, orient="index", columns=samples)
        result.index = n_peptides.index
    result = pd.concat([groups[keep].first(), n_peptides, result], axis=1)

    few = result["n_peptides"] < args.min_peptides
    if few.any():
        print(f"Left out {int(few.sum())} rows with fewer than {args.min_peptides} peptides")
        result = result[~few]
    if result.empty:
        sys.exit("Error: nothing is left to write after summarising.")
    result = result.reset_index()

    sequences = read_fasta(args.input_fasta) if args.input_fasta else None
    found = result[protein].map(lambda p: sequence_of(p, sequences)) if sequences else None
    if method == "ibaq":
        if count_column:
            theoretical = pd.to_numeric(result[by].merge(groups[count_column].first().reset_index(), on=by, how="left")[count_column], errors="coerce")
            theoretical.index = result.index
        elif sequences:
            theoretical = found.map(lambda s: count_peptides(s, args.enzyme, args.ibaq_min_length, args.ibaq_max_length) if s else np.nan)
            if found.isna().all():
                sys.exit(f"Error: none of the values in '{protein}' (for example {result[protein].iloc[0]}) is a name in "
                         f"{Path(args.input_fasta).name} (for example {next(iter(sequences))}).")
            if found.isna().any():
                print(f"{int(found.isna().sum())} proteins are not in the FASTA and get no iBAQ value")
        else:
            sys.exit("Error: iBAQ needs the number of theoretical peptides: give --input_fasta or --theoretical_peptides_column.")
        theoretical = theoretical.where(theoretical > 0)
        result.insert(result.columns.get_loc("n_peptides") + 1, "n_theoretical_peptides", theoretical)
        result[samples] = result[samples].div(theoretical, axis=0)
    if args.ibaq_fraction != "none":
        weights = 1.0
        if args.ibaq_fraction == "mass":
            if not sequences:
                sys.exit("Error: the mass fraction needs --input_fasta, for the molecular weight of each protein.")
            weights = found.map(lambda s: molecular_weight(s) if s else np.nan)
        weighted = result[samples].mul(weights, axis=0)
        result[samples] = weighted / weighted.sum()

    if args.combine:
        try:
            combine = json.loads(args.combine)
            assert isinstance(combine, dict)
        except (ValueError, AssertionError):
            sys.exit('Error: --combine must be JSON like {"HSP70": ["P0DMV8", "P0DMV9"]}; got: ' + args.combine)
        for name, members in combine.items():
            members = [members] if isinstance(members, str) else [str(m) for m in members]
            rows = result[protein].astype(str).isin(members)
            if not rows.any():
                sys.exit(f"Error: none of the proteins to combine into '{name}' ({', '.join(members)}) is in column '{protein}'.")
            absent = sorted(set(members) - set(result[protein].astype(str)))
            merged = result[rows].iloc[0].copy()
            merged[protein] = name
            merged[samples] = result.loc[rows, samples].sum(min_count=1)
            merged["n_peptides"] = result.loc[rows, "n_peptides"].sum()
            result = pd.concat([result[~rows], merged.to_frame().T], ignore_index=True)
            print(f"Combined {int(rows.sum())} rows into '{name}'" + (f" (not in the table: {', '.join(absent)})" if absent else ""))

    result[samples] = result[samples].astype(float)
    if args.log2_input or args.log2_output:
        result[samples] = np.log2(result[samples].where(result[samples] > 0))
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out, index=False)
    scale = "log2" if args.log2_input or args.log2_output else "raw scale"
    print(f"Method: {method}{f' (N={args.top_n})' if method == 'topn' else ''}; values written in {scale}")
    print(f"Wrote {out.name}: {len(result)} rows, {len(samples)} samples")


if __name__ == "__main__":
    main()
