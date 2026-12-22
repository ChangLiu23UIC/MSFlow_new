#!/usr/bin/env python3
"""PTM site occupancy (stoichiometry) and site changes corrected for the protein.

Four calculations, chosen with --mode:
  occupancy              modified / (modified + unmodified) from the intensities (or spectral counts) of a
                         site's modified peptides and their unmodified counterparts
  olsen                  occupancy from three ratios between two states (modified peptide, unmodified
                         peptide, protein), Olsen et al., Sci. Signal. 2010;3:ra3
  protein_corrected      site log2 fold change minus protein log2 fold change, with an optional t-test
  relative_to_reference  summed modified-peptide intensity of each site relative to one reference sample
"""

import argparse
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

NOT_MODIFIED = {"", "0", "0.0", "false", "no", "none", "nan", "unmodified", "unmod"}


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def listed(values, columns):
    """Names given as separate values, as one comma-separated value, or as one space-separated value."""
    out = []
    for item in (v.strip() for value in values or [] for v in str(value).split(",")):
        if item and item not in columns and all(w in columns for w in item.split()):
            out += item.split()
        elif item:
            out.append(item)
    return out


def need(table, columns, what, name="the table"):
    missing = [c for c in columns if c not in table.columns]
    if missing:
        sys.exit(f"Error: {name} has no column '{missing[0]}' ({what}). It has: {', '.join(map(str, table.columns[:20]))}")


def numbers(table, columns, log2_input):
    """The sample columns as log2 values. Zeros and blanks are missing."""
    values = table[columns].apply(pd.to_numeric, errors="coerce")
    return values if log2_input else np.log2(values.where(values > 0))


def by_form(table, args, samples):
    """Summed sample values per site, for its modified rows and for its unmodified rows."""
    need(table, [args.site_column], "what joins a modified peptide to its unmodified counterpart")
    values = table[samples].apply(pd.to_numeric, errors="coerce")
    if args.modified_column:
        need(table, [args.modified_column], "which rows are the modified form")
        cell = table[args.modified_column].astype(str).str.strip().str.lower()
        modified = cell.str.contains(args.modified_label.lower(), regex=False) if args.modified_label else ~cell.isin(NOT_MODIFIED)
    else:
        modified = pd.Series(True, index=table.index)
    site = table[args.site_column]
    return values[modified].groupby(site[modified]).sum(min_count=1), values[~modified].groupby(site[~modified]).sum(min_count=1), modified


def occupancy(table, args, out):
    samples = listed(args.sample_columns, table.columns)
    if not samples:
        sys.exit("Error: give the sample columns with --sample_columns.")
    need(table, samples, "a sample column")
    if not args.modified_column:
        sys.exit("Error: --mode occupancy needs --modified_column, the column that tells modified rows from unmodified ones.")
    mod, unmod, modified = by_form(table, args, samples)
    if not modified.any() or modified.all():
        sys.exit(f"Error: '{args.modified_column}' marks {int(modified.sum())} of {len(table)} rows as modified; both forms are "
                 f"needed. Its values: {', '.join(map(str, table[args.modified_column].unique()[:8]))}. Set --modified_label.")
    sites = mod.index
    u = unmod.reindex(sites)                        # a site with no unmodified row at all has no occupancy
    m, u0 = mod.fillna(0), u.fillna(0)
    total = m + u0
    occ = m / total.where(total > 0)
    occ[~u.notna().any(axis=1)] = np.nan
    result = occ.reset_index()
    result.to_csv(out / "occupancy.csv", index=False)
    summary = pd.DataFrame({args.site_column: sites, "n_samples": occ.notna().sum(axis=1).values,
                            "mean_occupancy_percent": 100 * occ.mean(axis=1).values, "sd_occupancy_percent": 100 * occ.std(axis=1).values,
                            "modified_total": m.sum(axis=1).values, "unmodified_total": u0.sum(axis=1).values})
    summary["modified_percent_of_unmodified"] = 100 * summary["modified_total"] / summary["unmodified_total"].replace(0, np.nan)
    summary.to_csv(out / "occupancy_summary.csv", index=False)

    shown = summary.dropna(subset=["mean_occupancy_percent"]).sort_values("mean_occupancy_percent", ascending=False).head(args.top_n)
    if len(shown):
        fig, ax = plt.subplots(figsize=(max(4, 0.45 * len(shown) + 2), 4.5))
        for x, site in enumerate(shown[args.site_column]):
            points = 100 * occ.loc[site].dropna().values
            ax.scatter(np.full(len(points), x) + np.linspace(-0.12, 0.12, len(points)), points, s=22, color="#4878a8", zorder=3)
            ax.hlines(points.mean(), x - 0.25, x + 0.25, color="black", zorder=4)
        ax.set_xticks(range(len(shown)), shown[args.site_column].astype(str), rotation=60, ha="right")
        ax.set_ylabel("Site occupancy (%)")
        ax.set_ylim(-3, 103)
        ax.set_title(args.title or "Site occupancy")
        fig.tight_layout()
        fig.savefig(out / "occupancy.png", dpi=200)
    lacking = int((~u.notna().any(axis=1)).sum())
    print(f"{len(sites)} sites with a modified form; {lacking} have no unmodified counterpart and get no occupancy")
    print(f"Median occupancy {100 * np.nanmedian(occ.values):.1f}%" if occ.notna().any().any() else "No occupancy could be computed")
    return ["occupancy.csv", "occupancy_summary.csv"] + (["occupancy.png"] if len(shown) else [])


def olsen(table, args, out):
    """x = modified-peptide ratio, y = unmodified-peptide ratio, z = protein ratio (state 2 over state 1).
    The protein is the sum of both forms, z(P1 + U1) = x P1 + y U1, so P1/U1 = (y - z)/(z - x)."""
    columns = [args.modified_ratio_column, args.unmodified_ratio_column, args.protein_ratio_column]
    if not all(columns):
        sys.exit("Error: --mode olsen needs --modified_ratio_column, --unmodified_ratio_column and --protein_ratio_column.")
    need(table, columns, "a ratio column")
    x, y, z = (pd.to_numeric(table[c], errors="coerce") for c in columns)
    if args.log2_input:
        x, y, z = 2 ** x, 2 ** y, 2 ** z
    a = (y - z) / (z - x)
    solvable = (a > 0) & np.isfinite(a)              # the protein ratio must lie between the two peptide ratios
    a = a.where(solvable)
    result = table.copy()
    result["occupancy_state1"] = a / (1 + a)
    result["occupancy_state2"] = x * a / (x * a + y)
    result["solvable"] = solvable
    result.to_csv(out / "occupancy_from_ratios.csv", index=False)
    print(f"{int(solvable.sum())} of {len(table)} rows have a protein ratio between the modified and unmodified peptide ratios; "
          "the others cannot be solved and are left empty")
    return ["occupancy_from_ratios.csv"]


def protein_corrected(table, args, out):
    if not args.input_protein:
        sys.exit("Error: --mode protein_corrected needs the protein table, --input_protein.")
    protein = read_table(args.input_protein)
    print(f"Read {Path(args.input_protein).name}: {len(protein)} rows")
    key = args.protein_column
    need(table, [key], "the protein of each site", "the site table")
    need(protein, [key], "the protein", "the protein table")
    if protein[key].duplicated().any():
        sys.exit(f"Error: '{key}' has repeated values in the protein table, so a site cannot be matched to one protein row.")
    ratios = listed(args.ratio_samples, table.columns)
    g1, g2 = listed(args.group1_samples, table.columns), listed(args.group2_samples, table.columns)
    if ratios:
        p_ratios = listed(args.protein_ratio_samples, protein.columns) or ratios
        need(table, ratios, "a replicate ratio column", "the site table")
        need(protein, p_ratios, "a replicate ratio column", "the protein table")
        site_r = numbers(table, ratios, args.log2_input).values
        prot = numbers(protein, p_ratios, args.log2_input).set_axis(protein[key]).reindex(table[key]).values
        prot_r = prot
        corrected = None
    else:
        if not g1 or not g2:
            sys.exit("Error: give --group1_samples and --group2_samples (intensity columns), or --ratio_samples (replicate ratio columns).")
        p1 = listed(args.protein_group1_samples, protein.columns) or g1
        p2 = listed(args.protein_group2_samples, protein.columns) or g2
        need(table, g1 + g2, "a sample column", "the site table")
        need(protein, p1 + p2, "a sample column", "the protein table")
        if (len(p1), len(p2)) != (len(g1), len(g2)) and args.test != "none":
            sys.exit(f"Error: the test pairs each site sample with a protein sample, but the site table has {len(g1)} + {len(g2)} "
                     f"samples and the protein table {len(p1)} + {len(p2)}.")
        site = numbers(table, g1 + g2, args.log2_input).values
        prot = numbers(protein, p1 + p2, args.log2_input).set_axis(protein[key]).reindex(table[key]).values
        n1, m1 = len(g1), len(p1)
        if args.test == "paired":
            if len(g1) != len(g2):
                sys.exit(f"Error: --test paired takes replicate i of group 2 over replicate i of group 1, but the groups have {len(g1)} and {len(g2)} samples.")
            site_r, prot_r = site[:, n1:] - site[:, :n1], prot[:, m1:] - prot[:, :m1]
        else:
            site_r = np.nanmean(site[:, n1:], axis=1, keepdims=True) - np.nanmean(site[:, :n1], axis=1, keepdims=True)
            prot_r = np.nanmean(prot[:, m1:], axis=1, keepdims=True) - np.nanmean(prot[:, :m1], axis=1, keepdims=True)
        corrected = site - prot if site.shape == prot.shape else None

    with np.errstate(all="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")      # rows that are all missing
        site_fc, prot_fc = np.nanmean(site_r, axis=1), np.nanmean(prot_r, axis=1)
        p = np.full(len(table), np.nan)
        if args.test == "paired":           # replicate i of the site against replicate i of its protein
            p = stats.ttest_rel(site_r, prot_r, axis=1, nan_policy="omit").pvalue
        elif args.test == "welch" and ratios:      # site ratios against protein ratios
            p = stats.ttest_ind(site_r, prot_r, axis=1, equal_var=False, nan_policy="omit").pvalue
        elif args.test == "welch":                 # per-sample site minus protein, group 2 against group 1
            p = stats.ttest_ind(corrected[:, n1:], corrected[:, :n1], axis=1, equal_var=False, nan_policy="omit").pvalue
    p = np.asarray(np.ma.filled(p, np.nan), dtype=float)
    ids = [c for c in listed(args.id_columns, table.columns) if c in table.columns]
    result = table[list(dict.fromkeys(ids + [key]))].copy()
    result["site_log2FC"], result["protein_log2FC"] = site_fc, prot_fc
    result["log2FC"] = site_fc - prot_fc
    big = result["log2FC"].abs() >= args.fc_threshold
    if args.test != "none":
        result["p_value"] = p
        adj = np.full(len(p), np.nan)
        ok = np.isfinite(p)
        if ok.any():
            adj[ok] = multipletests(p[ok], method="fdr_bh")[1]
        result["adj_p_value"] = adj
        big &= result["adj_p_value"] <= args.padj_threshold
    result["significant"] = big
    result.to_csv(out / "site_vs_protein.csv", index=False)
    unmatched = int((~table[key].isin(protein[key])).sum())
    print(f"{len(table)} sites, {unmatched} with no row in the protein table (their corrected change is empty)")
    print(f"{int(big.sum())} sites significant: |log2FC| >= {args.fc_threshold:g}"
          + (f" and adjusted p <= {args.padj_threshold:g} ({args.test} t-test, Benjamini-Hochberg)" if args.test != "none" else " (no test)"))
    return ["site_vs_protein.csv"]


def relative_to_reference(table, args, out):
    samples = listed(args.sample_columns, table.columns)
    if not samples:
        sys.exit("Error: give the sample columns with --sample_columns.")
    need(table, samples, "a sample column")
    reference = args.reference_sample or samples[0]
    if reference not in samples:
        sys.exit(f"Error: the reference sample '{reference}' is not among the sample columns: {', '.join(samples)}")
    mod, _, modified = by_form(table, args, samples)
    mod.loc["ALL"] = mod.sum(min_count=1)
    relative = mod.div(mod[reference].where(mod[reference] > 0), axis=0)
    relative.reset_index().to_csv(out / "relative_to_reference.csv", index=False)
    print(f"Summed {int(modified.sum())} modified rows into {len(mod) - 1} sites; each divided by its sum in '{reference}'")
    return ["relative_to_reference.csv"]


def main():
    parser = argparse.ArgumentParser(description="PTM site occupancy, protein-corrected site change, and intensity relative to a reference")
    parser.add_argument("--input", required=True, help="Peptide/site table")
    parser.add_argument("--input_protein", default="", help="Protein table, for --mode protein_corrected")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--mode", default="occupancy", choices=["occupancy", "olsen", "protein_corrected", "relative_to_reference"])
    parser.add_argument("--sample_columns", nargs="+", default=None, help="Intensity or spectral-count columns")
    parser.add_argument("--site_column", default="Site", help="Same value on a site's modified and unmodified rows")
    parser.add_argument("--modified_column", default="", help="Column that tells modified rows from unmodified ones")
    parser.add_argument("--modified_label", default="", help="Text in modified_column that marks a modified row")
    parser.add_argument("--reference_sample", default="", help="relative_to_reference: the sample set to 1")
    parser.add_argument("--modified_ratio_column", default="", help="olsen: ratio of the modified peptide")
    parser.add_argument("--unmodified_ratio_column", default="", help="olsen: ratio of the unmodified peptide")
    parser.add_argument("--protein_ratio_column", default="", help="olsen: ratio of the protein")
    parser.add_argument("--protein_column", default="Protein", help="protein_corrected: key in both tables")
    parser.add_argument("--group1_samples", nargs="+", default=None, help="Control samples")
    parser.add_argument("--group2_samples", nargs="+", default=None, help="Treated samples")
    parser.add_argument("--protein_group1_samples", nargs="+", default=None, help="Control samples in the protein table, if named differently")
    parser.add_argument("--protein_group2_samples", nargs="+", default=None, help="Treated samples in the protein table, if named differently")
    parser.add_argument("--ratio_samples", nargs="+", default=None, help="Replicate ratio columns, instead of two groups")
    parser.add_argument("--protein_ratio_samples", nargs="+", default=None, help="Replicate ratio columns in the protein table, if named differently")
    parser.add_argument("--test", default="none", choices=["none", "welch", "paired"])
    parser.add_argument("--log2_input", action="store_true", help="Values are already log2")
    parser.add_argument("--fc_threshold", type=float, default=1.0)
    parser.add_argument("--padj_threshold", type=float, default=0.05)
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene", "Site"])
    parser.add_argument("--top_n", type=int, default=30, help="occupancy: sites drawn in the dot plot")
    parser.add_argument("--title", default="")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    wrote = {"occupancy": occupancy, "olsen": olsen, "protein_corrected": protein_corrected,
             "relative_to_reference": relative_to_reference}[args.mode](table, args, out)
    print(f"Wrote to {out}: {', '.join(wrote)}")


if __name__ == "__main__":
    main()
