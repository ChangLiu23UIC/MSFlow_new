#!/usr/bin/env python3
"""Differential test between two groups on a table of spectral counts.

Normalisation
  total  each sample's counts divided by its total count, scaled to the mean total
  nsaf   normalised spectral abundance factor, (count / length) / sum over proteins of (count / length)
         (Zybailov B et al., 2006, J Proteome Res 5:2339-2347)

Tests
  nb_glm       negative-binomial GLM with a log link per protein (statsmodels), the normalisation
               entering as an offset on the raw counts; likelihood-ratio test of the model with a
               group term against the model without, chi-squared with 1 degree of freedom.
               The dispersion is estimated first, by the Cox-Reid adjusted profile likelihood
               (McCarthy DJ, Chen Y, Smyth GK, 2012, Nucleic Acids Res 40:4288-4297), either one
               value common to all proteins or one per protein. The group means used while
               estimating it are count sum / library sum per group, which is the maximum-likelihood
               fit when the libraries of a group are of equal size and close to it otherwise.
               This is the model edgeR fits, WITHOUT edgeR's empirical-Bayes shrinkage of
               per-protein dispersions toward a trend and without TMM normalisation.
  fisher       Fisher's exact test on counts pooled over the replicates of each group:
               [[protein in group 1, all other counts in group 1], [same for group 2]]
  g_test       the same 2x2 table, likelihood-ratio (G) statistic
  tfold        t-test on the normalised counts, significance also needing a fold change
               (the idea of PatternLab's TFold; its fold cutoff that varies with the p-value is not reproduced)
  fold_change  no test: the fold change of normalised counts alone
"""

import argparse
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import optimize, special, stats
from statsmodels.stats.multitest import multipletests


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def samples(items, table, what):
    found = []
    for item in items or []:
        found += [item] if item in table.columns else [c for c in re.split(r"[,\s]+", item) if c]
    missing = [c for c in found if c not in table.columns]
    if missing:
        sys.exit(f"Error: {what} not in the table: {', '.join(missing)}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    return found


def normalise(counts, how, lengths):
    """(normalised counts, the library each sample's counts are relative to)."""
    if how == "none":
        return counts.copy(), np.ones(counts.shape[1])
    if how == "total":
        library = counts.sum(axis=0)
        return counts / library * library.mean(), library
    saf = counts / lengths[:, None]
    library = saf.sum(axis=0)
    return saf / library, library


def adjusted_profile_likelihood(alpha, counts, library, group):
    """Cox-Reid adjusted profile log-likelihood of dispersion `alpha`, one value per protein."""
    total = np.zeros(len(counts))
    for g in (0, 1):
        y, lib = counts[:, group == g], library[group == g]
        mu = y.sum(axis=1, keepdims=True) / lib.sum() * lib
        loglik = (special.gammaln(y + 1 / alpha) - special.gammaln(1 / alpha) - special.gammaln(y + 1)
                  + special.xlogy(y, alpha * mu) - (y + 1 / alpha) * np.log1p(alpha * mu)).sum(axis=1)
        weight = (mu / (1 + alpha * mu)).sum(axis=1)       # the group's entry of X'WX, which is diagonal here
        total += loglik - 0.5 * np.log(np.where(weight > 0, weight, 1.0))
    return total


def estimate_dispersion(counts, library, group, how):
    seen = counts.sum(axis=1) > 0
    if how == "common":
        best = optimize.minimize_scalar(lambda t: -adjusted_profile_likelihood(np.exp(t), counts[seen], library, group).sum(),
                                        bounds=(np.log(1e-4), np.log(10.0)), method="bounded")
        return np.full(len(counts), float(np.exp(best.x)))
    grid = np.exp(np.linspace(np.log(1e-4), np.log(10.0), 150))
    surface = np.column_stack([adjusted_profile_likelihood(a, counts, library, group) for a in grid])
    return grid[surface.argmax(axis=1)]


def nb_lrt(y, group, offset, alpha):
    """Likelihood-ratio statistic and p for the group term of a negative-binomial GLM."""
    family = sm.families.NegativeBinomial(alpha=alpha)
    design = np.column_stack([np.ones(len(y)), group])
    full = sm.GLM(y, design, family=family, offset=offset).fit()
    null = sm.GLM(y, design[:, :1], family=family, offset=offset).fit()
    lr = max(0.0, 2 * (full.llf - null.llf))
    return lr, stats.chi2.sf(lr, 1)


def main():
    parser = argparse.ArgumentParser(description="Two-group differential test on spectral counts")
    parser.add_argument("--input", required=True, help="Spectral count table: one row per protein, one column of counts per sample")
    parser.add_argument("--output", required=True, help="Results table (.csv)")
    parser.add_argument("--group1_samples", nargs="+", required=True, help="Count columns of group 1 (the reference, e.g. control)")
    parser.add_argument("--group2_samples", nargs="+", required=True, help="Count columns of group 2; log2FC is group 2 over group 1")
    parser.add_argument("--method", default="nb_glm", choices=["nb_glm", "fisher", "g_test", "tfold", "fold_change"], help="The test")
    parser.add_argument("--normalization", default="total", choices=["total", "nsaf", "none"], help="How samples are made comparable")
    parser.add_argument("--length_col", default=None, help="nsaf: column with each protein's length (amino acids)")
    parser.add_argument("--dispersion", default="common", choices=["common", "per_protein"], help="nb_glm: one dispersion for all proteins, or each protein's own")
    parser.add_argument("--equal_var", action="store_true", help="tfold: Student's t-test in place of Welch's")
    parser.add_argument("--fc_threshold", type=float, default=1.0, help="|log2FC| needed to be significant")
    parser.add_argument("--padj_threshold", type=float, default=0.05, help="Adjusted p-value needed to be significant")
    parser.add_argument("--correction_method", default="fdr_bh", choices=["fdr_bh", "fdr_by", "bonferroni", "holm", "none"], help="Multiple-testing correction")
    parser.add_argument("--min_count", type=float, default=1, help="Proteins with fewer counts than this over all samples are not tested")
    parser.add_argument("--pseudocount", type=float, default=0.5, help="Added to every count before normalising, for the fold change only")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"], help="Identifier columns; those that exist are used")
    parser.add_argument("--output_normalized", default=None, help="Also write the normalised count matrix here (.csv)")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    g1, g2 = samples(args.group1_samples, table, "--group1_samples"), samples(args.group2_samples, table, "--group2_samples")
    both = sorted(set(g1) & set(g2))
    if both:
        sys.exit(f"Error: sample columns in both groups: {', '.join(both)}")
    columns = g1 + g2
    group = np.array([0] * len(g1) + [1] * len(g2))
    block = table[columns].apply(pd.to_numeric, errors="coerce")
    bad = [c for c in columns if block[c].isna().sum() > table[c].isna().sum()]
    if bad:
        sys.exit(f"Error: count columns with values that are not numbers: {', '.join(bad)}")
    if block.isna().any().any():
        print(f"  {int(block.isna().sum().sum())} empty cells are read as a count of 0")
    counts = block.fillna(0).to_numpy(float)
    if (counts < 0).any():
        sys.exit("Error: the table has negative values; spectral counts cannot be negative. Is this a log intensity matrix?")
    whole = np.allclose(counts, np.round(counts))
    if not whole and args.method in ("nb_glm", "fisher", "g_test"):
        sys.exit(f"Error: --method {args.method} needs raw counts (whole numbers), and the table has fractions. "
                 "Give the counts before normalisation, or use --method tfold or fold_change.")
    empty = [c for c, total in zip(columns, counts.sum(axis=0)) if total == 0]
    if empty:
        sys.exit(f"Error: samples with no counts at all: {', '.join(empty)}")
    if args.method in ("nb_glm", "tfold") and min(len(g1), len(g2)) < 2:
        sys.exit(f"Error: --method {args.method} needs at least 2 samples in each group (group 1: {len(g1)}, group 2: {len(g2)}). "
                 "Without replicates use fisher, g_test or fold_change.")

    lengths = None
    if args.normalization == "nsaf":
        if not args.length_col or args.length_col not in table.columns:
            sys.exit(f"Error: NSAF needs each protein's length: --length_col {args.length_col or '(not given)'} is not a column. "
                     f"The table's columns: {', '.join(map(str, table.columns[:20]))}")
        lengths = pd.to_numeric(table[args.length_col], errors="coerce").to_numpy(float)
        if not (np.isfinite(lengths) & (lengths > 0)).all():
            sys.exit(f"Error: '{args.length_col}' has {int((~(np.isfinite(lengths) & (lengths > 0))).sum())} rows without a positive length.")
    normalised, library = normalise(counts, args.normalization, lengths)
    with_pseudo, _ = normalise(counts + args.pseudocount, args.normalization, lengths)
    mean1, mean2 = normalised[:, group == 0].mean(axis=1), normalised[:, group == 1].mean(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        log2fc = np.log2(with_pseudo[:, group == 1].mean(axis=1) / with_pseudo[:, group == 0].mean(axis=1))

    tested = counts.sum(axis=1) >= max(args.min_count, 1e-9)
    statistic, p = np.full(len(table), np.nan), np.full(len(table), np.nan)
    dispersion = None
    if args.method == "nb_glm":
        dispersion = estimate_dispersion(counts, library, group, args.dispersion)
        if args.dispersion == "common":
            print(f"Common dispersion: {dispersion[0]:.4g} (biological coefficient of variation {np.sqrt(dispersion[0]):.3f})")
        offset = np.log(library)
        failed = 0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")      # a group of all zeros fits a mean of zero, which statsmodels warns about
            for i in np.flatnonzero(tested):
                try:
                    statistic[i], p[i] = nb_lrt(counts[i], group, offset, dispersion[i])
                except Exception:
                    failed += 1
        if failed:
            print(f"  the model could not be fitted for {failed} proteins; they have no p-value")
    elif args.method in ("fisher", "g_test"):
        pooled = np.column_stack([counts[:, group == 0].sum(axis=1), counts[:, group == 1].sum(axis=1)])
        totals = pooled.sum(axis=0)
        for i in np.flatnonzero(tested):
            cells = [[pooled[i, 0], totals[0] - pooled[i, 0]], [pooled[i, 1], totals[1] - pooled[i, 1]]]
            if args.method == "fisher":
                r = stats.fisher_exact(cells)
                statistic[i], p[i] = r.statistic, r.pvalue
            else:
                r = stats.chi2_contingency(cells, correction=False, lambda_="log-likelihood")
                statistic[i], p[i] = r.statistic, r.pvalue
        if args.normalization != "total":
            print("Note: fisher and g_test compare a protein's share of each group's pooled counts, which is total-count "
                  f"normalisation by construction; --normalization {args.normalization} affects the means and the fold change only.")
    elif args.method == "tfold":
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = stats.ttest_ind(normalised[:, group == 1], normalised[:, group == 0], axis=1, equal_var=args.equal_var)
        statistic[tested], p[tested] = r.statistic[tested], r.pvalue[tested]

    ok = np.isfinite(p)
    adjusted = np.full(len(table), np.nan)
    if ok.any():
        adjusted[ok] = p[ok] if args.correction_method == "none" else multipletests(p[ok], method=args.correction_method)[1]
    big = np.abs(log2fc) >= args.fc_threshold
    significant = tested & big if args.method == "fold_change" else (adjusted < args.padj_threshold) & big

    ids = [c for item in args.id_columns for c in ([item] if item in table.columns else re.split(r"[,\s]+", item)) if c in table.columns]
    if not ids:
        ids = [c for c in table.columns if c not in columns and not pd.api.types.is_numeric_dtype(table[c])][:2]
    result = table[ids].copy()
    result["count_group1"] = counts[:, group == 0].sum(axis=1)
    result["count_group2"] = counts[:, group == 1].sum(axis=1)
    result["mean_group1"], result["mean_group2"] = mean1, mean2
    result["log2FC"] = log2fc
    if args.method != "fold_change":
        result["statistic"] = statistic
        result["p_value"] = p
        result["adj_p_value"] = adjusted
        result["padj"] = adjusted                 # the name deg-volcano-plot and deg-heatmap read
    if dispersion is not None:
        result["dispersion"] = dispersion
    result["significant"] = significant
    result["direction"] = np.where(~significant, "NS", np.where(log2fc > 0, "Up", "Down"))

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(out, index=False)
    print(f"{args.method} on {int(tested.sum())} of {len(table)} proteins ({len(g1)} vs {len(g2)} samples, "
          f"{args.normalization} normalisation); {int((~tested).sum())} below --min_count {args.min_count:g}")
    rule = f"|log2FC| >= {args.fc_threshold:g}" + ("" if args.method == "fold_change" else f" and adjusted p < {args.padj_threshold:g}")
    print(f"Significant ({rule}): {int(significant.sum())} ({int((significant & (log2fc > 0)).sum())} up in group 2, "
          f"{int((significant & (log2fc < 0)).sum())} down)")
    print(f"Wrote {out.name}: {len(result)} rows")
    if args.output_normalized:
        norm = table[ids].copy()
        norm[columns] = normalised
        Path(args.output_normalized).parent.mkdir(parents=True, exist_ok=True)
        norm.to_csv(args.output_normalized, index=False)
        print(f"Wrote {Path(args.output_normalized).name}: the normalised counts")


if __name__ == "__main__":
    main()
