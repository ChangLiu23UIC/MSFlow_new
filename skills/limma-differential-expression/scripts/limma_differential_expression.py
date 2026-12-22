#!/usr/bin/env python3
"""limma's moderated t-test in numpy/scipy: a linear model per protein, contrasts between groups,
and variances shrunk towards a common prior by empirical Bayes.

Method: Smyth (2004) "Linear models and empirical Bayes methods for assessing differential
expression in microarray experiments", Stat Appl Genet Mol Biol 3:3. The prior degrees of freedom
d0 and prior variance s0^2 are fitted to the residual variances as in limma's fitFDist (moments
of log variance), the posterior variance is (d0*s0^2 + d*s^2) / (d0 + d), and the moderated t has
d0 + d degrees of freedom. p-values are adjusted per contrast by Benjamini-Hochberg.
"""

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import digamma, polygamma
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


def names(items, columns):
    """Names given as several values, or as one value with commas or spaces between them."""
    found = []
    for piece in (p.strip() for item in items or [] for p in str(item).split(",")):
        if piece:
            found += [piece] if piece in columns else piece.split()
    return found


def read_dict(text, flag, columns):
    text = text.strip()
    try:
        groups = json.loads(text if text.startswith("{") else Path(text).read_text(encoding="utf-8"))
    except (OSError, ValueError) as problem:
        sys.exit(f"Error: {flag} is neither JSON nor a JSON file ({problem}). Got: {text[:80]}")
    return {str(k): names(v if isinstance(v, list) else [v], columns) for k, v in groups.items()}


def contrast_vector(text, groups):
    """'treated-control' as weights on the group means. Group names may themselves hold a hyphen."""
    for at in (i for i, ch in enumerate(text) if ch == "-"):
        left, right = text[:at].strip(), text[at + 1:].strip()
        if left in groups and right in groups and left != right:
            return f"{left}-{right}", [(g == left) - (g == right) for g in groups]
    sys.exit(f"Error: contrast '{text}' is not two different group names joined by '-'. The groups are: {', '.join(groups)}")


def fit(y, design, contrasts):
    """Least squares per protein on the samples it has values for.

    Returns the contrast estimates, their standard errors for unit variance, the residual
    variance and its degrees of freedom. A contrast a protein's samples cannot estimate is NaN.
    """
    rows, n_contrasts = len(y), len(contrasts)
    estimate = np.full((rows, n_contrasts), np.nan)
    unscaled = np.full((rows, n_contrasts), np.nan)
    s2 = np.full(rows, np.nan)
    df = np.zeros(rows)
    patterns, which = np.unique(~np.isnan(y), axis=0, return_inverse=True)
    which = np.ravel(which)
    for number, present in enumerate(patterns):
        if not present.any():
            continue
        mine = which == number
        x = design[present]
        inverse = np.linalg.pinv(x)
        values = y[mine][:, present]
        beta = values @ inverse.T
        left = int(present.sum()) - np.linalg.matrix_rank(x)
        if left > 0:
            s2[mine] = ((values - beta @ x.T) ** 2).sum(axis=1) / left
            df[mine] = left
        # estimable when the contrast is a combination of the rows of x
        can = np.abs(contrasts @ inverse @ x - contrasts).max(axis=1) < 1e-8
        estimate[np.ix_(mine, can)] = beta @ contrasts[can].T
        unscaled[np.ix_(mine, can)] = np.sqrt(((contrasts[can] @ inverse) ** 2).sum(axis=1))
    return estimate, unscaled, s2, df


def trigamma_inverse(x):
    """y with trigamma(y) = x, by Newton's method as in limma's trigammaInverse."""
    if x > 1e7:
        return 1 / np.sqrt(x)
    if x < 1e-6:
        return 1 / x
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = polygamma(1, y)
        step = tri * (1 - tri / x) / polygamma(2, y)
        y += step
        if -step / y < 1e-8:
            break
    return float(y)


def fit_prior(s2, df):
    """Prior degrees of freedom and prior variance from the residual variances (limma's fitFDist)."""
    ok = np.isfinite(s2) & (df > 0)
    if ok.sum() < 2:
        sys.exit("Error: fewer than two proteins have a residual variance, so the prior cannot be fitted. "
                 "Every group needs replicates, or give --prior_df and --prior_variance.")
    s2, df = s2[ok], df[ok]
    middle = np.median(s2)
    s2 = np.maximum(s2, 1e-5 * (middle if middle > 0 else 1))    # a variance of exactly 0 has no logarithm
    e = np.log(s2) - digamma(df / 2) + np.log(df / 2)
    mean = e.mean()
    spread = ((e - mean) ** 2).sum() / (len(e) - 1) - polygamma(1, df / 2).mean()
    if spread <= 0:                                             # the variances differ no more than chance: one variance for all
        return np.inf, float(np.exp(mean))
    d0 = 2 * trigamma_inverse(spread)
    return d0, float(np.exp(mean + digamma(d0 / 2) - np.log(d0 / 2)))


def moderate(s2, df, d0, s0_squared):
    """Posterior variance and total degrees of freedom."""
    own = np.where(df > 0, df * np.nan_to_num(s2), 0.0)
    if np.isinf(d0):
        return np.full(len(s2), s0_squared), np.full(len(s2), np.inf)
    with np.errstate(invalid="ignore", divide="ignore"):
        posterior = (d0 * s0_squared + own) / (d0 + df)
    return posterior, np.minimum(d0 + df, df.sum())             # limma caps the total at the pooled degrees of freedom


def main():
    parser = argparse.ArgumentParser(description="limma moderated t-test for any number of groups and contrasts")
    parser.add_argument("--input", required=True, help="Matrix of log2 intensities: identifier columns and one column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--group_dict", required=True, help='Groups as JSON, or a JSON file: {"control": ["s1","s2"], "treated": ["s3","s4"]}')
    parser.add_argument("--contrasts", nargs="+", help="Comparisons as 'treated-control'; default: every group against the first")
    parser.add_argument("--block_dict", help='Pairing or batch as JSON: {"patient1": ["s1","s3"], "patient2": ["s2","s4"]}')
    parser.add_argument("--padj_threshold", type=float, default=0.05)
    parser.add_argument("--fc_threshold", type=float, default=0.0, help="Absolute log2 fold change a significant protein needs")
    parser.add_argument("--prior_df", type=float, help="Use this prior degrees of freedom instead of fitting it (0 = ordinary t-test)")
    parser.add_argument("--prior_variance", type=float, help="Use this prior variance instead of fitting it")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    args = parser.parse_args()

    table = read_table(args.input)
    columns = [str(c) for c in table.columns]
    table.columns = columns
    groups = read_dict(args.group_dict, "--group_dict", columns)
    if len(groups) < 2:
        sys.exit(f"Error: a comparison needs two or more groups; --group_dict has {len(groups)}.")
    samples = [s for members in groups.values() for s in members]
    missing = [s for s in samples if s not in columns]
    if missing:
        sys.exit(f"Error: no sample column(s) {', '.join(missing)} in {Path(args.input).name}. Its columns: {', '.join(columns[:20])}")
    if len(set(samples)) < len(samples):
        sys.exit("Error: a sample column is in more than one group, or twice in one.")
    try:
        y = table[samples].astype(float).to_numpy()
    except ValueError as problem:
        sys.exit(f"Error: a sample column holds something that is not a number ({problem}).")
    print(f"{Path(args.input).name}: {len(table)} rows; groups " + ", ".join(f"{g} ({len(m)})" for g, m in groups.items()))

    # One column per group (its mean), then one per block after the first (its shift).
    design = np.array([[float(s in members) for members in groups.values()] for s in samples])
    if args.block_dict:
        blocks = read_dict(args.block_dict, "--block_dict", columns)
        placed = [s for members in blocks.values() for s in members]
        lost = [s for s in samples if placed.count(s) != 1]
        if lost:
            sys.exit(f"Error: --block_dict must name every sample once; not so for {', '.join(lost)}.")
        extra = np.array([[float(s in members) for members in list(blocks.values())[1:]] for s in samples])
        design = np.hstack([design, extra.reshape(len(samples), -1)])
        print(f"Blocks: {len(blocks)} ({', '.join(list(blocks)[:6])}{', ...' if len(blocks) > 6 else ''})")

    asked = [c.strip() for item in args.contrasts or [] for c in str(item).split(",") if c.strip()]
    first = next(iter(groups))
    parsed = [contrast_vector(c, groups) for c in asked or [f"{g}-{first}" for g in groups if g != first]]
    labels = [label for label, _ in parsed]
    contrasts = np.zeros((len(parsed), design.shape[1]))
    contrasts[:, :len(groups)] = [weights for _, weights in parsed]

    estimate, unscaled, s2, df = fit(y, design, contrasts)
    if not np.isfinite(estimate).any():
        sys.exit("Error: no contrast can be estimated. With --block_dict, each block must hold samples of the groups compared.")
    if args.prior_df is not None and args.prior_df < 0 or args.prior_variance is not None and args.prior_variance <= 0:
        sys.exit("Error: --prior_df must be 0 or more and --prior_variance above 0.")
    if args.prior_df == 0:
        d0, s0_squared = 0.0, 0.0
    elif args.prior_df is not None and args.prior_variance is not None:
        d0, s0_squared = args.prior_df, args.prior_variance
    else:
        d0, s0_squared = fit_prior(s2, df)
        d0 = d0 if args.prior_df is None else args.prior_df
        s0_squared = s0_squared if args.prior_variance is None else args.prior_variance
    posterior, total = moderate(s2, df, d0, s0_squared)
    print(f"Prior: df = {d0:.6g}, variance = {s0_squared:.6g}" + ("" if args.prior_df is None and args.prior_variance is None else " (given)"))

    ids = [c for c in names(args.id_columns, columns) if c in columns and c not in samples] or [c for c in columns[:1] if c not in samples]
    with np.errstate(invalid="ignore", divide="ignore"):
        average = np.nansum(y, axis=1) / (~np.isnan(y)).sum(axis=1)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    parts = []
    for number, label in enumerate(labels):
        with np.errstate(invalid="ignore", divide="ignore"):
            t = estimate[:, number] / (np.sqrt(posterior) * unscaled[:, number])
            p = 2 * stats.t.sf(np.abs(t), total)
        p[~np.isfinite(t)] = np.nan
        padj = np.full(len(p), np.nan)
        if np.isfinite(p).any():
            padj[np.isfinite(p)] = multipletests(p[np.isfinite(p)], method="fdr_bh")[1]
        part = table[ids].copy()
        part["contrast"] = label
        part["log2FC"] = estimate[:, number]
        part["AveExpr"] = average
        part["t"] = t
        part["pvalue"] = p
        part["padj"] = padj
        part["significant"] = (padj < args.padj_threshold) & (np.abs(estimate[:, number]) >= args.fc_threshold)
        part["direction"] = np.where(np.isnan(p), "", np.where(estimate[:, number] > 0, "Up", "Down"))
        part["sigma"] = np.sqrt(s2)
        part["s2_post"] = posterior
        part["df_total"] = total
        part = part.sort_values("pvalue", kind="stable")
        parts.append(part)
        up = int((part["significant"] & (part["log2FC"] > 0)).sum())
        print(f"{label}: {int(np.isfinite(p).sum())} tested, {int(part['significant'].sum())} significant ({up} up, {int(part['significant'].sum()) - up} down)")
        if len(labels) > 1:
            left, right = (g for weight in (1, -1) for g, w in zip(groups, parsed[number][1]) if w == weight)
            name = "limma_" + re.sub(r"[^\w.-]+", "_", f"{left}_vs_{right}") + ".csv"
            part.to_csv(out / name, index=False)
            print(f"Wrote {out.name}/{name}")
    pd.concat(parts, ignore_index=True).to_csv(out / "limma_results.csv", index=False)
    print(f"Wrote {out.name}/limma_results.csv ({len(labels)} contrast{'s' if len(labels) > 1 else ''})")


if __name__ == "__main__":
    main()
