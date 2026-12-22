#!/usr/bin/env python3
"""ROTS: the reproducibility-optimised test statistic for two groups.

Method: Elo, Filen, Lahesmaa & Aittokallio (2008) "Reproducibility-optimized test statistic for
ranking genes in microarray studies", IEEE/ACM TCBB 5:423; Suomi, Seyednasrollah, Jaakkola, Faux
& Elo (2017) "ROTS: An R package for reproducibility-optimized statistical testing", PLoS Comput
Biol 13:e1005562. The statistic is d = |mean difference| / (a1 + a2 * standard error). a1, a2 and
a top-list size are chosen to maximise Z = (R - R0) / sd(R), where R is the average overlap of
the top lists of two bootstrap datasets, R0 the same for datasets with permuted labels, and sd(R)
the spread of the bootstrap overlaps. p-values and FDR come from the permuted datasets.
"""

import argparse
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


def names(items, columns):
    """Column names given as several values, or as one value with commas or spaces between them."""
    found = []
    for piece in (p.strip() for item in items or [] for p in str(item).split(",")):
        if piece:
            found += [piece] if piece in columns else piece.split()
    return found


def moments(x):
    """Per row, ignoring empty cells: how many values, their mean, their sum of squares about the mean."""
    ok = ~np.isnan(x)
    n = ok.sum(axis=1)
    mean = np.where(ok, x, 0).sum(axis=1) / n
    return n, mean, np.where(ok, (x - mean[:, None]) ** 2, 0).sum(axis=1)


def difference(first, second, paired):
    """Second minus first per row, and its standard error (pooled variance, or of the paired differences)."""
    if paired:
        n, mean, ss = moments(second - first)
        se = np.sqrt(ss / (n - 1) / n)
        mean[n < 2] = np.nan
        return mean, se
    n1, m1, ss1 = moments(first)
    n2, m2, ss2 = moments(second)
    se = np.sqrt((ss1 + ss2) / (n1 + n2 - 2) * (1 / n1 + 1 / n2))
    diff = m2 - m1
    diff[(n1 < 2) | (n2 < 2)] = np.nan
    return diff, se


def overlaps(one, two, a1, a2, sizes):
    """For every (a1, a2) and every top-list size: the share of the top list that two datasets have in common."""
    rows = len(one[0])
    ranked = []
    for diff, se in (one, two):
        d = np.abs(diff) / (a1[:, None] + a2[:, None] * se)
        ranked.append(np.argsort(-np.where(np.isnan(d), -1.0, d), axis=1, kind="stable"))
    place = np.empty_like(ranked[1])
    np.put_along_axis(place, ranked[1], np.arange(rows)[None, :], axis=1)
    # a row is in both top-N lists when N is above the worse of its two places
    worse = np.maximum(np.take_along_axis(place, ranked[0], axis=1), np.arange(rows))
    return np.array([np.bincount(w, minlength=rows).cumsum()[sizes - 1] / sizes for w in worse])


def main():
    parser = argparse.ArgumentParser(description="ROTS: reproducibility-optimised test statistic for two groups")
    parser.add_argument("--input", required=True, help="Matrix of log2 intensities: identifier columns and one column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--group1_samples", nargs="+", required=True, help="Sample columns of the first (reference) group")
    parser.add_argument("--group2_samples", nargs="+", required=True, help="Sample columns of the second group")
    parser.add_argument("--paired", action="store_true", help="Same subjects in the same order in both groups")
    parser.add_argument("--n_bootstrap", type=int, default=1000, help="Pairs of bootstrap datasets, and pairs of permuted ones")
    parser.add_argument("--max_top_list", type=int, help="Largest top-list size tried; default a quarter of the proteins")
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    table = read_table(args.input)
    columns = [str(c) for c in table.columns]
    table.columns = columns
    group1, group2 = names(args.group1_samples, columns), names(args.group2_samples, columns)
    missing = [s for s in group1 + group2 if s not in columns]
    if missing:
        sys.exit(f"Error: no sample column(s) {', '.join(missing)} in {Path(args.input).name}. Its columns: {', '.join(columns[:20])}")
    if len(set(group1 + group2)) < len(group1 + group2):
        sys.exit("Error: a sample column is in both groups, or twice in one.")
    n1, n2 = len(group1), len(group2)
    if args.paired and n1 != n2:
        sys.exit(f"Error: --paired needs groups of the same size, in the same subject order; they have {n1} and {n2} samples.")
    if min(n1, n2) < (3 if args.paired else 2):
        sys.exit(f"Error: ROTS needs replicates to resample: the groups have {n1} and {n2} samples.")
    if args.n_bootstrap < 2:
        sys.exit("Error: --n_bootstrap must be 2 or more; the spread of the overlaps needs two pairs.")
    try:
        x = table[group1 + group2].astype(float).to_numpy()
    except ValueError as problem:
        sys.exit(f"Error: a sample column holds something that is not a number ({problem}).")
    np.seterr(invalid="ignore", divide="ignore")
    real_diff, real_se = difference(x[:, :n1], x[:, n1:], args.paired)
    tested = np.isfinite(real_diff) & np.isfinite(real_se)
    if not tested.any():
        sys.exit("Error: no row has two or more values in each group, so nothing can be tested.")
    data = x[tested]
    data = data - np.nanmean(data, axis=1, keepdims=True)
    rows = len(data)
    print(f"{Path(args.input).name}: {len(table)} rows, {rows} with enough values; groups of {n1} and {n2} samples")

    # The grids of the R package: a1 from 0 to 5 with a2 = 1, and the plain difference (a1 = 1, a2 = 0).
    a1 = np.concatenate([np.arange(0, 21) / 100, np.arange(11, 51) / 50, np.arange(6, 26) / 5, [1.0]])
    a2 = np.concatenate([np.ones(len(a1) - 1), [0.0]])
    largest = args.max_top_list or rows // 4
    sizes = np.concatenate([np.arange(1, 21) * 5, np.arange(11, 51) * 10, np.arange(21, 41) * 25, np.arange(11, 1001) * 100])
    sizes = sizes[(sizes < largest) & (sizes <= rows)]
    if not len(sizes):
        sys.exit(f"Error: no top-list size to try: sizes start at 5 and must be below --max_top_list ({largest}), "
                 f"with {rows} proteins. Give a larger --max_top_list, or use a t-test for so few proteins.")

    rng = np.random.default_rng(args.seed)
    everything = np.arange(n1 + n2)

    def resample(size):
        """Draw with replacement, but never the same sample every time (its variance would be 0)."""
        while True:
            drawn = rng.integers(0, size, size)
            if len(set(drawn.tolist())) > 1:
                return drawn

    def bootstrap():
        if args.paired:
            drawn = resample(n1)
            return difference(data[:, drawn], data[:, n1 + drawn], True)
        return difference(data[:, resample(n1)], data[:, n1 + resample(n2)], False)

    def permuted():
        """The labels of one dataset under no difference: shuffled, or swapped within random pairs."""
        if args.paired:
            swap = rng.random(n1) < 0.5
            return np.concatenate([np.where(swap, everything[n1:], everything[:n1]), np.where(swap, everything[:n1], everything[n1:])])
        return rng.permutation(n1 + n2)

    total = np.zeros((len(a1), len(sizes)))
    squares = np.zeros_like(total)
    null_total = np.zeros_like(total)
    shuffles = []
    for _ in range(args.n_bootstrap):
        share = overlaps(bootstrap(), bootstrap(), a1, a2, sizes)
        total += share
        squares += share ** 2
        pair = [permuted(), permuted()]
        shuffles += pair
        null_total += overlaps(*(difference(data[:, order[:n1]], data[:, order[n1:]], args.paired) for order in pair), a1, a2, sizes)
    b = args.n_bootstrap
    reproducibility = total / b
    spread = np.sqrt(np.maximum(squares - b * reproducibility ** 2, 0) / (b - 1))
    z = (reproducibility - null_total / b) / spread
    z[~np.isfinite(z)] = -np.inf
    if not np.isfinite(z).any():
        sys.exit("Error: the bootstrap overlaps do not vary, so no statistic can be chosen. Use more samples or a larger --n_bootstrap.")
    best_a, best_n = np.unravel_index(np.argmax(z), z.shape)
    one, two = a1[best_a], a2[best_a]

    # p-value: the share of permuted statistics at or above the observed one. FDR: per observed value, the median over
    # the permuted datasets of (permuted at or above it) / (observed at or above it), made monotone.
    diff, se = real_diff[tested], real_se[tested]
    d = np.abs(diff) / (one + two * se)
    order = np.argsort(-d, kind="stable")
    ratios = np.empty((len(shuffles), rows))
    pooled = []
    for number, shuffle in enumerate(shuffles):
        null_diff, null_se = difference(data[:, shuffle[:n1]], data[:, shuffle[n1:]], args.paired)
        null = np.abs(null_diff) / (one + two * null_se)
        null = np.sort(null[np.isfinite(null)])
        ratios[number] = (len(null) - np.searchsorted(null, d[order], side="left")) / np.arange(1, rows + 1)
        pooled.append(null)
    pooled = np.sort(np.concatenate(pooled))
    fdr = np.minimum(np.median(ratios, axis=0), 1.0)
    q = np.full(len(table), np.nan)
    q[np.flatnonzero(tested)[order]] = np.minimum.accumulate(fdr[::-1])[::-1]
    p = np.full(len(table), np.nan)
    p[tested] = (len(pooled) - np.searchsorted(pooled, d, side="left")) / len(pooled)
    statistic = np.full(len(table), np.nan)
    statistic[tested] = np.sign(diff) * d

    ids = [c for c in names(args.id_columns, columns) if c in columns and c not in group1 + group2] or [c for c in columns[:1] if c not in group1 + group2]
    result = table[ids].copy()
    result["log2FC"] = np.where(tested, real_diff, np.nan)
    result["mean_group1"] = moments(x[:, :n1])[1]
    result["mean_group2"] = moments(x[:, n1:])[1]
    result["rots_statistic"] = statistic
    result["pvalue"] = p
    result["q_value"] = q
    result["significant"] = q <= args.fdr
    result["direction"] = np.where(~tested, "", np.where(result["log2FC"] > 0, "Up", "Down"))
    result = result.sort_values(["q_value", "pvalue"], kind="stable")

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    result.to_csv(out / "rots_results.csv", index=False)
    pd.DataFrame([{"a1": one, "a2": two, "top_list_size": int(sizes[best_n]), "reproducibility": reproducibility[best_a, best_n],
                   "null_reproducibility": null_total[best_a, best_n] / b, "z_score": z[best_a, best_n],
                   "n_bootstrap": b, "paired": args.paired, "seed": args.seed}]).to_csv(out / "rots_parameters.csv", index=False)
    print(f"{b} bootstrap pairs: a1 = {one:g}, a2 = {two:g}, top list {int(sizes[best_n])}, "
          f"reproducibility {reproducibility[best_a, best_n]:.3f}, Z = {z[best_a, best_n]:.2f}")
    print(f"{int(result['significant'].sum())} of {rows} significant at FDR {args.fdr:g}; log2FC is group 2 minus group 1")
    print(f"Wrote {out.name}/rots_results.csv and {out.name}/rots_parameters.csv")


if __name__ == "__main__":
    main()
