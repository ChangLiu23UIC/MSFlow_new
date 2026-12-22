#!/usr/bin/env python3
"""t-test (two groups) or ANOVA (three or more) with the s0 fudge factor and permutation-based FDR.

Method: Tusher, Tibshirani & Chu (2001) "Significance analysis of microarrays applied to the
ionizing radiation response", PNAS 98:5116 (SAM), in the form Perseus uses it (Tyanova et al.
2016, Nat Methods 13:731): every protein gets d = difference / (standard error + s0), the sample
labels are permuted to see how large d gets by chance, and the q-value of a protein is the
smallest estimated FDR of any cutoff on |d| that still calls it. The p-value written beside it is
the ordinary t-test (or F-test) p-value, as on the y axis of a Perseus volcano plot.
"""

import argparse
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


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
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = np.where(ok, x, 0).sum(axis=1) / n
        ss = np.where(ok, (x - mean[:, None]) ** 2, 0).sum(axis=1)
    return n, mean, ss


def two_groups(x, n_first, welch, min_valid):
    """Second group minus first: difference, standard error, degrees of freedom, and the two means."""
    n1, m1, ss1 = moments(x[:, :n_first])
    n2, m2, ss2 = moments(x[:, n_first:])
    with np.errstate(invalid="ignore", divide="ignore"):
        if welch:
            a, b = ss1 / (n1 - 1) / n1, ss2 / (n2 - 1) / n2
            se = np.sqrt(a + b)
            df = (a + b) ** 2 / (a ** 2 / (n1 - 1) + b ** 2 / (n2 - 1))
        else:
            df = n1 + n2 - 2.0
            se = np.sqrt((ss1 + ss2) / df * (1 / n1 + 1 / n2))
    diff = m2 - m1
    diff[(n1 < min_valid) | (n2 < min_valid)] = np.nan
    return diff, se, df, m1, m2


def pairs(x, n_first, min_valid):
    """Paired test on second minus first, sample by sample."""
    n, mean, ss = moments(x[:, n_first:] - x[:, :n_first])
    with np.errstate(invalid="ignore", divide="ignore"):
        se = np.sqrt(ss / (n - 1) / n)
    mean[n < min_valid] = np.nan
    return mean, se, n - 1.0


def several_groups(x, sizes, min_valid):
    """SAM's multiclass statistic. Returns r and s (d = r / (s + s0)), the F statistic and its degrees of freedom.

    With two groups r is the absolute difference of the means and s its standard error.
    """
    parts, start = [], 0
    for size in sizes:
        parts.append(moments(x[:, start:start + size]))
        start += size
    n = np.array([p[0] for p in parts], dtype=float)
    mean = np.array([p[1] for p in parts])
    within = sum(p[2] for p in parts)
    total = n.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        grand = (n * mean).sum(axis=0) / total
        between = (n * (mean - grand) ** 2).sum(axis=0)
        df_within = total - len(sizes)
        r = np.sqrt(total / n.prod(axis=0) * between)
        s = np.sqrt(within / df_within * (1 / n).sum(axis=0))
        f = between / (len(sizes) - 1) / (within / df_within)
    r[(n < min_valid).any(axis=0)] = np.nan
    return r, s, f, df_within, mean


def q_values(observed, null, rounds):
    """q-value per observed |d|: permuted values at or above it per round, over observed values at or above it,
    then the smallest such ratio over all cutoffs at or below it."""
    null = np.sort(null)
    order = np.argsort(-observed)
    obs = observed[order]
    # the same numbers summed in another order can differ in the last digit; do not let that break a tie
    false = (len(null) - np.searchsorted(null, obs * (1 - 1e-12), side="left")) / rounds
    called = np.searchsorted(-obs, -obs, side="right")
    fdr = np.minimum(false / called, 1.0)
    q = np.empty(len(obs))
    q[order] = np.minimum.accumulate(fdr[::-1])[::-1]
    return q


def curve(d_cut, s0, df, x_max, y_max):
    """The line |d| = d_cut on a volcano plot: for a difference x, the ordinary t is d_cut*x / (x - s0*d_cut)."""
    start = s0 * d_cut
    if s0 > 0:
        x = start + np.geomspace(start * 1e-3, max(x_max * 1.1 - start, start), 300)
    else:
        x = np.linspace(0, x_max * 1.1, 50)
    with np.errstate(divide="ignore"):
        t = d_cut * x / (x - start) if s0 > 0 else np.full(len(x), d_cut)
        y = -np.log10(2 * stats.t.sf(t, df))
    keep = np.isfinite(y) & (y <= y_max * 1.5 + 1)
    x, y = x[keep], y[keep]
    return pd.DataFrame({"log2FC": np.concatenate([-x[::-1], x]), "neg_log10_p": np.concatenate([y[::-1], y]),
                         "side": ["left"] * len(x) + ["right"] * len(x)})


def main():
    parser = argparse.ArgumentParser(description="t-test or ANOVA with s0 and permutation-based FDR (Perseus, SAM)")
    parser.add_argument("--input", required=True, help="Matrix of log2 intensities: identifier columns and one column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--group1_samples", nargs="+", help="Sample columns of the first (reference) group")
    parser.add_argument("--group2_samples", nargs="+", help="Sample columns of the second group")
    parser.add_argument("--group_dict", help='Groups as JSON, or a JSON file: {"control": ["s1","s2"], "treated": ["s3","s4"]}')
    parser.add_argument("--test", default="student", choices=["student", "welch"])
    parser.add_argument("--paired", action="store_true", help="Two groups, same subjects in the same order")
    parser.add_argument("--s0", type=float, default=0.1, help="Fudge factor added to the standard error")
    parser.add_argument("--fdr", type=float, default=0.05, help="q-value at or below which a protein is significant")
    parser.add_argument("--n_permutations", type=int, default=250)
    parser.add_argument("--include_observed", action="store_true", help="Count the observed labelling among the permutations, as SAM does")
    parser.add_argument("--min_valid", type=int, default=2, help="Values a protein needs in every group to be tested")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    table = read_table(args.input)
    columns = [str(c) for c in table.columns]
    table.columns = columns
    if args.group_dict:
        text = args.group_dict.strip()
        try:
            groups = json.loads(text if text.startswith("{") else Path(text).read_text(encoding="utf-8"))
        except (OSError, ValueError) as problem:
            sys.exit(f"Error: --group_dict is neither JSON nor a JSON file ({problem}). Got: {text[:80]}")
        groups = {str(k): names(v if isinstance(v, list) else [v], columns) for k, v in groups.items()}
    elif args.group1_samples and args.group2_samples:
        groups = {"group1": names(args.group1_samples, columns), "group2": names(args.group2_samples, columns)}
    else:
        sys.exit("Error: give the groups, as --group1_samples and --group2_samples or as --group_dict.")
    if len(groups) < 2:
        sys.exit(f"Error: a test needs two or more groups; --group_dict has {len(groups)}.")
    samples = [s for members in groups.values() for s in members]
    missing = [s for s in samples if s not in columns]
    if missing:
        sys.exit(f"Error: no sample column(s) {', '.join(missing)} in {Path(args.input).name}. Its columns: {', '.join(columns[:20])}")
    if len(set(samples)) < len(samples):
        sys.exit("Error: a sample column is in more than one group, or twice in one.")
    if args.min_valid < 2:
        sys.exit("Error: --min_valid must be 2 or more; a variance needs two values.")
    if args.s0 < 0 or not 0 < args.fdr <= 1 or args.n_permutations < 1:
        sys.exit("Error: --s0 must be 0 or more, --fdr between 0 and 1, --n_permutations 1 or more.")
    sizes = [len(members) for members in groups.values()]
    two = len(groups) == 2
    if args.paired and (not two or sizes[0] != sizes[1]):
        sys.exit(f"Error: --paired needs two groups of the same size, in the same subject order; the groups have {sizes} samples.")
    try:
        x = table[samples].astype(float).to_numpy()
    except ValueError as problem:
        sys.exit(f"Error: a sample column holds something that is not a number ({problem}).")
    x = x - np.nanmean(np.where(np.isnan(x).all(axis=1, keepdims=True), 0, x), axis=1, keepdims=True)   # the tests ignore a row's level
    print(f"{Path(args.input).name}: {len(table)} rows; groups " + ", ".join(f"{g} ({n})" for g, n in zip(groups, sizes)))

    def statistic(data):
        """|d| of every row, with what else the results table needs."""
        if not two:
            r, s, f, df, means = several_groups(data, sizes, args.min_valid)
            return r / (s + args.s0), (f, df, means)
        if args.paired:
            diff, se, df = pairs(data, sizes[0], args.min_valid)
        else:
            diff, se, df, _, _ = two_groups(data, sizes[0], args.test == "welch", args.min_valid)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.abs(diff) / (se + args.s0), (diff, se, df)

    with np.errstate(invalid="ignore", divide="ignore"):
        d, rest = statistic(x)
    tested = np.isfinite(d)
    if not tested.any():
        sys.exit(f"Error: no row has {args.min_valid} or more values in every group, so nothing can be tested.")
    kept = x[tested]

    # Every relabelling when there are no more of them than asked for, else random ones. A relabelling that leaves
    # every group with its own samples (or two equal groups swapped) gives the observed statistics again, not a
    # chance result, so it is left out unless asked for.
    rng = np.random.default_rng(args.seed)
    n = len(samples)
    edges = np.cumsum([0] + sizes)

    def observed(order):
        return {frozenset(order[a:b].tolist()) for a, b in zip(edges, edges[1:])} == {frozenset(range(a, b)) for a, b in zip(edges, edges[1:])}

    if args.paired:
        half = np.arange(sizes[0])
        whole = 2 ** sizes[0] <= args.n_permutations
        flips = (list(itertools.product([False, True], repeat=sizes[0])) if whole
                 else [rng.random(sizes[0]) < 0.5 for _ in range(args.n_permutations)])
        # swapping the two samples of a subject changes the sign of its difference
        orders = [np.concatenate([np.where(f, half + sizes[0], half), np.where(f, half, half + sizes[0])]) for f in map(np.asarray, flips)]
    elif two and math.comb(n, sizes[0]) <= args.n_permutations:
        whole = True
        orders = [np.array(list(c) + [i for i in range(n) if i not in c]) for c in itertools.combinations(range(n), sizes[0])]
    else:
        whole = False
        orders = [rng.permutation(n) for _ in range(args.n_permutations)]
    if not args.include_observed:
        orders = [o for o in orders if not observed(o)]
    if not orders:
        sys.exit(f"Error: {n} samples in groups of {sizes} have no relabelling other than the observed one; more replicates are needed.")
    null = []
    with np.errstate(invalid="ignore", divide="ignore"):
        for order in orders:
            permuted = statistic(kept[:, order])[0]
            null.append(permuted[np.isfinite(permuted)])
    q = np.full(len(d), np.nan)
    q[tested] = q_values(d[tested], np.concatenate(null), len(orders))
    significant = q <= args.fdr          # NaN compares false

    ids = [c for c in names(args.id_columns, columns) if c in columns and c not in samples] or [c for c in columns[:1] if c not in samples]
    result = table[ids].copy()
    raw = table[samples].astype(float).to_numpy()
    with np.errstate(invalid="ignore", divide="ignore"):
        if two:
            diff, se, df = rest
            t = diff / se
            p = 2 * stats.t.sf(np.abs(t), df)
            start = 0
            result["log2FC"] = diff
            for number, size in enumerate(sizes, 1):
                result[f"mean_group{number}"] = moments(raw[:, start:start + size])[1]
                start += size
            result["t_statistic"] = t
            result["d_statistic"] = np.sign(diff) * d
        else:
            f, df, _ = rest
            p = stats.f.sf(f, len(groups) - 1, df)
            start = 0
            for group, size in zip(groups, sizes):
                result[f"mean_{group}"] = moments(raw[:, start:start + size])[1]
                start += size
            result["F_statistic"] = np.where(tested, f, np.nan)
            result["d_statistic"] = d
        p = np.where(tested, p, np.nan)
        result["df"] = np.where(tested, df, np.nan)
        result["pvalue"] = p
        result["neg_log10_p"] = -np.log10(p)
    result["q_value"] = q
    result["significant"] = significant
    if two:
        result["direction"] = np.where(~tested, "", np.where(result["log2FC"] > 0, "Up", "Down"))
    result = result.sort_values(["q_value", "pvalue"], kind="stable")

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    result.to_csv(out / "permutation_fdr_results.csv", index=False)
    kind = ("paired t-test" if args.paired else f"{args.test} t-test") if two else f"ANOVA over {len(groups)} groups"
    print(f"{kind}, s0 = {args.s0:g}, {len(orders)} {'(all) ' if whole else ''}permutations: "
          f"{int(tested.sum())} rows tested, {int(significant.sum())} significant at FDR {args.fdr:g}")
    if two:
        print(f"log2FC is {list(groups)[1]} minus {list(groups)[0]}")
    print(f"Wrote {out.name}/permutation_fdr_results.csv")
    if two:
        if significant.any():
            line = curve(d[significant].min(), args.s0, float(np.nanmedian(result["df"])), np.nanmax(np.abs(result["log2FC"])),
                         np.nanmax(result["neg_log10_p"][np.isfinite(result["neg_log10_p"])]))
        else:
            line = pd.DataFrame({"log2FC": [], "neg_log10_p": [], "side": []})
            print("No protein is significant, so the significance curve has no points.")
        line.to_csv(out / "significance_curve.csv", index=False)
        print(f"Wrote {out.name}/significance_curve.csv ({len(line)} points)")


if __name__ == "__main__":
    main()
