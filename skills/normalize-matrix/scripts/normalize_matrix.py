#!/usr/bin/env python3
"""Normalise the sample columns of an intensity matrix, and draw the samples before and after.

Methods and where they come from:
  quantile          Bolstad et al. 2003 (Bioinformatics 19:185); missing values and ties handled as
                    limma's normalizeQuantiles does (Smyth).
  median-of-ratios  Anders & Huber 2010 (Genome Biol 11:R106), the DESeq size factors.
  width-adjustment  Perseus "width adjustment": subtract the median, divide what lies above it by
                    q3 - q2 and what lies below it by q2 - q1.
  vsn               Huber et al. 2002 (Bioinformatics 18 Suppl 1:S96): arsinh(a_j + b_j * y) with an
                    offset a_j and a scale b_j per sample, fitted by maximum profile likelihood, made
                    robust by least trimmed squares. Written here from the paper; it is not the
                    Bioconductor vsn package (see SKILL.md for the differences).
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
from matplotlib.cbook import boxplot_stats
from scipy.optimize import minimize
from scipy.stats import rankdata

METHODS = ["median", "mean", "quantile", "sum", "sum-lowest", "upper-quartile", "median-of-ratios", "zscore",
           "median-mad", "width-adjustment", "vsn", "reference", "none"]


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    return pd.read_csv(path, sep="," if path.suffix.lower() == ".csv" else "\t")


def names(items, columns):
    """Column names from the command line: separated by commas, or by spaces when the whole is not itself a column."""
    out = []
    for item in [p.strip() for given in items or [] for p in given.split(",") if p.strip()]:
        out += [item] if item in columns else item.split()
    return out


def quantile_normalise(x):
    """Every sample gets the same distribution: the mean of the samples' sorted values."""
    rows, cols = x.shape
    grid = np.linspace(0, 1, rows)
    valid = np.isfinite(x)
    counts = valid.sum(axis=0)
    ordered = np.full((rows, cols), np.nan)
    for j in range(cols):
        values = np.sort(x[valid[:, j], j])
        if counts[j] > 1:       # a sample with gaps is stretched over the full length before averaging
            ordered[:, j] = np.interp(grid, np.linspace(0, 1, counts[j]), values)
        elif counts[j] == 1:
            ordered[:, j] = values[0]
    target = np.nanmean(ordered, axis=1)
    out = np.full_like(x, np.nan)
    for j in range(cols):
        if counts[j] > 1:
            ranks = rankdata(x[valid[:, j], j])          # ties share their average rank
            out[valid[:, j], j] = np.interp((ranks - 1) / (counts[j] - 1), grid, target)
        elif counts[j] == 1:
            out[valid[:, j], j] = np.median(target)
    return out


def vsn_objective(theta, y, seen):
    """Minus the profile log-likelihood of Huber et al. 2002, and its gradient.

    h = arsinh(a_j + b_j*y); each protein has its own mean, all share one variance. Profiled over
    the means and the variance: N/2 * log(RSS/N) - sum(log dh/dy), with dh/dy = b_j / sqrt(1 + z^2).
    """
    cols = y.shape[1]
    a, log_b = theta[:cols], theta[cols:]
    by = np.exp(log_b) * y
    z = a + by
    root = np.sqrt(1 + z * z)
    h = np.arcsinh(z)
    count = seen.sum()
    residual = np.where(seen, h - (h * seen).sum(axis=1, keepdims=True) / seen.sum(axis=1, keepdims=True), 0.0)
    rss = (residual ** 2).sum()
    value = count / 2 * np.log(rss / count) - (seen * (log_b - np.log(root))).sum()
    pull = count / rss * residual / root
    grad_a = (seen * (pull + z / root ** 2)).sum(axis=0)
    grad_b = (seen * (pull * by - 1 + z * by / root ** 2)).sum(axis=0)
    return value, np.concatenate([grad_a, grad_b])


def vsn(y, trim=0.9, rounds=7, strata=10):
    """Returns the transformed matrix (glog, base 2), the offsets a_j and the scales b_j."""
    unit = np.nanmedian(y)
    y = y / unit                                  # only so the search starts near b = 1
    seen = np.isfinite(y)
    filled = np.where(seen, y, 0.0)
    fit_rows = seen.sum(axis=1) >= 2
    if fit_rows.sum() < 10 * y.shape[1]:
        sys.exit(f"Error: vsn needs many proteins seen in two or more samples; this table has {int(fit_rows.sum())}.")
    cols = y.shape[1]
    theta = np.zeros(2 * cols)
    use = fit_rows.copy()
    for _ in range(rounds):
        fit = minimize(vsn_objective, theta, args=(filled[use], seen[use]), jac=True, method="L-BFGS-B")
        theta = fit.x
        h = np.where(seen, np.arcsinh(theta[:cols] + np.exp(theta[cols:]) * filled), np.nan)
        with np.errstate(invalid="ignore"):
            level = np.nanmean(h, axis=1)
            spread = np.nanmean((h - level[:, None]) ** 2, axis=1)
        # Least trimmed squares: refit on the proteins that vary least, judged within bands of
        # intensity so that the trimming does not throw out one end of the range.
        band = np.full(len(y), -1)
        band[fit_rows] = (rankdata(level[fit_rows]) - 1) * strata // fit_rows.sum()
        keep = np.zeros(len(y), bool)
        for s in range(strata):
            inside = band == s
            if inside.any():
                keep[inside] = spread[inside] <= np.quantile(spread[inside], trim)
        if (keep == use).all():
            break
        use = keep
    a, b = theta[:cols], np.exp(theta[cols:]) / unit
    # arsinh(z) is close to ln(2z) for large z, so this shift puts strong signals on the log2 scale.
    out = h / np.log(2) - np.log2(2 * np.exp(np.mean(np.log(b))))
    return out, a, b, int(use.sum())


def draw(before, after, samples, method, png, logged_before, logged_after):
    """Box plots of every sample before and after, and the numbers of the boxes."""
    def shown(x, logged):
        if logged:
            return x
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(x > 0, np.log2(x), np.nan)
    rows = []
    fig, axes = plt.subplots(1, 2, figsize=(max(8, 0.45 * len(samples) + 4), 4.5), sharey=False)
    for ax, stage, x, logged in ((axes[0], "before", before, logged_before), (axes[1], "after", after, logged_after)):
        x = shown(x, logged)
        boxes = []
        for j, sample in enumerate(samples):
            values = x[np.isfinite(x[:, j]), j]
            if len(values) == 0:
                continue
            box = boxplot_stats(values, labels=[sample])[0]
            boxes.append(box)
            rows.append({"stage": stage, "sample": sample, "n": len(values), "whisker_low": box["whislo"], "q1": box["q1"],
                         "median": box["med"], "q3": box["q3"], "whisker_high": box["whishi"]})
        if boxes:
            ax.bxp(boxes, showfliers=False)
        ax.set_title(f"{stage} ({method})" if stage == "after" else stage)
        ax.set_ylabel("value" if logged else "log2 value (drawn logged)")
        ax.tick_params(axis="x", rotation=90, labelsize=7)
    fig.tight_layout()
    fig.savefig(png, dpi=200)
    plt.close(fig)
    numbers = png.with_name(png.stem + "_stats.csv")
    pd.DataFrame(rows).to_csv(numbers, index=False)
    return numbers


def main():
    parser = argparse.ArgumentParser(description="Normalise the sample columns of an intensity matrix")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output", required=True, help="Normalised matrix (CSV)")
    parser.add_argument("--method", default="median", choices=METHODS)
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"], help="Identifier columns; those that exist are used")
    parser.add_argument("--sample_columns", nargs="+", default=None, help="Sample columns, if not every numeric column is a sample")
    parser.add_argument("--log_space", action="store_true", help="The values are already log-transformed")
    parser.add_argument("--log_base", type=float, default=2.0, help="Base of the logarithm when --log_space is set")
    parser.add_argument("--target", default="average", choices=["average", "unit"],
                        help="average: bring every sample to the samples' average level. unit: the sample's median/mean/total becomes 1 (0 when logged)")
    parser.add_argument("--reference_samples", nargs="+", default=None, help="For method reference: the columns every protein is expressed relative to")
    parser.add_argument("--zeros_as_missing", action="store_true", help="Read zeros as missing values")
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in names(args.id_columns, table.columns) if c in table.columns]
    samples = names(args.sample_columns, table.columns) or [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])]
    unknown = [c for c in samples if c not in table.columns]
    if unknown:
        sys.exit(f"Error: no sample column(s) {', '.join(unknown)} in {Path(args.input).name}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    if len(samples) < 2:
        sys.exit(f"Error: normalisation needs two or more numeric sample columns; found {len(samples)} in {Path(args.input).name}.")
    x = table[samples].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    x[~np.isfinite(x)] = np.nan
    if args.zeros_as_missing:
        x[x == 0] = np.nan
    print(f"{Path(args.input).name}: {len(table)} rows, {len(samples)} samples, {int(np.isnan(x).sum())} missing values, "
          f"{'log' + format(args.log_base, 'g') if args.log_space else 'unlogged'} values")
    if not args.log_space and args.method not in ("vsn", "none") and np.nanmin(x) < 0:    # vsn takes background-subtracted values
        sys.exit("Error: the matrix has negative values, so it is not unlogged intensities. Pass --log_space if it is logged.")

    base, method, logged = args.log_base, args.method, args.log_space
    seen = np.isfinite(x)
    out, note = x.copy(), ""
    with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)      # empty samples give NaN, reported below
        if method in ("median", "upper-quartile", "sum", "sum-lowest"):
            # Measured on the unlogged scale, so the result is the same whether the log is taken before or after.
            linear = base ** x if logged else x
            level = {"median": np.nanmedian(linear, axis=0), "upper-quartile": np.nanquantile(linear, 0.75, axis=0)}.get(method)
            if level is None:
                level = np.nansum(linear, axis=0)
            if not np.all(level > 0):
                sys.exit(f"Error: the {method} of sample(s) {', '.join(s for s, v in zip(samples, level) if not v > 0)} is zero or undefined, so they cannot be scaled.")
            goal = level.min() if method == "sum-lowest" else 1.0 if args.target == "unit" else level.mean()
            factor = goal / level
            out = x + np.log(factor) / np.log(base) if logged else x * factor
            note = "factor per sample: " + ", ".join(f"{s}={f:.4g}" for s, f in zip(samples, factor))
        elif method == "mean":
            level = np.nanmean(x, axis=0)
            if logged:
                out = x - level + (0.0 if args.target == "unit" else level.mean())
            else:
                out = x / level * (1.0 if args.target == "unit" else level.mean())
        elif method == "median-of-ratios":
            logs = x if logged else np.log(x)
            whole = np.isfinite(logs).all(axis=1)
            if whole.sum() < 1:
                sys.exit("Error: median-of-ratios needs proteins with a positive value in every sample; this table has none.")
            size = np.median(logs[whole] - logs[whole].mean(axis=1, keepdims=True), axis=0)
            out = x - size if logged else x / np.exp(size)
            note = f"size factors from {int(whole.sum())} proteins seen in every sample: " + ", ".join(
                f"{s}={base ** v if logged else np.exp(v):.4g}" for s, v in zip(samples, size))
        elif method == "quantile":
            out = quantile_normalise(x)
        elif method == "zscore":
            out = (x - np.nanmean(x, axis=0)) / np.nanstd(x, axis=0, ddof=1)
        elif method == "median-mad":
            centre = np.nanmedian(x, axis=0)
            mad = 1.4826 * np.nanmedian(np.abs(x - centre), axis=0)
            out = (x - centre) / mad
            if args.target == "average":
                out = out * mad.mean() + centre.mean()
        elif method == "width-adjustment":
            q1, q2, q3 = np.nanquantile(x, [0.25, 0.5, 0.75], axis=0)
            moved = x - q2
            out = np.where(moved > 0, moved / (q3 - q2), moved / (q2 - q1))
        elif method == "reference":
            reference = names(args.reference_samples, table.columns)
            absent = [c for c in reference if c not in samples]
            if not reference or absent:
                sys.exit("Error: method reference needs --reference_samples naming sample columns"
                         + (f"; not among the samples: {', '.join(absent)}" if absent else "."))
            level = np.nanmean(x[:, [samples.index(c) for c in reference]], axis=1, keepdims=True)
            out = x - level if logged else np.where(level > 0, x / level, np.nan)
            note = f"{int((~np.isfinite(out) & seen).sum())} values lost: their protein has no value in the reference"
        elif method == "vsn":
            linear = base ** x if logged else x
            out, a, b, used = vsn(linear)
            note = (f"fitted on {used} proteins; the result is on a generalised log2 scale\n"
                    + "offset a and scale b per sample: " + ", ".join(f"{s}: a={u:.4g} b={v:.4g}" for s, u, v in zip(samples, a, b)))
    out = np.where(seen, out, np.nan)
    if method != "none" and not np.isfinite(out[seen]).all() and method != "reference":
        print(f"Warning: {int((~np.isfinite(out[seen])).sum())} values could not be normalised (a sample with no spread) and are left empty.")
        out[~np.isfinite(out)] = np.nan

    result = table.copy()
    result[samples] = out
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output, index=False)
    png = output.with_name(output.stem + "_boxplot.png")
    numbers = draw(x, out, samples, method, png, logged, logged or method == "vsn")
    print(f"method: {method}" + (f" (target: {args.target})" if method in ("median", "mean", "sum", "upper-quartile", "median-mad") else ""))
    if note:
        print(note)
    print(f"wrote {output.name}, {png.name}, {numbers.name}")


if __name__ == "__main__":
    main()
