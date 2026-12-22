#!/usr/bin/env python3
"""Fill the missing values of an intensity matrix by one of several published methods.

  normal          Perseus "replace missing values from normal distribution" (Tyanova et al. 2016,
                  Nat Methods 13:731): draws from N(mean - shift*sd, (width*sd)^2) of the valid values.
  knn             k nearest proteins (Troyanskaya et al. 2001, Bioinformatics 17:520), with
                  scikit-learn's KNNImputer.
  qrilc           Quantile regression imputation of left-censored data (Lazar et al. 2016,
                  J Proteome Res 15:1116), following imputeLCMD::impute.QRILC.
  ppca            Probabilistic PCA fitted by EM over the observed cells (Tipping & Bishop 1999,
                  J R Stat Soc B 61:611). It stands in for bpca (Oba et al. 2003), which it is not.
  min, low-percentile, fixed, mean, median: what their names say.
"""

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, truncnorm

SCOPES = {"normal": ["sample", "matrix"], "min": ["sample", "protein", "matrix"], "low-percentile": ["sample", "matrix"],
          "mean": ["protein", "sample", "group"], "median": ["protein", "sample", "group"]}
RANDOM = ("normal", "qrilc")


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


def along(values, scope, x):
    """A per-sample, per-protein or whole-matrix number, shaped to fill the matrix."""
    return np.broadcast_to(values[None, :] if scope == "sample" else values[:, None] if scope == "protein" else values, x.shape)


def qrilc(x, rng, tune_sigma):
    """Per sample: the mean and sd of the full distribution are read off a straight line through
    the quantiles of the observed values against normal quantiles that start at the missing
    fraction; missing values are drawn from that normal, truncated above at the censoring point."""
    filled, skipped = x.copy(), []
    for j in range(x.shape[1]):
        gone = np.isnan(x[:, j])
        share = gone.mean()
        if not gone.any():
            continue
        if share >= 0.99 or (~gone).sum() < 3:
            skipped.append(j)
            continue
        upper = 0.99
        q_normal = norm.ppf(share + 0.001 + np.arange(100) * (upper - share) / (upper * 100))
        q_seen = np.nanquantile(x[:, j], 0.001 + 0.01 * np.arange(100))
        sd, mean = np.polyfit(q_normal, q_seen, 1)
        if not sd > 0:
            skipped.append(j)
            continue
        cut = norm.ppf(share + 0.001, mean, sd)
        spread = sd * tune_sigma
        filled[gone, j] = truncnorm.rvs(-np.inf, (cut - mean) / spread, loc=mean, scale=spread, size=int(gone.sum()), random_state=rng)
    return filled, skipped


def ppca(x, components, seed, max_iter=500, tol=1e-5):
    """x = mean + W z + noise, with proteins as the observations and samples as the variables.
    EM in which each protein's hidden z is inferred from the samples it was seen in; a missing
    value is then its expected value given that z."""
    n, d = x.shape
    seen = np.isfinite(x)
    rng = np.random.default_rng(seed)
    mean = np.nanmean(x, axis=0)
    scale = np.nanstd(x)
    weights = rng.normal(0, scale / np.sqrt(d), (d, components))
    noise = scale ** 2
    patterns, which = np.unique(seen, axis=0, return_inverse=True)
    which = which.ravel()
    filled0 = np.where(seen, x, 0.0)
    previous = None
    for _ in range(max_iter):
        z = np.zeros((n, components))
        covariances = np.zeros((len(patterns), components, components))
        for p, pattern in enumerate(patterns):
            rows = which == p
            w = weights[pattern]
            inverse = np.linalg.inv(w.T @ w + noise * np.eye(components))
            z[rows] = (filled0[rows][:, pattern] - mean[pattern]) @ w @ inverse
            covariances[p] = noise * inverse
        squares = 0.0
        for j in range(d):
            rows = seen[:, j]
            zj = z[rows]
            uncertainty = np.tensordot(np.bincount(which[rows], minlength=len(patterns)), covariances, axes=1)
            second = zj.T @ zj + uncertainty
            mean[j] = np.mean(x[rows, j] - zj @ weights[j])
            weights[j] = np.linalg.solve(second, zj.T @ (x[rows, j] - mean[j]))
            residual = x[rows, j] - mean[j] - zj @ weights[j]
            squares += (residual ** 2).sum() + weights[j] @ uncertainty @ weights[j]
        noise = max(squares / seen.sum(), 1e-12)
        estimate = mean + z @ weights.T
        if previous is not None and np.max(np.abs(estimate - previous)) < tol * scale:
            break
        previous = estimate
    return np.where(seen, x, estimate)


def impute(x, args, scope, seed, group_columns):
    """The matrix with every missing cell the method can fill, filled."""
    method, gone = args.method, np.isnan(x)
    rng = np.random.default_rng(seed)
    if method == "normal":
        if scope == "matrix":
            mean, sd = np.full(x.shape[1], np.nanmean(x)), np.full(x.shape[1], np.nanstd(x, ddof=1))
        else:
            mean, sd = np.nanmean(x, axis=0), np.nanstd(x, axis=0, ddof=1)
        draws = rng.normal(mean - args.shift * sd, args.width * sd, x.shape)
        return np.where(gone, draws, x)
    if method in ("min", "low-percentile"):
        axis = {"sample": 0, "protein": 1, "matrix": None}[scope]
        if method == "min":
            low = np.nanmin(x, axis=axis) * args.fraction
        else:       # the mean of the values at or below the percentile
            edge = np.nanpercentile(x, args.percentile, axis=axis, keepdims=True)
            low = np.nanmean(np.where(x <= edge, x, np.nan), axis=axis)
        return np.where(gone, along(np.asarray(low), scope, x), x)
    if method == "fixed":
        return np.where(gone, args.value, x)
    if method in ("mean", "median"):
        centre = np.nanmean if method == "mean" else np.nanmedian
        if scope == "group":
            fill = np.full(x.shape, np.nan)
            for columns in group_columns.values():
                fill[:, columns] = centre(x[:, columns], axis=1)[:, None]
        else:
            fill = along(centre(x, axis=0 if scope == "sample" else 1), scope, x)
        return np.where(gone, fill, x)
    usable_rows, usable_cols = (~gone).any(axis=1), (~gone).any(axis=0)
    part = x[np.ix_(usable_rows, usable_cols)]
    out = x.copy()
    if method == "knn":
        from sklearn.impute import KNNImputer      # slow to load, so only when asked for
        k = min(args.k, usable_rows.sum() - 1)
        out[np.ix_(usable_rows, usable_cols)] = KNNImputer(n_neighbors=max(k, 1)).fit_transform(part)
    elif method == "qrilc":
        out, skipped = qrilc(x, rng, args.tune_sigma)
        if skipped:
            print(f"Warning: QRILC left {len(skipped)} sample(s) as they were: too few values to fit a distribution.")
    elif method == "ppca":
        if not 1 <= args.n_components < part.shape[1]:
            sys.exit(f"Error: --n_components must be between 1 and {part.shape[1] - 1} (one less than the {part.shape[1]} samples with values); got {args.n_components}.")
        out[np.ix_(usable_rows, usable_cols)] = ppca(part, args.n_components, seed)
    return out


def main():
    parser = argparse.ArgumentParser(description="Fill the missing values of an intensity matrix")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--output", required=True, help="Imputed matrix (CSV)")
    parser.add_argument("--method", default="normal", choices=["normal", "min", "low-percentile", "fixed", "mean", "median", "knn", "qrilc", "ppca"])
    parser.add_argument("--scope", default="default", choices=["default", "sample", "protein", "group", "matrix"],
                        help="What the numbers are taken from. normal: sample (default) or matrix. min: sample, protein or matrix. mean/median: protein, sample or group")
    parser.add_argument("--width", type=float, default=0.3, help="normal: sd of the draws, as a fraction of the sd of the valid values")
    parser.add_argument("--shift", type=float, default=1.8, help="normal: how many sds below the mean the draws are centred")
    parser.add_argument("--fraction", type=float, default=1.0, help="min: the fill is this fraction of the minimum (0.5 = half the minimum)")
    parser.add_argument("--percentile", type=float, default=1.0, help="low-percentile: fill with the mean of the values at or below this percentile")
    parser.add_argument("--value", type=float, default=0.0, help="fixed: the value written into every missing cell")
    parser.add_argument("--k", type=int, default=10, help="knn: number of neighbouring proteins")
    parser.add_argument("--tune_sigma", type=float, default=1.0, help="qrilc: multiplies the sd of the fitted distribution")
    parser.add_argument("--n_components", type=int, default=2, help="ppca: number of components")
    parser.add_argument("--group_dict", default=None, help='Groups of samples as JSON, {"control": ["s1","s2"], "treated": ["s3","s4"]}')
    parser.add_argument("--min_valid_in_group", type=int, default=0, help="Fill a protein's gaps in a group only if that group has at least this many valid values for it")
    parser.add_argument("--repeats", type=int, default=1, help="Write this many imputations, each with its own seed (normal and qrilc)")
    parser.add_argument("--write_mask", action="store_true", help="Also write a table that marks the imputed cells")
    parser.add_argument("--zeros_as_missing", action="store_true", help="Read zeros as missing values")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"], help="Identifier columns; those that exist are used")
    parser.add_argument("--sample_columns", nargs="+", default=None, help="Sample columns, if not every numeric column is a sample")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    table = read_table(args.input)
    ids = [c for c in names(args.id_columns, table.columns) if c in table.columns]
    groups = {}
    if args.group_dict:
        try:
            text = Path(args.group_dict).read_text(encoding="utf-8") if not args.group_dict.lstrip().startswith("{") else args.group_dict
            groups = {str(g): [str(s) for s in members] for g, members in json.loads(text).items()}
        except (OSError, ValueError, AttributeError, TypeError) as problem:
            sys.exit(f"Error: --group_dict must be JSON like {{\"control\": [\"s1\", \"s2\"]}}: {problem}")
    samples = names(args.sample_columns, table.columns) or [c for c in table.columns if c not in ids and pd.api.types.is_numeric_dtype(table[c])]
    unknown = [c for c in samples + [s for members in groups.values() for s in members] if c not in table.columns]
    if unknown:
        sys.exit(f"Error: no sample column(s) {', '.join(dict.fromkeys(unknown))} in {Path(args.input).name}. Its columns: {', '.join(map(str, table.columns[:20]))}")
    if len(samples) < 1:
        sys.exit(f"Error: no numeric sample columns in {Path(args.input).name}.")
    scope = SCOPES.get(args.method, ["default"])[0] if args.scope == "default" else args.scope
    if args.method in SCOPES and scope not in SCOPES[args.method]:
        sys.exit(f"Error: method {args.method} takes --scope {' or '.join(SCOPES[args.method])}, not {scope}.")
    if (scope == "group" or args.min_valid_in_group > 0) and not groups:
        sys.exit("Error: --scope group and --min_valid_in_group need --group_dict to say which samples form a group.")
    group_columns = {g: [samples.index(s) for s in members if s in samples] for g, members in groups.items()}

    x = table[samples].apply(pd.to_numeric, errors="coerce").to_numpy(float)
    x[~np.isfinite(x)] = np.nan
    if args.zeros_as_missing:
        x[x == 0] = np.nan
    gone = np.isnan(x)
    print(f"{Path(args.input).name}: {len(table)} rows, {len(samples)} samples, {int(gone.sum())} missing values ({gone.mean():.1%})")
    if not (~gone).any():
        sys.exit("Error: the sample columns hold no values at all, so there is nothing to impute from.")
    if args.method in ("normal", "qrilc") and np.nanmax(x) > 100:
        print("Warning: the values look unlogged (largest above 100). This method assumes log-transformed intensities.")

    may_fill = gone.copy()
    if args.min_valid_in_group > 0:
        may_fill[:] = False
        for columns in group_columns.values():
            enough = (~gone[:, columns]).sum(axis=1) >= args.min_valid_in_group
            may_fill[np.ix_(enough, columns)] = gone[np.ix_(enough, columns)]

    repeats = args.repeats if args.method in RANDOM else 1
    if args.repeats > 1 and repeats == 1:
        print(f"Note: method {args.method} has no random step, so one imputation is written, not {args.repeats}.")
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    written = []
    for n in range(repeats):
        with np.errstate(invalid="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)       # rows or samples with no values give NaN, counted below
            filled = impute(x, args, scope, args.seed + n, group_columns)
        filled = np.where(may_fill, filled, x)
        result = table.copy()
        result[samples] = filled
        path = output if n == 0 else output.with_name(f"{output.stem}_rep{n + 1}{output.suffix}")
        result.to_csv(path, index=False)
        written.append(path.name)
    done = gone & ~np.isnan(filled)
    print(f"method: {args.method}" + (f" (scope: {scope})" if args.method in SCOPES else "") + f", seed {args.seed}")
    print(f"filled {int(done.sum())} of {int(gone.sum())} missing values; {int(np.isnan(filled).sum())} left missing"
          + (f" (their group has fewer than {args.min_valid_in_group} valid values, or the method had nothing to go on)" if np.isnan(filled).any() else ""))
    if args.write_mask:
        mask = table[ids].copy()
        mask[samples] = done
        mask_path = output.with_name(output.stem + "_mask.csv")
        mask.to_csv(mask_path, index=False)
        written.append(mask_path.name)
    print("wrote " + ", ".join(written))


if __name__ == "__main__":
    main()
