#!/usr/bin/env python3
"""Protein half-lives from pulse or pulse-chase time courses.

Each protein's fraction remaining over time is fitted by least squares with
  one-level   y = exp(-k t)                                   half-life ln 2 / k
  two-level   two pools:   y = a exp(-k1 t) + (1 - a) exp(-k2 t)
              sequential:  A -> B -> gone, y = A + B, with A(0) = 1:
                           y = exp(-k1 t) + k1 / (k2 - k1) (exp(-k1 t) - exp(-k2 t))
              half-life = the time at which y = 0.5, solved numerically
and the model with the lower AIC = n ln(RSS / n) + 2 p is kept (Akaike 1974; least-squares form in
Burnham & Anderson, Model Selection and Multimodel Inference, 2002, section 2.2).
"""

import argparse
import json
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq, least_squares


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


def one_level(t, k):
    return np.exp(-k * t)


def two_pool(t, a, k1, k2):
    return a * np.exp(-k1 * t) + (1 - a) * np.exp(-k2 * t)


def sequential(t, k1, k2):
    if abs(k2 - k1) < 1e-9 * max(k1, 1e-12):
        return (1 + k1 * t) * np.exp(-k1 * t)
    return np.exp(-k1 * t) + k1 / (k2 - k1) * (np.exp(-k1 * t) - np.exp(-k2 * t))


def starts(name, k0):
    if name == "one_level":
        return [[k0]], ([0], [np.inf])
    if name == "two_pool":
        return [[0.5, 3 * k0, k0 / 3], [0.8, 2 * k0, k0 / 10], [0.3, 5 * k0, k0 / 2]], ([0, 0, 0], [1, np.inf, np.inf])
    return [[2 * k0, 2 * k0], [k0, 5 * k0], [5 * k0, k0]], ([0, 0], [np.inf, np.inf])


MODELS = {"one_level": one_level, "two_pool": two_pool, "sequential": sequential}


def fit(name, t, y):
    """Least-squares parameters, residual sum of squares and parameter covariance."""
    model = MODELS[name]
    positive = (y > 0) & (y < 1) & (t > 0)
    k0 = float(np.median(-np.log(y[positive]) / t[positive])) if positive.any() else np.log(2) / max(np.median(t[t > 0]), 1e-9)
    k0 = min(max(k0, 1e-6), 1e6)
    first, bounds = starts(name, k0)
    best = None
    for x0 in first:
        found = least_squares(lambda p: model(t, *p) - y, x0, bounds=bounds, x_scale=np.maximum(np.abs(x0), 1e-6))
        if best is None or found.cost < best.cost:
            best = found
    p = best.x.copy()
    if name == "two_pool" and p[2] > p[1]:           # the first pool is the fast one
        p = np.array([1 - p[0], p[2], p[1]])
    rss = float(2 * best.cost)
    cov = np.linalg.pinv(best.jac.T @ best.jac) * rss / max(len(t) - len(p), 1)
    return p, rss, cov


def half_life(name, p):
    if name == "one_level":
        return np.log(2) / p[0] if p[0] > 0 else np.inf
    curve = lambda t: float(MODELS[name](np.asarray(t, dtype=float), *p)) - 0.5
    high = 1.0
    while curve(high) > 0:
        high *= 4
        if high > 1e12:
            return np.inf           # a stable pool holds more than half: it never falls to 50%
    return brentq(curve, 0, high)


def interval(name, p, cov, n, level):
    """Wald interval of the half-life. One-level: the interval of k, turned into half-lives.
    Two-level: delta method, with the gradient of the half-life taken numerically."""
    tq = stats.t.ppf(0.5 + level / 2, max(n - len(p), 1))
    if name == "one_level":
        se = np.sqrt(cov[0, 0])
        low_k, high_k = p[0] - tq * se, p[0] + tq * se
        return np.log(2) / high_k, (np.log(2) / low_k if low_k > 0 else np.inf)
    h = half_life(name, p)
    if not np.isfinite(h):
        return np.nan, np.nan
    grad = np.zeros(len(p))
    for i in range(len(p)):
        step = np.zeros(len(p))
        step[i] = max(abs(p[i]) * 1e-4, 1e-8)
        up, down = half_life(name, p + step), half_life(name, np.maximum(p - step, 0))
        grad[i] = (up - down) / (2 * step[i]) if np.isfinite(up) and np.isfinite(down) else np.nan
    se = np.sqrt(grad @ cov @ grad)
    return (max(h - tq * se, 0), h + tq * se) if np.isfinite(se) else (np.nan, np.nan)


def main():
    parser = argparse.ArgumentParser(description="Protein half-life from one-level and two-level decay fits")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one column per sample")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--time_dict", required=True, help='JSON: time point -> sample columns, {"0": ["a"], "4": ["b"]}')
    parser.add_argument("--group_dict", default="", help='JSON: condition -> sample columns, to compare two conditions')
    parser.add_argument("--value_type", default="percent_remaining",
                        choices=["percent_remaining", "fraction_remaining", "percent_labelled", "fraction_labelled", "intensity"])
    parser.add_argument("--model", default="auto", choices=["auto", "one_level", "two_level"])
    parser.add_argument("--two_level_form", default="two_pool", choices=["two_pool", "sequential"])
    parser.add_argument("--min_timepoints", type=int, default=3, help="Time points with a value that a protein needs")
    parser.add_argument("--ci_level", type=float, default=0.95)
    parser.add_argument("--bootstrap", type=int, default=0, help="Residual-bootstrap rounds for the half-life interval; 0 = Wald interval")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    parser.add_argument("--plot_proteins", nargs="+", default=None, help="Identifiers to draw; default the first top_n fitted")
    parser.add_argument("--top_n", type=int, default=6)
    parser.add_argument("--time_unit", default="days")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    try:
        times = {float(k): listed(v if isinstance(v, list) else [v], table.columns) for k, v in json.loads(args.time_dict).items()}
        groups = json.loads(args.group_dict) if args.group_dict else {}
    except ValueError as e:
        sys.exit(f"Error: --time_dict and --group_dict must be JSON such as {{\"0\": [\"s1\"], \"4\": [\"s2\"]}} with numbers as time points ({e}).")
    time_of = {s: t for t, columns in times.items() for s in columns}
    missing = [s for s in time_of if s not in table.columns]
    if missing:
        sys.exit(f"Error: sample column '{missing[0]}' of --time_dict is not in the table. It has: {', '.join(map(str, table.columns[:20]))}")
    if len(times) < 3:
        sys.exit(f"Error: --time_dict has {len(times)} time points; a decay curve needs at least 3.")
    groups = {g: listed(c, table.columns) for g, c in groups.items()} or {"all": list(time_of)}
    for g, columns in groups.items():
        stray = [s for s in columns if s not in time_of]
        if stray:
            sys.exit(f"Error: sample '{stray[0]}' of group '{g}' has no time point in --time_dict.")
    ids = [c for c in listed(args.id_columns, table.columns) if c in table.columns] or [table.columns[0]]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)
    two = args.two_level_form

    values = table[list(time_of)].apply(pd.to_numeric, errors="coerce")
    if args.value_type.startswith("percent"):
        values = values / 100
    if args.value_type.endswith("labelled"):
        values = 1 - values
    rows, curves, fits = [], [], {}
    for g, columns in groups.items():
        t_all = np.array([time_of[s] for s in columns])
        block = values[columns].values.astype(float)
        if args.value_type == "intensity":            # relative to the mean of the first time point
            start = np.nanmean(np.where(t_all == t_all.min(), block, np.nan), axis=1, keepdims=True) if len(block) else block
            with np.errstate(all="ignore"):
                block = block / np.where(start > 0, start, np.nan)
        for i in range(len(table)):
            ok = np.isfinite(block[i])
            t, y = t_all[ok], block[i][ok]
            line = {**{c: table[c].iat[i] for c in ids}, "condition": g, "n_points": len(y), "n_timepoints": len(np.unique(t))}
            if line["n_timepoints"] < args.min_timepoints:
                rows.append(line)
                continue
            means = pd.Series(y).groupby(t).mean()
            line["auc"] = float(np.trapezoid(means.values, means.index.values))
            done, aic = {}, {}
            for name in (["one_level"] if args.model != "two_level" else []) + ([two] if args.model != "one_level" else []):
                n_par = len(starts(name, 1)[0][0])
                if len(np.unique(t)) <= n_par:          # as many parameters as time points: nothing left to judge the fit
                    continue
                p, rss, cov = fit(name, t, y)
                done[name] = (p, rss, cov)
                aic[name] = len(y) * np.log(max(rss, 1e-20) / len(y)) + 2 * n_par     # two perfect fits tie, and the simpler model is kept
            if not done:
                rows.append(line)
                continue
            chosen = min(aic, key=aic.get)
            p, rss, cov = done[chosen]
            total = ((y - y.mean()) ** 2).sum()
            line.update(model="one_level" if chosen == "one_level" else f"two_level ({two})", half_life=half_life(chosen, p),
                        r2=1 - rss / total if total > 0 else np.nan, aic_one_level=aic.get("one_level", np.nan), aic_two_level=aic.get(two, np.nan),
                        half_life_one_level=half_life("one_level", done["one_level"][0]) if "one_level" in done else np.nan,
                        half_life_two_level=half_life(two, done[two][0]) if two in done else np.nan,
                        parameters=" ".join(f"{v:.6g}" for v in p))
            if args.bootstrap > 0:
                fitted = MODELS[chosen](t, *p)
                again = [half_life(chosen, fit(chosen, t, fitted + rng.choice(y - fitted, len(y)))[0]) for _ in range(args.bootstrap)]
                low, high = np.quantile(again, [0.5 - args.ci_level / 2, 0.5 + args.ci_level / 2])
            else:
                with warnings.catch_warnings(), np.errstate(all="ignore"):
                    warnings.simplefilter("ignore")
                    low, high = interval(chosen, p, cov, len(y), args.ci_level)
            line["half_life_ci_low"], line["half_life_ci_high"] = low, high
            rows.append(line)
            fits[(i, g)] = (chosen, p, t, y)
    order = ids + ["condition", "n_points", "n_timepoints", "model", "half_life", "half_life_ci_low", "half_life_ci_high", "r2", "auc",
                   "aic_one_level", "aic_two_level", "half_life_one_level", "half_life_two_level", "parameters"]
    results = pd.DataFrame(rows).reindex(columns=order)
    results.to_csv(out / "turnover_results.csv", index=False)
    wrote = ["turnover_results.csv"]
    fitted = results[results["model"].notna()]
    if fitted.empty:
        sys.exit(f"Error: no protein has values at {args.min_timepoints} or more time points, so nothing was fitted.")
    for g in groups:
        of = fitted[fitted["condition"] == g]
        finite = of["half_life"][np.isfinite(of["half_life"])]
        print(f"{g}: {len(of)} proteins fitted ({int((of['model'] != 'one_level').sum())} two-level by AIC), "
              f"median half-life {finite.median():.3g} {args.time_unit}")

    names = list(groups)
    if len(names) >= 2:
        a, b = (results[results["condition"] == g].reset_index(drop=True) for g in names[:2])
        compare = a[ids].copy()
        compare[f"half_life_{names[0]}"], compare[f"half_life_{names[1]}"] = a["half_life"], b["half_life"]
        with np.errstate(all="ignore"):
            compare["log2FC"] = np.log2(b["half_life"] / a["half_life"])
        compare[f"auc_{names[0]}"], compare[f"auc_{names[1]}"] = a["auc"], b["auc"]
        compare["delta_auc"] = b["auc"] - a["auc"]
        compare.to_csv(out / "turnover_comparison.csv", index=False)
        wrote.append("turnover_comparison.csv")
        both = np.isfinite(a["half_life"]) & np.isfinite(b["half_life"])
        if both.sum() >= 3:
            la, lb = np.log2(a["half_life"][both]), np.log2(b["half_life"][both])
            summary = {"condition_1": names[0], "condition_2": names[1], "n_proteins": int(both.sum()), "median_log2FC": float((lb - la).median()),
                       "paired_t_p_value": stats.ttest_rel(lb, la).pvalue,
                       "wilcoxon_signed_rank_p_value": stats.wilcoxon(lb, la).pvalue if (lb != la).any() else np.nan}
            pd.DataFrame([summary]).to_csv(out / "turnover_comparison_summary.csv", index=False)
            wrote.append("turnover_comparison_summary.csv")
            print(f"{names[1]} against {names[0]}: median log2 half-life change {summary['median_log2FC']:.3f} over {summary['n_proteins']} proteins, "
                  f"paired t-test p = {summary['paired_t_p_value']:.3g}")

    # Line plots: the measured points and the fitted curve of the kept model.
    wanted = listed(args.plot_proteins, [])
    label = table[ids[0]].astype(str)
    if wanted:
        picked = [i for w in wanted for i in table.index[(table[ids].astype(str) == w).any(axis=1)]]
        absent = [w for w in wanted if not (table[ids].astype(str) == w).any().any()]
        if absent:
            print(f"Not in the table, so not drawn: {', '.join(absent)}")
    else:
        picked = list(dict.fromkeys(i for i, _ in fits))[:args.top_n]
    picked = [i for i in dict.fromkeys(picked) if any((i, g) in fits for g in groups)][:24]
    if picked:
        cols = min(len(picked), 3)
        grid_rows = -(-len(picked) // cols)
        fig, axes = plt.subplots(grid_rows, cols, figsize=(4 * cols, 3.3 * grid_rows), squeeze=False)
        colours = plt.cm.tab10.colors
        for ax, i in zip(axes.flat, picked):
            for n, g in enumerate(groups):
                if (i, g) not in fits:
                    continue
                chosen, p, t, y = fits[(i, g)]
                grid = np.linspace(0, max(time_of.values()), 100)
                h = half_life(chosen, p)
                ax.scatter(t, 100 * y, s=16, color=colours[n % 10], zorder=3)
                ax.plot(grid, 100 * MODELS[chosen](grid, *p), color=colours[n % 10], lw=1.2, label=f"{g}: t1/2 {h:.3g}")
                curves += [{"id": label[i], "condition": g, "kind": "measured", "time": a, "percent_remaining": 100 * b} for a, b in zip(t, y)]
                curves += [{"id": label[i], "condition": g, "kind": "fitted", "time": a, "percent_remaining": 100 * b}
                           for a, b in zip(grid, MODELS[chosen](grid, *p))]
            ax.set_title(label[i], fontsize=9)
            ax.set_xlabel(f"Time ({args.time_unit})")
            ax.set_ylabel("Remaining (%)")
            ax.legend(fontsize=7, frameon=False)
        for ax in axes.flat[len(picked):]:
            ax.axis("off")
        fig.tight_layout()
        fig.savefig(out / "turnover_curves.png", dpi=200)
        plt.close(fig)
        pd.DataFrame(curves).to_csv(out / "turnover_curves.csv", index=False)
        wrote += ["turnover_curves.png", "turnover_curves.csv"]

    # Distribution of the half-lives, one outline per condition, on a log axis.
    finite = fitted[np.isfinite(fitted["half_life"]) & (fitted["half_life"] > 0)]
    if len(finite) >= 2 and finite["half_life"].nunique() > 1:
        fig, ax = plt.subplots(figsize=(5, 3.8))
        edges = np.geomspace(finite["half_life"].min(), finite["half_life"].max(), 31)
        for g in groups:
            ax.hist(finite["half_life"][finite["condition"] == g], bins=edges, histtype="step", lw=1.4, label=g)
        ax.set_xscale("log")
        ax.set_xlabel(f"Half-life ({args.time_unit})")
        ax.set_ylabel("Proteins")
        ax.legend(fontsize=8, frameon=False)
        fig.tight_layout()
        fig.savefig(out / "half_life_distribution.png", dpi=200)
        wrote.append("half_life_distribution.png")
    print(f"Wrote to {out}: {', '.join(wrote)}")


if __name__ == "__main__":
    main()
