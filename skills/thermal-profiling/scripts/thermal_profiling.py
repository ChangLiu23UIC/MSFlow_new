#!/usr/bin/env python3
"""Thermal proteome profiling: melting curves, melting points and their shift on treatment.

The soluble fraction of each protein across temperatures (relative to the lowest temperature) is fitted with
    f(T) = (1 - plateau) / (1 + exp(-(a / T - b))) + plateau
the curve of Savitski et al., Science 2014;346:1255784 and of the Bioconductor TPP package
(Franken et al., Nat. Protoc. 2015;10:1567). The melting point is the temperature at which f = 0.5:
    Tm = a / (b - ln((1 - plateau) / (0.5 - plateau) - 1))
Shifts (treated minus control, per replicate) get a p-value from a z-test on a robust spread of all
shifts, after binning the proteins by curve slope: left and right spreads are taken from the 15.87th,
50th and 84.13th percentiles, as in Cox & Mann, Nat. Biotechnol. 2008;26:1367 (significance B).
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
from scipy.optimize import curve_fit
from scipy.special import erfc
from statsmodels.stats.multitest import multipletests

START, LOWER, UPPER = (0.0, 550.0, 10.0), (0.0, 1e-5, 1e-5), (1.5, 15000.0, 250.0)     # plateau, a, b: the TPP package's values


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


def sigmoid(T, plateau, a, b):
    return (1 - plateau) / (1 + np.exp(-(a / T - b))) + plateau


def fit_curve(T, y):
    """plateau, a, b, Tm, steepest slope and R2 of one melting curve; NaN where it cannot be fitted."""
    ok = np.isfinite(y)
    nothing = dict(plateau=np.nan, a=np.nan, b=np.nan, tm=np.nan, slope=np.nan, r2=np.nan)
    if ok.sum() < 4:
        return nothing
    T, y = T[ok], y[ok]
    try:
        with warnings.catch_warnings(), np.errstate(all="ignore"):
            warnings.simplefilter("ignore")
            (plateau, a, b), _ = curve_fit(sigmoid, T, y, p0=START, bounds=(LOWER, UPPER), maxfev=2000)
    except (RuntimeError, ValueError):
        return nothing
    with np.errstate(all="ignore"):
        total = ((y - y.mean()) ** 2).sum()
        r2 = 1 - ((y - sigmoid(T, plateau, a, b)) ** 2).sum() / total if total > 0 else np.nan
        inside = (1 - plateau) / (0.5 - plateau) - 1
        tm = a / (b - np.log(inside)) if plateau < 0.5 and inside > 0 else np.nan
        grid = np.linspace(T.min(), T.max(), 400)
        s = 1 / (1 + np.exp(-(a / grid - b)))
        slope = float(np.min((1 - plateau) * s * (1 - s) * (-a / grid ** 2)))
    if not np.isfinite(tm) or tm <= 0:
        tm = np.nan
    return dict(plateau=plateau, a=a, b=b, tm=tm, slope=slope, r2=r2)


def z_test(shift, slope, bin_size, two_sided):
    """p-value of each shift against the spread of all shifts in its slope bin."""
    p = np.full(len(shift), np.nan)
    rows = np.flatnonzero(np.isfinite(shift) & np.isfinite(slope))
    rows = rows[np.argsort(slope[rows], kind="stable")]
    n_bins = max(len(rows) // bin_size, 1)                  # a short last bin joins the one before it
    edges = [k * bin_size for k in range(n_bins)] + [len(rows)]
    for start, end in zip(edges[:-1], edges[1:]):
        members = rows[start:end]
        x = shift[members]
        low, middle, high = np.percentile(x, [15.87, 50, 84.13])
        right = high - middle if high > middle else np.nan      # no spread on a side: no p-value there, not p = 0
        left = middle - low if middle > low else np.nan
        z = np.where(x >= middle, (x - middle) / right, (middle - x) / left)
        tail = 0.5 * erfc(z / np.sqrt(2))
        p[members] = np.minimum(2 * tail, 1) if two_sided else tail
    return p


def adjust(p):
    out = np.full(len(p), np.nan)
    ok = np.isfinite(p)
    if ok.any():
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out


def main():
    parser = argparse.ArgumentParser(description="Melting curve fits and melting point shifts (TPP)")
    parser.add_argument("--input", required=True, help="Matrix: identifier columns and one column per temperature of each curve")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--curve_dict", required=True, help='JSON: "<condition>_<replicate>" -> columns in temperature order')
    parser.add_argument("--temperatures", nargs="+", required=True, help="Temperatures, in the order of the columns")
    parser.add_argument("--control", default="vehicle", help="Condition name of the control curves")
    parser.add_argument("--treatment", default="treated", help="Condition name of the treated curves")
    parser.add_argument("--normalize_to_lowest", action="store_true", help="Divide each curve by its lowest-temperature column")
    parser.add_argument("--normalize", action="store_true", help="Scale the curves to a common median melting curve")
    parser.add_argument("--r2_threshold", type=float, default=0.8)
    parser.add_argument("--plateau_threshold", type=float, default=0.3)
    parser.add_argument("--slope_threshold", type=float, default=-0.06)
    parser.add_argument("--bin_size", type=int, default=300, help="Proteins per slope bin of the z-test")
    parser.add_argument("--two_sided", action="store_true", help="Double the tail probability of the z-test")
    parser.add_argument("--p_min_threshold", type=float, default=0.05, help="The smallest adjusted p over replicates must be at or below this")
    parser.add_argument("--p_max_threshold", type=float, default=0.1, help="The largest adjusted p over replicates must be at or below this")
    parser.add_argument("--id_columns", nargs="+", default=["Protein", "Gene"])
    parser.add_argument("--plot_proteins", nargs="+", default=None, help="Identifiers to draw; default the hits")
    parser.add_argument("--top_n", type=int, default=9, help="Melting curves drawn when plot_proteins is not given")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    try:
        temperatures = np.array([float(v) for item in args.temperatures for v in str(item).replace(",", " ").split()])
        curves = {name: listed(c if isinstance(c, list) else [c], table.columns) for name, c in json.loads(args.curve_dict).items()}
    except ValueError as e:
        sys.exit(f"Error: --temperatures must be numbers and --curve_dict JSON such as {{\"vehicle_1\": [\"v1_37\", \"v1_41\"]}} ({e}).")
    for name, columns in curves.items():
        missing = [c for c in columns if c not in table.columns]
        if missing:
            sys.exit(f"Error: column '{missing[0]}' of curve '{name}' is not in the table. It has: {', '.join(map(str, table.columns[:20]))}")
        if len(columns) != len(temperatures):
            sys.exit(f"Error: curve '{name}' has {len(columns)} columns but --temperatures has {len(temperatures)} values; they pair up one to one.")
    if len(temperatures) < 5:
        sys.exit(f"Error: {len(temperatures)} temperatures given; the three-parameter melting curve needs at least 5.")
    kinds = {}
    for name in curves:
        condition, _, replicate = name.rpartition("_")
        if condition not in (args.control, args.treatment):
            sys.exit(f"Error: curve '{name}' is neither '{args.control}_<replicate>' nor '{args.treatment}_<replicate>'. "
                     "Name the curves that way, or set --control and --treatment.")
        kinds.setdefault(replicate, {})[condition] = name
    replicates = [r for r, pair in kinds.items() if len(pair) == 2]
    if not replicates:
        sys.exit(f"Error: no replicate has both a '{args.control}' and a '{args.treatment}' curve. Curves given: {', '.join(curves)}")
    ids = [c for c in listed(args.id_columns, table.columns) if c in table.columns] or [table.columns[0]]
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    order = np.argsort(temperatures)
    T = temperatures[order]
    data = {name: table[columns].apply(pd.to_numeric, errors="coerce").values[:, order].astype(float) for name, columns in curves.items()}
    if args.normalize_to_lowest:
        with np.errstate(all="ignore"):
            data = {name: v / np.where(v[:, :1] > 0, v[:, :1], np.nan) for name, v in data.items()}
    if args.normalize:
        # One sigmoid is fitted to each curve's median fold changes; the best-fitting one is the reference, and
        # every curve is scaled, temperature by temperature, so that its medians fall on it.
        whole = np.all([np.isfinite(v).all(axis=1) for v in data.values()], axis=0)
        medians = {name: np.median(v[whole], axis=0) for name, v in data.items()}
        fits = {name: fit_curve(T, m) for name, m in medians.items()}
        best = max((n for n in fits if np.isfinite(fits[n]["r2"])), key=lambda n: fits[n]["r2"], default=None)
        if best is None:
            sys.exit(f"Error: --normalize found no fittable median curve ({int(whole.sum())} proteins have values at every temperature of every curve).")
        target = sigmoid(T, fits[best]["plateau"], fits[best]["a"], fits[best]["b"])
        with np.errstate(all="ignore"):
            data = {name: v * (target / medians[name]) for name, v in data.items()}
        print(f"Normalised on {int(whole.sum())} complete proteins to the median curve of {best} (R2 {fits[best]['r2']:.4f})")

    result = table[ids].copy()
    fitted = {}
    for name, values in data.items():
        fitted[name] = pd.DataFrame([fit_curve(T, row) for row in values])
        for column in ("tm", "r2", "plateau", "slope"):
            result[f"{column}_{name}"] = fitted[name][column].values
        print(f"{name}: {int(fitted[name]['tm'].notna().sum())} of {len(table)} proteins have a melting point")

    passing = np.ones(len(table), dtype=bool)
    shifts, adjusted = [], []
    for r in replicates:
        c, t = fitted[kinds[r][args.control]], fitted[kinds[r][args.treatment]]
        shift = (t["tm"] - c["tm"]).values
        good = ((c["r2"] > args.r2_threshold) & (t["r2"] > args.r2_threshold) & (c["plateau"] < args.plateau_threshold)).values
        steepest = np.minimum(c["slope"], t["slope"]).values
        p = z_test(np.where(good, shift, np.nan), steepest, args.bin_size, args.two_sided)
        result[f"delta_tm_{r}"], result[f"p_value_{r}"], result[f"adj_p_value_{r}"] = shift, p, adjust(p)
        passing &= good & (c["slope"] < args.slope_threshold).values & (t["slope"] < args.slope_threshold).values
        shifts.append(shift)
        adjusted.append(result[f"adj_p_value_{r}"].values)
    shifts, adjusted = np.array(shifts), np.array(adjusted)
    with warnings.catch_warnings(), np.errstate(all="ignore"):
        warnings.simplefilter("ignore")
        result["mean_delta_tm"] = np.nanmean(shifts, axis=0)
        same_sign = np.all(shifts > 0, axis=0) | np.all(shifts < 0, axis=0)
        smallest, largest = np.nanmin(adjusted, axis=0), np.max(adjusted, axis=0)
    controls = [kinds[r][args.control] for r in replicates]
    if len(controls) >= 2:       # the shift must be larger than the difference between two controls
        between = np.abs(fitted[controls[0]]["tm"] - fitted[controls[1]]["tm"]).values
        result["control_difference"] = between
        passing &= np.min(np.abs(shifts), axis=0) > between
    result["passes_filters"] = passing
    result["significant"] = passing & same_sign & (smallest <= args.p_min_threshold) & (largest <= args.p_max_threshold)
    result.to_csv(out / "thermal_profiling_results.csv", index=False)
    wrote = ["thermal_profiling_results.csv"]
    hits = result.index[result["significant"]]
    print(f"{int(passing.sum())} proteins pass the curve filters (R2 > {args.r2_threshold:g}, control plateau < {args.plateau_threshold:g}, "
          f"slope < {args.slope_threshold:g}); {len(hits)} are hits (same direction in {len(replicates)} replicate(s), "
          f"adjusted p <= {args.p_min_threshold:g} in one and <= {args.p_max_threshold:g} in all)")

    label = table[ids[0]].astype(str)
    if len(replicates) >= 2:
        a, b = replicates[:2]
        fig, ax = plt.subplots(figsize=(5, 5))
        ax.scatter(result[f"delta_tm_{a}"], result[f"delta_tm_{b}"], s=8, color="#9a9a9a", linewidths=0)
        ax.scatter(result.loc[hits, f"delta_tm_{a}"], result.loc[hits, f"delta_tm_{b}"], s=22, color="#c03030", zorder=3)
        for i in hits[:25]:
            ax.annotate(label[i], (result.at[i, f"delta_tm_{a}"], result.at[i, f"delta_tm_{b}"]), fontsize=7, xytext=(3, 3), textcoords="offset points")
        ax.axhline(0, color="black", lw=0.5)
        ax.axvline(0, color="black", lw=0.5)
        ax.set_xlabel(f"Melting point shift, replicate {a} (°C)")
        ax.set_ylabel(f"Melting point shift, replicate {b} (°C)")
        fig.tight_layout()
        fig.savefig(out / "tm_shift_scatter.png", dpi=200)
        plt.close(fig)
        result[ids + [f"delta_tm_{a}", f"delta_tm_{b}", "significant"]].to_csv(out / "tm_shift_scatter.csv", index=False)
        wrote += ["tm_shift_scatter.png", "tm_shift_scatter.csv"]

    wanted = listed(args.plot_proteins, [])
    if wanted:
        picked = [i for w in wanted for i in table.index[(table[ids].astype(str) == w).any(axis=1)]]
        absent = [w for w in wanted if not (table[ids].astype(str) == w).any().any()]
        if absent:
            print(f"Not in the table, so not drawn: {', '.join(absent)}")
    else:
        picked = list(result.loc[hits, "mean_delta_tm"].abs().sort_values(ascending=False).index[:args.top_n])
    picked = list(dict.fromkeys(picked))[:24]
    if picked:
        cols = min(len(picked), 3)
        rows = -(-len(picked) // cols)
        fig, axes = plt.subplots(rows, cols, figsize=(4 * cols, 3.3 * rows), squeeze=False)
        grid = np.linspace(T.min(), T.max(), 200)
        points = []
        for ax, i in zip(axes.flat, picked):
            for n, r in enumerate(replicates):
                for condition, colour in ((args.control, "#4878a8"), (args.treatment, "#c03030")):
                    name = kinds[r][condition]
                    f = fitted[name].iloc[i]
                    ax.scatter(T, data[name][i], s=14, color=colour, marker="os^v"[n % 4], zorder=3)
                    if np.isfinite(f["a"]):
                        ax.plot(grid, sigmoid(grid, f["plateau"], f["a"], f["b"]), color=colour, lw=1.1, ls=["-", "--", ":", "-."][n % 4],
                                label=f"{name}: Tm {f['tm']:.1f}")
                    points += [{"id": label[i], "curve": name, "temperature": x, "fraction": y} for x, y in zip(T, data[name][i])]
            ax.axhline(0.5, color="black", lw=0.4, ls=":")
            ax.set_title(label[i], fontsize=9)
            ax.set_xlabel("Temperature (°C)")
            ax.set_ylabel("Soluble fraction")
            ax.legend(fontsize=6, frameon=False)
        for ax in axes.flat[len(picked):]:
            ax.axis("off")
        fig.tight_layout()
        fig.savefig(out / "melting_curves.png", dpi=200)
        pd.DataFrame(points).to_csv(out / "melting_curves.csv", index=False)
        wrote += ["melting_curves.png", "melting_curves.csv"]
    else:
        print("No hits and no --plot_proteins, so no melting curves were drawn.")
    print(f"Wrote to {out}: {', '.join(wrote)}")


if __name__ == "__main__":
    main()
