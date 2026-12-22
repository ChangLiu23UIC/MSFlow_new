#!/usr/bin/env python3
"""Absolute amounts from labelled standards, calibration curves, subunit stoichiometry, iBAQ shares.

standards mode
  amount = (light / heavy) x spiked amount of the heavy standard (AQUA; Gerber et al., PNAS 2003), or
  amount = back-calculation from a calibration curve fitted by (weighted) least squares.
  LOD = 3.3 s / slope and LLOQ = 10 s / slope with s the residual standard deviation of the standards
  about the line (ICH Q2(R1), section 6.3 and 7.3), or LLOQ = the lowest standard level whose
  back-calculated concentration is within a tolerance of nominal (FDA bioanalytical guidance, 20%).
ibaq mode
  molar share = iBAQ / sum(iBAQ); mass share = iBAQ x MW / sum(iBAQ x MW)
  (iBAQ: Schwanhausser et al., Nature 2011).
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm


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


def fit_curve(x, y, weighting, log_log):
    """Least-squares line through the standards. Returns slope, intercept, r2 and the residual SD."""
    if log_log:
        x, y = np.log10(x), np.log10(y)
    weights = {"none": np.ones_like(x), "1/x": 1 / x, "1/x2": 1 / x ** 2}[weighting] if not log_log else np.ones_like(x)
    model = sm.WLS(y, sm.add_constant(x), weights=weights).fit()
    intercept, slope = model.params
    residuals = y - (intercept + slope * x)
    return slope, intercept, model.rsquared, float(np.sqrt((residuals ** 2).sum() / max(len(x) - 2, 1)))


def back(response, slope, intercept, log_log):
    response = np.asarray(response, dtype=float)
    if log_log:
        with np.errstate(all="ignore"):
            return 10 ** ((np.log10(np.where(response > 0, response, np.nan)) - intercept) / slope)
    return (response - intercept) / slope


def calibrate(args, out):
    """One curve per analyte (or one for all). Returns {analyte or None: curve} and the files written."""
    cal = read_table(args.input_calibration)
    print(f"Read {Path(args.input_calibration).name}: {len(cal)} calibration rows")
    need(cal, [args.concentration_column], "the known amount of each standard", "the calibration table")
    if args.response_column in cal.columns:
        cal["_y"] = pd.to_numeric(cal[args.response_column], errors="coerce")
    elif args.light_column in cal.columns and args.heavy_column in cal.columns:
        cal["_y"] = pd.to_numeric(cal[args.light_column], errors="coerce") / pd.to_numeric(cal[args.heavy_column], errors="coerce")
    else:
        need(cal, [args.response_column], "the measured response of each standard", "the calibration table")
    cal["_x"] = pd.to_numeric(cal[args.concentration_column], errors="coerce")
    cal = cal[np.isfinite(cal["_x"]) & np.isfinite(cal["_y"])]
    if args.weighting != "none" or args.log_log:
        blanks = int((cal["_x"] <= 0).sum()) + int(((cal["_y"] <= 0) & args.log_log).sum())
        cal = cal[(cal["_x"] > 0) & ((cal["_y"] > 0) | (not args.log_log))]
        if blanks:
            print(f"Left out {blanks} standards at zero: a 1/x weight or a logarithm is not defined there")
    analyte = args.analyte_column if args.analyte_column in cal.columns else None
    curves, lines, points = {}, [], []
    for name, group in (cal.groupby(analyte, sort=False) if analyte else [(None, cal)]):
        x, y = group["_x"].values, group["_y"].values
        if len(np.unique(x)) < 3:
            sys.exit(f"Error: the calibration curve{f' of {name}' if analyte else ''} has {len(np.unique(x))} concentration levels; at least 3 are needed.")
        slope, intercept, r2, sd = fit_curve(x, y, args.weighting, args.log_log)
        found = back(y, slope, intercept, args.log_log)
        accuracy = 100 * found / x
        lod = lloq = np.nan
        if args.lloq_method == "sd_slope" and not args.log_log:
            lod, lloq = 3.3 * sd / abs(slope), 10 * sd / abs(slope)
        else:       # lowest level from which every level up is within the tolerance
            level = pd.Series(accuracy).groupby(x).mean()
            good = (level - 100).abs() <= args.accuracy_tolerance
            passing = [c for c in level.index if good[level.index >= c].all()]
            lloq = min(passing) if passing else np.nan
        if args.lloq is not None:
            lloq = args.lloq
        curves[name] = {"slope": slope, "intercept": intercept, "lloq": lloq}
        lines.append({"analyte": name if analyte else "all", "n_standards": len(x), "slope": slope, "intercept": intercept, "r2": r2,
                      "residual_sd": sd, "weighting": "log-log" if args.log_log else args.weighting, "LOD": lod, "LLOQ": lloq})
        points.append(pd.DataFrame({"analyte": name if analyte else "all", "concentration": x, "response": y,
                                    "back_calculated": found, "accuracy_percent": accuracy}))
    pd.DataFrame(lines).to_csv(out / "calibration_curve.csv", index=False)
    points = pd.concat(points, ignore_index=True)
    points.to_csv(out / "calibration_points.csv", index=False)

    shown = lines[:12]
    cols = min(len(shown), 4)
    rows = -(-len(shown) // cols)
    fig, axes = plt.subplots(rows, cols, figsize=(3.6 * cols, 3.3 * rows), squeeze=False)
    for ax, line in zip(axes.flat, shown):
        p = points[points["analyte"] == line["analyte"]]
        ax.scatter(p["concentration"], p["response"], s=18, color="#4878a8", zorder=3)
        grid = np.geomspace(p["concentration"].min(), p["concentration"].max(), 100) if args.log_log else np.linspace(0, p["concentration"].max(), 100)
        ax.plot(grid, 10 ** (line["intercept"] + line["slope"] * np.log10(grid)) if args.log_log else line["intercept"] + line["slope"] * grid, color="black", lw=1)
        if np.isfinite(line["LLOQ"]):
            ax.axvline(line["LLOQ"], color="#c06030", ls="--", lw=1, label=f"LLOQ {line['LLOQ']:.3g}")
            ax.legend(fontsize=7, frameon=False)
        if args.log_log:
            ax.set_xscale("log")
            ax.set_yscale("log")
        ax.set_title(f"{line['analyte']}  R² = {line['r2']:.4f}", fontsize=9)
        ax.set_xlabel(f"Amount ({args.unit})")
        ax.set_ylabel("Response")
    for ax in axes.flat[len(shown):]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(out / "calibration_curve.png", dpi=200)
    print(f"Fitted {len(lines)} calibration curve(s), weighting {lines[0]['weighting']}; R2 from {min(l['r2'] for l in lines):.4f} to {max(l['r2'] for l in lines):.4f}")
    return curves, ["calibration_curve.csv", "calibration_points.csv", "calibration_curve.png"]


def stoichiometry(matrix, reference, out, wrote):
    """Each protein's amount over the reference protein's, per sample."""
    if reference == "min":
        reference = matrix.mean(axis=1).idxmin()
    if reference not in matrix.index:
        sys.exit(f"Error: the stoichiometry reference '{reference}' is not among the proteins: {', '.join(map(str, matrix.index[:15]))}")
    ratio = matrix.div(matrix.loc[reference], axis=1)
    result = ratio.copy()
    result["mean"], result["sd"] = ratio.mean(axis=1), ratio.std(axis=1)
    result["nearest_integer"] = result["mean"].round()
    result.reset_index().to_csv(out / "stoichiometry.csv", index=False)
    wrote.append("stoichiometry.csv")
    print(f"Stoichiometry relative to {reference}: " + " : ".join(f"{k} {v:.2f}" for k, v in result["mean"].items()))


def standards(table, args, out):
    wrote = []
    lights, heavies = listed(args.light_samples, table.columns), listed(args.heavy_samples, table.columns)
    if lights or heavies:          # wide table: a light and a heavy column per sample, in the same order
        if len(lights) != len(heavies) or not lights:
            sys.exit(f"Error: --light_samples has {len(lights)} columns and --heavy_samples {len(heavies)}; they pair up one to one.")
        need(table, lights + heavies + [args.peptide_column], "named on the command line")
        keep = [c for c in (args.peptide_column, args.protein_column, args.spike_column) if c in table.columns]
        table = pd.concat([table[keep].assign(**{args.sample_column: light, args.light_column: table[light], args.heavy_column: table[heavy]})
                           for light, heavy in zip(lights, heavies)], ignore_index=True)
    need(table, [args.peptide_column, args.sample_column], "one row per peptide and sample")
    result = table[[c for c in (args.protein_column, args.peptide_column, args.sample_column) if c in table.columns]].copy()
    has_heavy = args.heavy_column in table.columns
    if args.ratio_column:
        need(table, [args.ratio_column], "the light to heavy ratio")
        result["ratio"] = pd.to_numeric(table[args.ratio_column], errors="coerce")
    elif has_heavy or not args.input_calibration:
        need(table, [args.light_column, args.heavy_column], "the peak areas of the sample peptide and of its labelled standard")
        result["light"] = pd.to_numeric(table[args.light_column], errors="coerce")
        result["heavy"] = pd.to_numeric(table[args.heavy_column], errors="coerce")
        result["ratio"] = result["light"] / result["heavy"].where(result["heavy"] > 0)
    else:
        need(table, [args.light_column], "the peak area of the sample peptide")
        result["light"] = pd.to_numeric(table[args.light_column], errors="coerce")
    response = result["ratio"] if "ratio" in result else result["light"]

    lloq = pd.Series(np.nan, index=result.index)
    if args.input_calibration:
        curves, files = calibrate(args, out)
        wrote += files
        amount = pd.Series(np.nan, index=result.index)
        for name, curve in curves.items():
            rows = result.index if name is None else result.index[result[args.peptide_column] == name]
            amount[rows] = back(response[rows], curve["slope"], curve["intercept"], args.log_log)
            lloq[rows] = curve["lloq"]
        missing = sorted(set(result[args.peptide_column]) - set(curves)) if None not in curves else []
        if missing:
            print(f"No calibration curve for {len(missing)} peptide(s), left without an amount: {', '.join(map(str, missing[:8]))}")
    else:
        if args.spike_column:
            need(table, [args.spike_column], "the spiked amount of each standard")
            spike = pd.to_numeric(table[args.spike_column], errors="coerce")
        elif args.spike_amount is not None:
            spike = args.spike_amount
        else:
            sys.exit("Error: give the spiked amount of the heavy standard (--spike_amount or --spike_column), or a calibration table (--input_calibration).")
        amount = response * spike
    below = amount < lloq
    unit = args.unit
    if args.sample_amount:
        try:
            per = json.loads(args.sample_amount)
        except ValueError:
            sys.exit(f"Error: --sample_amount is neither a number nor JSON like {{\"s1\": 0.05}}: {args.sample_amount}")
        if isinstance(per, dict):
            unknown = sorted(set(map(str, result[args.sample_column])) - set(per))
            if unknown:
                sys.exit(f"Error: --sample_amount has no entry for sample '{unknown[0]}'. It has: {', '.join(list(per)[:10])}")
            per = result[args.sample_column].astype(str).map(per).astype(float)
        amount = amount / per
        unit = f"{args.unit}/{args.sample_amount_unit}"
    if args.lloq is not None:       # a limit given by hand is in the unit of the reported amount
        below = amount < args.lloq
        lloq[:] = args.lloq
    result["amount"], result["unit"], result["LLOQ"], result["below_lloq"] = amount, unit, lloq, below
    if args.below_lloq == "blank":
        result.loc[below, "amount"] = np.nan
    result.to_csv(out / "absolute_amounts.csv", index=False)
    wrote.append("absolute_amounts.csv")
    print(f"{int(result['amount'].notna().sum())} amounts in {unit}; {int(below.sum())} below the LLOQ"
          + (" (left empty)" if args.below_lloq == "blank" else " (flagged)"))

    by = args.protein_column if args.protein_column in result.columns else args.peptide_column
    matrix = result.pivot_table(index=by, columns=args.sample_column, values="amount", aggfunc="mean", sort=False)
    matrix.reset_index().to_csv(out / "protein_amounts.csv", index=False)
    wrote.append("protein_amounts.csv")
    if args.stoichiometry_reference:
        stoichiometry(matrix, args.stoichiometry_reference, out, wrote)
    return wrote


def ibaq(table, args, out):
    wrote = []
    samples = listed(args.sample_columns, table.columns)
    if not samples:
        sys.exit("Error: --mode ibaq needs the iBAQ columns, --sample_columns.")
    need(table, samples + [args.protein_column], "named on the command line")
    values = table[samples].apply(pd.to_numeric, errors="coerce").fillna(0).set_axis(table[args.protein_column])
    (100 * values / values.sum()).reset_index().to_csv(out / "molar_share.csv", index=False)
    wrote.append("molar_share.csv")
    if args.mw_column in table.columns:
        mass = values.mul(pd.to_numeric(table[args.mw_column], errors="coerce").values, axis=0)
        share = 100 * mass / mass.sum()
        share.reset_index().to_csv(out / "mass_share.csv", index=False)
        wrote.append("mass_share.csv")
        top = share.mean(axis=1).sort_values(ascending=False).head(3)
        print("Largest shares of total protein mass: " + ", ".join(f"{k} {v:.2f}%" for k, v in top.items()))
    else:
        print(f"No column '{args.mw_column}' with molecular weights, so only the molar share (percent of summed iBAQ) was written.")
    if args.stoichiometry_reference:
        stoichiometry(values.where(values > 0), args.stoichiometry_reference, out, wrote)
    return wrote


def main():
    parser = argparse.ArgumentParser(description="Absolute quantification with labelled standards or a calibration curve; iBAQ shares")
    parser.add_argument("--input", required=True, help="Sample table")
    parser.add_argument("--input_calibration", default="", help="Table of calibration standards")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--mode", default="standards", choices=["standards", "ibaq"])
    parser.add_argument("--peptide_column", default="Peptide")
    parser.add_argument("--protein_column", default="Protein")
    parser.add_argument("--sample_column", default="Sample", help="Long table: the sample of each row")
    parser.add_argument("--light_column", default="Light Area")
    parser.add_argument("--heavy_column", default="Heavy Area")
    parser.add_argument("--ratio_column", default="", help="Light to heavy ratio, if already computed")
    parser.add_argument("--light_samples", nargs="+", default=None, help="Wide table: light area column of each sample")
    parser.add_argument("--heavy_samples", nargs="+", default=None, help="Wide table: heavy area column of each sample, same order")
    parser.add_argument("--spike_amount", type=float, default=None, help="Amount of heavy standard spiked into every sample")
    parser.add_argument("--spike_column", default="", help="Column with the spiked amount, when it differs by peptide")
    parser.add_argument("--unit", default="fmol")
    parser.add_argument("--sample_amount", default="", help="Protein amount per sample: a number, or JSON by sample")
    parser.add_argument("--sample_amount_unit", default="mg")
    parser.add_argument("--concentration_column", default="Concentration")
    parser.add_argument("--response_column", default="Response")
    parser.add_argument("--analyte_column", default="Peptide", help="Calibration table: one curve per value of this column")
    parser.add_argument("--weighting", default="none", choices=["none", "1/x", "1/x2"])
    parser.add_argument("--log_log", action="store_true", help="Fit log10 response on log10 amount")
    parser.add_argument("--lloq_method", default="sd_slope", choices=["sd_slope", "lowest_standard"])
    parser.add_argument("--accuracy_tolerance", type=float, default=20.0, help="Percent, for lowest_standard")
    parser.add_argument("--lloq", type=float, default=None, help="A fixed LLOQ in the unit of the reported amount")
    parser.add_argument("--below_lloq", default="flag", choices=["flag", "blank"])
    parser.add_argument("--stoichiometry_reference", default="", help="Protein set to 1, or 'min'")
    parser.add_argument("--sample_columns", nargs="+", default=None, help="ibaq mode: iBAQ columns")
    parser.add_argument("--mw_column", default="Mol. weight [kDa]")
    args = parser.parse_args()

    table = read_table(args.input)
    print(f"Read {Path(args.input).name}: {len(table)} rows, {len(table.columns)} columns")
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    wrote = (ibaq if args.mode == "ibaq" else standards)(table, args, out)
    print(f"Wrote to {out}: {', '.join(wrote)}")


if __name__ == "__main__":
    main()
