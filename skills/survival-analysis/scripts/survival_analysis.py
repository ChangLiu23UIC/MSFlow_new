#!/usr/bin/env python3
"""Survival analysis of protein abundance: Cox regression, Kaplan-Meier curves, log-rank test.

Cox proportional hazards models are fitted with statsmodels PHReg (Wald test). The
Kaplan-Meier estimate, the log-rank test and the optimal cutpoint are written here:
  Kaplan & Meier, J Am Stat Assoc 1958, 53:457 (product-limit estimate, Greenwood variance);
  Mantel, Cancer Chemother Rep 1966, 50:163 (log-rank test; k groups as in R's survdiff);
  Lausen & Schumacher, Biometrics 1992, 48:73 (maximally selected rank statistic);
  Altman, Lausen, Sauerbrei & Schumacher, J Natl Cancer Inst 1994, 86:829 (the corrected
  p-value for a cutpoint chosen to give the smallest p, after Miller & Siegmund 1982).
"""

import argparse
import re
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests

COLOURS = ["#2a6fbb", "#c8443c", "#6b6b6b"]


def read_table(path):
    path = Path(path)
    if not path.is_file():
        sys.exit(f"Error: no such table: {path}")
    if path.suffix.lower() in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def words(values):
    """One list from values given apart or joined by commas."""
    return [v.strip() for item in values or [] for v in str(item).split(",") if v.strip()]


def kaplan_meier(time, event):
    """Product-limit estimate at each distinct time: at risk, events, censored, survival,
    Greenwood standard error and a 95% interval on the log-log scale."""
    time, event = np.asarray(time, float), np.asarray(event, bool)
    rows, survival, greenwood = [], 1.0, 0.0
    for t in np.unique(time):
        at_risk = int((time >= t).sum())
        died = int(((time == t) & event).sum())
        if died:
            survival *= 1 - died / at_risk
            greenwood += died / (at_risk * (at_risk - died)) if at_risk > died else np.inf
        se = survival * np.sqrt(greenwood) if np.isfinite(greenwood) else np.nan
        low = high = np.nan
        if 0 < survival < 1 and np.isfinite(greenwood):
            spread = 1.96 * np.sqrt(greenwood) / abs(np.log(survival))
            low, high = survival ** np.exp(spread), survival ** np.exp(-spread)
        rows.append((t, at_risk, died, int(((time == t) & ~event).sum()), survival, se, low, high))
    return pd.DataFrame(rows, columns=["time", "at_risk", "events", "censored", "survival", "se", "ci_low", "ci_high"])


def median_survival(curve):
    reached = curve[curve["survival"] <= 0.5]
    return float(reached["time"].iloc[0]) if len(reached) else np.nan


def logrank(time, event, group):
    """Log-rank test of two or more groups. Returns (chi-square, degrees of freedom, p)."""
    time, event, group = np.asarray(time, float), np.asarray(event, bool), np.asarray(group)
    names = pd.unique(group)
    k = len(names)
    if k < 2:
        return np.nan, 0, np.nan
    observed, expected, variance = np.zeros(k), np.zeros(k), np.zeros((k, k))
    for t in np.unique(time[event]):
        risk = time >= t
        n, d = risk.sum(), ((time == t) & event).sum()
        share = np.array([(risk & (group == g)).sum() for g in names]) / n
        observed += [((time == t) & event & (group == g)).sum() for g in names]
        expected += d * share
        if n > 1:      # hypergeometric variance of the number of events in each group
            variance += d * (n - d) / (n - 1) * (np.diag(share) - np.outer(share, share))
    diff = (observed - expected)[:-1]
    try:
        chi2 = float(diff @ np.linalg.solve(variance[:-1, :-1], diff))
    except np.linalg.LinAlgError:
        return np.nan, k - 1, np.nan
    return chi2, k - 1, float(stats.chi2.sf(chi2, k - 1))


def logrank_many(time, event, high):
    """Two-group log-rank chi-square for many splits at once. `high` is samples x splits, true for the upper group."""
    times = np.unique(time[event])
    risk = (time[None, :] >= times[:, None]).astype(float)                    # event times x samples
    died = ((time[None, :] == times[:, None]) & event[None, :]).astype(float)
    n, d = risk.sum(axis=1)[:, None], died.sum(axis=1)[:, None]
    share = (risk @ high) / n
    spread = np.where(n > 1, d * (n - d) / np.maximum(n - 1, 1), 0.0) * share * (1 - share)
    with np.errstate(divide="ignore", invalid="ignore"):
        return ((died @ high - d * share).sum(axis=0)) ** 2 / spread.sum(axis=0)


def corrected_p(p_min, trimmed):
    """p-value of the best of all cutpoints between the `trimmed` and 1 - `trimmed` quantiles (Altman et al. 1994)."""
    if not np.isfinite(p_min) or p_min <= 0:
        return p_min
    z = stats.norm.isf(p_min / 2)
    if z <= 1:          # the approximation holds for small p only; a large p stays not significant
        return 1.0
    density = stats.norm.pdf(z)
    return float(min(1.0, density * (z - 1 / z) * np.log((1 - trimmed) ** 2 / trimmed ** 2) + 4 * density / z))


def split(values, time, event, how, min_fraction):
    """Put samples into groups by abundance. Returns (labels, cutpoints, chi2, p at the cutpoint, p to report)."""
    values = np.asarray(values, float)
    if how == "tertiles":
        low, high = np.quantile(values, [1 / 3, 2 / 3])
        labels = np.where(values <= low, "low", np.where(values > high, "high", "mid"))
        cuts = [low, high]
    elif how == "optimal":
        ordered = np.unique(values)
        candidates = (ordered[:-1] + ordered[1:]) / 2
        upper = values[:, None] > candidates[None, :]
        smallest = max(1, int(np.ceil(min_fraction * len(values))))
        allowed = (upper.sum(axis=0) >= smallest) & ((~upper).sum(axis=0) >= smallest)
        if not allowed.any():
            return None, [], np.nan, np.nan, np.nan
        chi2 = np.where(allowed, np.nan_to_num(logrank_many(time, event, upper.astype(float)), nan=-1.0), -1.0)
        cuts = [float(candidates[int(np.argmax(chi2))])]
        labels = np.where(values > cuts[0], "high", "low")
    else:
        cuts = [float(np.median(values))]
        labels = np.where(values > cuts[0], "high", "low")
    if len(set(labels)) < 2:
        return None, cuts, np.nan, np.nan, np.nan
    chi2, _, p = logrank(time, event, labels)
    return labels, cuts, chi2, p, corrected_p(p, min_fraction) if how == "optimal" else p


def cox(time, event, exog, ties):
    """Cox model. Returns a table of terms with coefficient, standard error, z, Wald p, hazard ratio and its 95% interval."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fitted = PHReg(time, exog, status=event.astype(int), ties=ties).fit()
    coef, se = np.asarray(fitted.params), np.asarray(fitted.bse)
    return pd.DataFrame({"term": list(exog.columns), "log_HR": coef, "SE": se, "z": coef / se, "p_value": np.asarray(fitted.pvalues),
                         "HR": np.exp(coef), "HR_CI_low": np.exp(coef - 1.96 * se), "HR_CI_high": np.exp(coef + 1.96 * se)})


def draw(curves, title, note, time_label, path):
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    for colour, (label, curve) in zip(COLOURS, curves.items()):
        ax.step(np.r_[0, curve["time"]], np.r_[1, curve["survival"]], where="post", color=colour, lw=1.8,
                label=f"{label} (n={int(curve['at_risk'].iloc[0])}, events={int(curve['events'].sum())})")
        marks = curve[curve["censored"] > 0]
        ax.plot(marks["time"], marks["survival"], "|", color=colour, ms=7, mew=1.2)
    ax.set_ylim(0, 1.03)
    ax.set_xlim(left=0)
    ax.set_xlabel(time_label)
    ax.set_ylabel("Survival probability")
    ax.set_title(f"{title}\n{note}", fontsize=10)      # the p-value goes in the title: anywhere in the axes it can sit on a curve
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Cox regression, Kaplan-Meier curves and log-rank tests for protein abundance")
    parser.add_argument("--input", required=True, help="Abundance matrix: identifier columns and one numeric column per sample")
    parser.add_argument("--input_clinical", required=True, help="Clinical table: one row per sample with time, event and covariates")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--id_columns", default="Protein Gene", help="Identifier columns of the matrix, space-separated; those that exist are used")
    parser.add_argument("--sample_column", default="Sample", help="Clinical column holding the matrix's sample column names")
    parser.add_argument("--time_column", default="Time")
    parser.add_argument("--event_column", default="Event", help="1 (or --event_value) when the event happened, 0 when censored")
    parser.add_argument("--event_value", default=None, help="The value of the event column that means the event happened, e.g. Dead")
    parser.add_argument("--covariates", nargs="+", default=None, help="Clinical columns to adjust for (multivariable Cox); text columns become indicator variables")
    parser.add_argument("--proteins", nargs="+", default=None, help="Proteins (by any identifier column) to draw Kaplan-Meier curves for")
    parser.add_argument("--signature", nargs="+", default=None, help="Proteins whose median per sample is a signature score, analysed like a protein")
    parser.add_argument("--signature_name", default="signature")
    parser.add_argument("--stratify", default="median", choices=["median", "tertiles", "optimal"], help="How samples are split into groups for Kaplan-Meier and log-rank")
    parser.add_argument("--min_group_fraction", type=float, default=0.1, help="optimal: smallest share of samples allowed in a group")
    parser.add_argument("--standardize", action="store_true", help="Scale each protein to mean 0, SD 1, so the hazard ratio is per standard deviation")
    parser.add_argument("--ties", default="efron", choices=["efron", "breslow"])
    parser.add_argument("--min_events", type=int, default=5, help="Skip a protein with fewer events among its measured samples")
    parser.add_argument("--plot_top", type=int, default=3, help="With no --proteins: draw the proteins with the smallest Cox p-values")
    parser.add_argument("--padj_threshold", type=float, default=0.05)
    parser.add_argument("--time_label", default="Time")
    args = parser.parse_args()

    if not 0 < args.min_group_fraction < 0.5:
        sys.exit(f"Error: --min_group_fraction must be between 0 and 0.5, got {args.min_group_fraction}")
    matrix, clinical = read_table(args.input), read_table(args.input_clinical)
    matrix.columns = [str(c) for c in matrix.columns]
    clinical.columns = [str(c) for c in clinical.columns]
    covariates = words(args.covariates)
    for column in (args.sample_column, args.time_column, args.event_column, *covariates):
        if column not in clinical.columns:
            sys.exit(f"Error: the clinical table has no column '{column}'. It has: {', '.join(clinical.columns[:15])}")
    clinical[args.sample_column] = clinical[args.sample_column].astype(str)
    if clinical[args.sample_column].duplicated().any():
        sys.exit(f"Error: '{args.sample_column}' has repeated samples in the clinical table, e.g. {clinical[args.sample_column][clinical[args.sample_column].duplicated()].iloc[0]}")

    ids = [c for c in args.id_columns.split() if c in matrix.columns] or [matrix.columns[0]]
    samples = [s for s in clinical[args.sample_column] if s in matrix.columns and s not in ids]
    if len(samples) < 3:
        sys.exit(f"Error: only {len(samples)} of the clinical table's samples are columns of the matrix. "
                 f"Clinical samples: {', '.join(clinical[args.sample_column][:6])}; matrix columns: {', '.join(matrix.columns[:8])}")
    clinical = clinical.set_index(args.sample_column).loc[samples]

    raw = clinical[args.event_column]
    if args.event_value is not None:
        event = (raw.astype(str).str.strip().str.lower() == args.event_value.strip().lower()).astype(float).where(raw.notna())
        if not (event == 1).any():
            sys.exit(f"Error: no row of '{args.event_column}' equals '{args.event_value}'. Its values: {', '.join(map(str, raw.dropna().unique()[:8]))}")
    else:
        event = pd.to_numeric(raw, errors="coerce").astype(float)
        if event.isna().sum() > raw.isna().sum() or not set(event.dropna().unique()) <= {0, 1}:
            sys.exit(f"Error: '{args.event_column}' must be 1 (event) or 0 (censored), or give --event_value. Its values: {', '.join(map(str, raw.dropna().unique()[:8]))}")
    time = pd.to_numeric(clinical[args.time_column], errors="coerce")
    if time.isna().sum() > clinical[args.time_column].isna().sum():
        sys.exit(f"Error: '{args.time_column}' has values that are not numbers, e.g. {clinical[args.time_column][time.isna() & clinical[args.time_column].notna()].iloc[0]}")

    adjust = pd.DataFrame(index=samples)
    for column in covariates:
        numbers = pd.to_numeric(clinical[column], errors="coerce")
        if numbers.isna().sum() == clinical[column].isna().sum():
            adjust[column] = numbers
        else:
            dummies = pd.get_dummies(clinical[column].astype(str).where(clinical[column].notna()), prefix=column, drop_first=True, dtype=float)
            for name in dummies.columns:
                adjust[name] = dummies[name].where(clinical[column].notna())
    keep = time.notna() & event.notna() & (time >= 0) & adjust.notna().all(axis=1)
    samples = [s for s, k in zip(samples, keep) if k]
    time, event, adjust = time[keep].to_numpy(float), event[keep].to_numpy(bool), adjust[keep]
    adjust = adjust.loc[:, adjust.nunique() > 1]
    print(f"Read {len(matrix)} proteins and {len(clinical)} matched samples; {len(samples)} have time, event"
          f"{' and covariates' if covariates else ''}: {int(event.sum())} events, {int((~event).sum())} censored")
    if event.sum() < 2 or len(samples) < 4:
        sys.exit(f"Error: too little to analyse: {len(samples)} samples with {int(event.sum())} events.")

    values = matrix[samples].apply(pd.to_numeric, errors="coerce")
    values.index = matrix[ids[0]].astype(str)
    if args.standardize:
        values = values.sub(values.mean(axis=1), axis=0).div(values.std(axis=1).replace(0, np.nan), axis=0)

    def analyse(row):
        """Cox model and group split for one row of abundances."""
        have = np.isfinite(row)
        t, e, x = time[have], event[have], row[have]
        out = {"n": int(have.sum()), "events": int(e.sum()), "issue": ""}
        if e.sum() < args.min_events or np.unique(x).size < 2:
            out["issue"] = f"fewer than {args.min_events} events" if e.sum() < args.min_events else "the same value in every sample"
            return out, None
        exog = pd.concat([pd.Series(x, name="abundance"), adjust[have].reset_index(drop=True)], axis=1)
        try:
            out.update(cox(t, e, exog, args.ties).iloc[0].drop("term").to_dict())
            if not np.isfinite(out["SE"]):
                out["issue"] = "Cox model did not give a standard error"
        except Exception as e_:        # PHReg fails in several ways on data it cannot fit (separation, singular covariates)
            out["issue"] = f"Cox model could not be fitted ({type(e_).__name__})"
        labels, cuts, chi2, p_cut, p = split(x, t, e, args.stratify, args.min_group_fraction)
        out.update({"cutpoint": cuts[0] if cuts else np.nan, "logrank_chi2": chi2, "logrank_p_value": p})
        if args.stratify == "tertiles":
            out["cutpoint_high"] = cuts[1]
        if args.stratify == "optimal":
            out["logrank_p_at_cutpoint"] = p_cut
        if labels is not None:
            out.update({f"n_{g}": int((labels == g).sum()) for g in ("low", "mid", "high") if (labels == g).any()})
        return out, (t, e, labels)

    rows = [analyse(row)[0] for row in values.to_numpy(float)]
    results = pd.concat([matrix[ids].reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    for column in ("p_value", "logrank_p_value"):
        if column not in results:
            results[column] = np.nan
        tested = results[column].notna()
        results[column.replace("p_value", "adj_p_value")] = np.nan
        if tested.any():
            results.loc[tested, column.replace("p_value", "adj_p_value")] = multipletests(results.loc[tested, column], method="fdr_bh")[1]
    results["significant"] = results["adj_p_value"] <= args.padj_threshold
    order = ["n", "events", "HR", "HR_CI_low", "HR_CI_high", "log_HR", "SE", "z", "p_value", "adj_p_value", "significant", "cutpoint", "cutpoint_high",
             "n_low", "n_mid", "n_high", "logrank_chi2", "logrank_p_at_cutpoint", "logrank_p_value", "logrank_adj_p_value", "issue"]
    results = results[ids + [c for c in order if c in results.columns]]

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    results.to_csv(out / "cox_results.csv", index=False)
    kind = f"multivariable, adjusted for {', '.join(adjust.columns)}" if len(adjust.columns) else "univariable"
    print(f"Cox regression per protein ({kind}, {args.ties} ties, hazard ratio per {'standard deviation' if args.standardize else 'unit of abundance'}): "
          f"{int(results['p_value'].notna().sum())} fitted, {int(results['significant'].sum())} with adj p <= {args.padj_threshold:g}")
    print(f"Wrote cox_results.csv ({len(results)} rows), log-rank by {args.stratify} split")
    if len(adjust.columns):
        try:
            cox(time, event, adjust.reset_index(drop=True), args.ties).to_csv(out / "cox_covariates.csv", index=False)
            print("Wrote cox_covariates.csv: the Cox model of the covariates alone")
        except Exception as e_:
            print(f"The Cox model of the covariates alone could not be fitted ({type(e_).__name__}); cox_covariates.csv not written")

    # The rows to draw: those asked for, the signature, or else the smallest Cox p-values.
    chosen = {}
    lookup = {str(v): i for c in reversed(ids) for i, v in enumerate(matrix[c])}
    for name in words(args.proteins):
        if name not in lookup:
            sys.exit(f"Error: protein '{name}' is not in column(s) {', '.join(ids)} of the matrix.")
        chosen[name] = values.iloc[lookup[name]].to_numpy(float)
    members = words(args.signature)
    if members:
        missing = [m for m in members if m not in lookup]
        if len(missing) == len(members):
            sys.exit(f"Error: none of the signature proteins is in column(s) {', '.join(ids)} of the matrix: {', '.join(members[:8])}")
        if missing:
            print(f"Signature: {len(missing)} of {len(members)} proteins are not in the matrix and are left out: {', '.join(missing[:8])}")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            chosen[args.signature_name] = np.nanmedian(values.iloc[[lookup[m] for m in members if m not in missing]].to_numpy(float), axis=0)
    if not chosen:
        for i in results["p_value"].dropna().sort_values().index[:max(args.plot_top, 0)]:
            chosen[str(results.loc[i, ids[-1]] if pd.notna(results.loc[i, ids[-1]]) else results.loc[i, ids[0]])] = values.iloc[i].to_numpy(float)

    summary = []
    for name, row in chosen.items():
        found, parts = analyse(row)
        if parts is None or parts[2] is None:
            print(f"{name}: not drawn ({found['issue'] or 'the samples could not be split into groups'})")
            continue
        t, e, labels = parts
        curves = {g: kaplan_meier(t[labels == g], e[labels == g]) for g in ("low", "mid", "high") if (labels == g).any()}
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", name)
        pd.concat([c.assign(group=g) for g, c in curves.items()])[["group", "time", "at_risk", "events", "censored", "survival", "se", "ci_low", "ci_high"]].to_csv(out / f"km_{safe}.csv", index=False)
        p = found["logrank_p_value"]
        note = f"log-rank p = {p:.3g}" + (" (corrected for cutpoint choice)" if args.stratify == "optimal" else "")
        draw(curves, f"{name}: {args.stratify} split", note, args.time_label, out / f"km_{safe}.png")
        for g, curve in curves.items():
            summary.append({"feature": name, "group": g, "n": int((labels == g).sum()), "events": int(e[labels == g].sum()),
                            "median_survival": median_survival(curve), **{k: v for k, v in found.items() if k not in ("n", "events") and not k.startswith("n_")}})
    if summary:
        pd.DataFrame(summary).to_csv(out / "km_groups.csv", index=False)
        drawn = list(dict.fromkeys(r["feature"] for r in summary))
        print(f"Wrote km_groups.csv and a Kaplan-Meier PNG and CSV for: {', '.join(drawn)}")


if __name__ == "__main__":
    main()
