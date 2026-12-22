#!/usr/bin/env python3
"""Differential abundance of proteins from peptide or feature intensities, the MSstats way.

Per protein: log2, equalise run medians, summarise the features to one value per run by
Tukey's median polish (or keep the features and put them in the model), then fit a linear
model with condition as a fixed effect. When a biological replicate (subject) has more
than one run, the model gets a random intercept per subject (statsmodels MixedLM, REML).
Each requested contrast is tested with a t statistic and Benjamini-Hochberg adjusted.

This follows the published MSstats approach but is not MSstats:
  Choi et al., Bioinformatics 2014, 30:2524 (MSstats);
  Tukey, Exploratory Data Analysis, 1977 (median polish, as in R's medpolish).
Differences are listed in SKILL.md (no censored-value imputation, one random effect,
between-within degrees of freedom instead of Satterthwaite).
"""

import argparse
import json
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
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


def words(values):
    """One list from values given apart or joined by commas."""
    return [v.strip() for item in values or [] for v in str(item).split(",") if v.strip()]


def mapping(text, what):
    """A JSON object of name -> list of runs, given as text or as a file."""
    if not text:
        return None
    try:
        found = json.loads(text) if text.lstrip().startswith("{") else json.loads(Path(text).read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        sys.exit(f"Error: --{what} is not JSON like {{\"control\": [\"run1\", \"run2\"], \"treated\": [\"run3\", \"run4\"]}}: {e}")
    if not isinstance(found, dict) or not all(isinstance(v, list) for v in found.values()):
        sys.exit(f"Error: --{what} must map each name to a list of runs.")
    return {str(k): [str(r) for r in v] for k, v in found.items()}


def median_polish(matrix, max_iter=10, eps=0.01):
    """Tukey's median polish of features (rows) by runs (columns), missing values skipped.
    Returns overall + run effect: the protein's value in each run. Same steps as R's medpolish."""
    z = matrix.astype(float).copy()
    overall, row, col = 0.0, np.zeros(z.shape[0]), np.zeros(z.shape[1])
    old = 0.0
    for _ in range(max_iter):
        delta = np.nanmedian(z, axis=1)
        z -= delta[:, None]
        row += delta
        shift = np.median(col)
        col -= shift
        overall += shift
        delta = np.nanmedian(z, axis=0)
        z -= delta[None, :]
        col += delta
        shift = np.median(row)
        row -= shift
        overall += shift
        new = np.nansum(np.abs(z))
        if new == 0 or abs(new - old) < eps * new:
            break
        old = new
    return overall + col


def fit_contrasts(y, condition, subject, feature, contrasts, mixed):
    """Fit one protein's model and test each contrast (a, b) as mean(a) - mean(b).
    Returns {contrast: (log2FC, SE, t, df, p)} and a note on anything that went wrong."""
    present = [c for c in dict.fromkeys(c for pair in contrasts for c in pair) if (condition == c).any()]
    levels = list(dict.fromkeys(present + sorted(set(condition) - set(present))))
    design = np.column_stack([(condition == c).astype(float) for c in levels])
    features = sorted(set(feature)) if feature is not None else []
    if len(features) > 1:      # the first feature is the reference, so condition columns stay cell means
        design = np.column_stack([design] + [(feature == f).astype(float) for f in features[1:]])
    n, p = design.shape
    subjects = pd.Series(subject).nunique()
    out, note = {}, ""
    if n - p < 1 or np.linalg.matrix_rank(design) < p:
        return out, "too few values to fit the model"
    if subjects == n:          # one value per subject: the subject effect is the residual, so this is the plain linear model
        mixed = False
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if mixed:
                fitted = sm.MixedLM(y, design, groups=np.asarray(subject)).fit(reml=True, method=["lbfgs", "bfgs", "powell"])
                beta, cov = np.asarray(fitted.fe_params), np.asarray(fitted.cov_params())[:p, :p]
            else:
                fitted = sm.OLS(y, design).fit()
                beta, cov = np.asarray(fitted.params), np.asarray(fitted.cov_params())
    except Exception as e:     # statsmodels raises several kinds of error on a model it cannot fit
        return out, f"model could not be fitted ({type(e).__name__})"
    for a, b in contrasts:
        if a not in levels or b not in levels:
            continue
        weights = np.zeros(p)
        weights[levels.index(a)], weights[levels.index(b)] = 1.0, -1.0
        estimate = float(weights @ beta)
        se = float(np.sqrt(max(weights @ cov @ weights, 0.0)))
        if not mixed:
            df = n - p
        else:
            # Between-within rule: a contrast compared inside subjects uses the residual degrees
            # of freedom left after the subjects; one compared between subjects uses subjects - conditions.
            in_a, in_b = set(subject[condition == a]), set(subject[condition == b])
            df = n - subjects - (p - 1) if in_a & in_b else subjects - len(levels)
        if df < 1 or not np.isfinite(se) or se == 0:
            note = "no degrees of freedom left for the test" if df < 1 else "standard error is zero or not a number"
            out[(a, b)] = (estimate, np.nan, np.nan, df, np.nan)
            continue
        t = estimate / se
        out[(a, b)] = (estimate, se, t, df, float(2 * stats.t.sf(abs(t), df)))
    return out, note


def main():
    parser = argparse.ArgumentParser(description="MSstats-style protein differential abundance from peptide/feature intensities")
    parser.add_argument("--input", required=True, help="Peptide or feature table, long (one row per feature and run) or wide (one column per run)")
    parser.add_argument("--output_dir", required=True)
    parser.add_argument("--group_dict", default=None, help='JSON: condition -> runs, e.g. {"control": ["r1","r2"], "treated": ["r3","r4"]}')
    parser.add_argument("--subject_dict", default=None, help="JSON: biological replicate -> its runs. Left out: every run is its own replicate")
    parser.add_argument("--format", default="auto", choices=["auto", "long", "wide"])
    parser.add_argument("--protein_column", default="Protein")
    parser.add_argument("--feature_columns", default="Peptide PeptideSequence Sequence PrecursorCharge Charge FragmentIon ProductCharge", help="Columns that together name a feature, space-separated; those that exist are used")
    parser.add_argument("--run_column", default="Run", help="Long table: the run column")
    parser.add_argument("--intensity_column", default="Intensity", help="Long table: the intensity column")
    parser.add_argument("--condition_column", default="Condition", help="Long table: condition of each run, used when --group_dict is not given")
    parser.add_argument("--subject_column", default="BioReplicate", help="Long table: biological replicate of each run, used when --subject_dict is not given")
    parser.add_argument("--already_log2", action="store_true", help="Intensities are log2 already")
    parser.add_argument("--normalization", default="equalize_medians", choices=["equalize_medians", "none"])
    parser.add_argument("--summarization", default="tmp", choices=["tmp", "none"], help="tmp: Tukey median polish to one value per run; none: features go into the model")
    parser.add_argument("--top_n_features", type=int, default=0, help="Keep only each protein's N most intense features (0: all)")
    parser.add_argument("--min_feature_runs", type=int, default=2, help="Drop a feature measured in fewer runs than this")
    parser.add_argument("--contrasts", nargs="+", default=None, help="Comparisons as A_vs_B (log2FC = A - B). Left out: every pair")
    parser.add_argument("--fc_threshold", type=float, default=1.0, help="Absolute log2 fold change for 'significant'")
    parser.add_argument("--padj_threshold", type=float, default=0.05)
    args = parser.parse_args()

    table = read_table(args.input)
    table.columns = [str(c) for c in table.columns]
    groups, subjects = mapping(args.group_dict, "group_dict"), mapping(args.subject_dict, "subject_dict")

    protein = args.protein_column
    if protein not in table.columns:
        protein = next((c for c in ("Protein", "ProteinName", "Protein.Group", "Proteins") if c in table.columns), None)
    if protein is None:
        sys.exit(f"Error: no protein column '{args.protein_column}'. The table has: {', '.join(table.columns[:15])}")

    named_runs = [r for runs in (groups or {}).values() for r in runs]
    shape = args.format
    if shape == "auto":
        if named_runs and all(r in table.columns for r in named_runs):
            shape = "wide"
        elif args.run_column in table.columns and args.intensity_column in table.columns:
            shape = "long"
        else:
            sys.exit("Error: cannot tell the table's layout. A wide table needs one column per run named in --group_dict "
                     f"(missing: {', '.join([r for r in named_runs if r not in table.columns][:8]) or 'no --group_dict given'}); "
                     f"a long table needs columns '{args.run_column}' and '{args.intensity_column}'. The table has: {', '.join(table.columns[:15])}")

    reserved = {protein, args.run_column, args.intensity_column, args.condition_column, args.subject_column, *named_runs}
    feature_columns = [c for c in args.feature_columns.split() if c in table.columns and c not in reserved]
    if shape == "wide":
        if not groups:
            sys.exit("Error: a wide table needs --group_dict to say which run columns belong to which condition.")
        missing = [r for r in named_runs if r not in table.columns]
        if missing:
            sys.exit(f"Error: --group_dict names runs that are not columns: {', '.join(missing[:8])}. The table has: {', '.join(table.columns[:15])}")
        table["_feature"] = table[feature_columns].astype(str).agg("_".join, axis=1) if feature_columns else table.groupby(protein).cumcount().astype(str)
        long = table.melt(id_vars=[protein, "_feature"], value_vars=list(dict.fromkeys(named_runs)), var_name="_run", value_name="_y")
    else:
        for column in (args.run_column, args.intensity_column):
            if column not in table.columns:
                sys.exit(f"Error: the long table has no column '{column}'. It has: {', '.join(table.columns[:15])}")
        if not feature_columns:
            sys.exit(f"Error: none of the feature columns ({args.feature_columns}) is in the table. It has: {', '.join(table.columns[:15])}")
        long = table.rename(columns={args.run_column: "_run", args.intensity_column: "_y"})
        long["_run"] = long["_run"].astype(str)
        long["_feature"] = long[feature_columns].astype(str).agg("_".join, axis=1)
        if not groups:
            if args.condition_column not in long.columns:
                sys.exit(f"Error: give --group_dict, or a '{args.condition_column}' column in the long table.")
            runs_of = long.groupby("_run")[args.condition_column].agg(lambda s: s.astype(str).unique())
            mixed_up = [r for r, c in runs_of.items() if len(c) > 1]
            if mixed_up:
                sys.exit(f"Error: run {mixed_up[0]} has more than one value in '{args.condition_column}'.")
            groups = {}
            for run, c in runs_of.items():
                groups.setdefault(c[0], []).append(run)
        if not subjects and args.subject_column in long.columns:
            subjects = {}
            for (subject, run) in long[[args.subject_column, "_run"]].astype(str).drop_duplicates().itertuples(index=False):
                subjects.setdefault(subject, []).append(run)
        missing = [r for runs in groups.values() for r in runs if r not in set(long["_run"])]
        if missing:
            sys.exit(f"Error: --group_dict names runs that are not in column '{args.run_column}': {', '.join(missing[:8])}. It has: {', '.join(sorted(set(long['_run']))[:10])}")

    if len(groups) < 2:
        sys.exit(f"Error: two or more conditions are needed, got {len(groups)}: {', '.join(groups)}")
    condition_of = {}
    for name, runs in groups.items():
        for run in runs:
            if condition_of.setdefault(run, name) != name:
                sys.exit(f"Error: run {run} is in two conditions, {condition_of[run]} and {name}.")
    subject_of = {run: run for run in condition_of}
    for name, runs in (subjects or {}).items():
        for run in runs:
            if run in subject_of:
                subject_of[run] = name
    runs = list(condition_of)

    if args.contrasts:
        contrasts = []
        for item in words(args.contrasts):
            a, sep, b = item.partition("_vs_")
            if not sep or a not in groups or b not in groups:
                sys.exit(f"Error: contrast '{item}' is not A_vs_B with A and B among the conditions: {', '.join(groups)}")
            contrasts.append((a, b))
    else:
        names = list(groups)
        contrasts = [(names[j], names[i]) for i in range(len(names)) for j in range(i + 1, len(names))]

    long = long[long["_run"].isin(runs)].copy()
    long["_y"] = pd.to_numeric(long["_y"], errors="coerce")
    if args.already_log2:
        long = long[np.isfinite(long["_y"])]
    else:
        if (long["_y"] < 0).any():
            sys.exit("Error: the intensities have negative values, so they look log-transformed already. Use --already_log2.")
        long = long[long["_y"] > 0]
        long["_y"] = np.log2(long["_y"])
    long = long.dropna(subset=[protein])
    long[protein] = long[protein].astype(str)
    long = long.groupby([protein, "_feature", "_run"], as_index=False, sort=False)["_y"].max()    # a feature seen twice in a run: the higher
    print(f"Read {table.shape[0]} rows ({shape} table): {long[protein].nunique()} proteins, "
          f"{long.groupby([protein, '_feature']).ngroups} features, {len(runs)} runs in {len(groups)} conditions")
    if long.empty:
        sys.exit("Error: no intensity above zero is left for the runs named.")

    if args.normalization == "equalize_medians":
        medians = long.groupby("_run")["_y"].median()
        long["_y"] += long["_run"].map(medians.median() - medians)
        print(f"Equalised run medians (shifts from {(medians.median() - medians).min():+.3f} to {(medians.median() - medians).max():+.3f} log2)")

    seen = long.groupby([protein, "_feature"])["_y"].transform("size")
    long = long[seen >= args.min_feature_runs]
    if args.top_n_features > 0:
        mean = long.groupby([protein, "_feature"])["_y"].mean().rename("_mean").reset_index()
        mean["_rank"] = mean.groupby(protein)["_mean"].rank(ascending=False, method="first")
        long = long.merge(mean[mean["_rank"] <= args.top_n_features][[protein, "_feature"]], on=[protein, "_feature"])
    if long.empty:
        sys.exit(f"Error: no feature is measured in {args.min_feature_runs} or more runs.")

    repeated = len(set(subject_of.values())) < len(runs)
    mixed = repeated or args.summarization == "none"
    model = ("mixed: condition + (1|subject)" if repeated else "linear: condition") if args.summarization == "tmp" else "mixed: condition + feature + (1|subject)"
    print(f"Summarisation: {'Tukey median polish' if args.summarization == 'tmp' else 'none, features in the model'}. Model: {model}")

    conditions = np.array([condition_of[r] for r in runs])
    run_subjects = np.array([subject_of[r] for r in runs])
    rows, summaries = [], {}
    for name, part in long.groupby(protein, sort=False):
        wide = part.pivot(index="_feature", columns="_run", values="_y").reindex(columns=runs)
        have = wide.notna().any(axis=0).to_numpy()
        if args.summarization == "tmp":
            values = np.full(len(runs), np.nan)
            values[have] = median_polish(wide.loc[:, have].to_numpy())
            summaries[name] = values
            y, cond, subj, feat = values[have], conditions[have], run_subjects[have], None
        else:
            flat = wide.stack()
            position = {r: i for i, r in enumerate(runs)}
            index = np.array([position[r] for r in flat.index.get_level_values(1)])
            y, cond, subj = flat.to_numpy(), conditions[index], run_subjects[index]
            feat = flat.index.get_level_values(0).to_numpy()
        tested, note = fit_contrasts(y, cond, subj, feat, contrasts, mixed)
        for a, b in contrasts:
            absent = [c for c in (a, b) if not (cond == c).any()]
            estimate, se, t, df, p = tested.get((a, b), (np.nan,) * 5)
            rows.append({"Protein": name, "contrast": f"{a}_vs_{b}", "log2FC": estimate, "SE": se, "t": t, "df": df, "p_value": p,
                         "n_features": len(wide), "n_runs": int(have.sum()),
                         "issue": f"no value in condition {' and '.join(absent)}" if absent else note})

    results = pd.DataFrame(rows)
    results["adj_p_value"] = np.nan
    for contrast, index in results.groupby("contrast").groups.items():      # adjusted within each comparison, as MSstats does
        tested = results.loc[index, "p_value"].notna()
        if tested.any():
            results.loc[index[tested], "adj_p_value"] = multipletests(results.loc[index[tested], "p_value"], method="fdr_bh")[1]
    results["significant"] = (results["adj_p_value"] <= args.padj_threshold) & (results["log2FC"].abs() >= args.fc_threshold)
    results["model"] = model
    results = results[["Protein", "contrast", "log2FC", "SE", "t", "df", "p_value", "adj_p_value", "significant", "n_features", "n_runs", "model", "issue"]]

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    results.to_csv(out / "msstats_results.csv", index=False)
    print(f"Wrote msstats_results.csv: {results['Protein'].nunique()} proteins x {len(contrasts)} contrast(s)")
    for contrast, part in results.groupby("contrast", sort=False):
        if len(contrasts) > 1:
            part.to_csv(out / f"msstats_results_{re.sub(r'[^\w.-]+', '_', contrast)}.csv", index=False)   # a group name is not a path
        print(f"  {contrast}: {int(part['p_value'].notna().sum())} tested, {int(part['significant'].sum())} significant "
              f"(adj p <= {args.padj_threshold:g}, |log2FC| >= {args.fc_threshold:g})")
    if len(contrasts) > 1:
        print(f"Wrote one table per contrast as well (msstats_results_<A>_vs_<B>.csv)")
    if summaries:
        summary = pd.DataFrame.from_dict(summaries, orient="index", columns=runs)
        summary.index.name = "Protein"
        summary.to_csv(out / "protein_run_summary.csv")
        print(f"Wrote protein_run_summary.csv: {summary.shape[0]} proteins x {summary.shape[1]} runs (log2)")
    untested = results[results["p_value"].isna()]
    if len(untested):
        print(f"{len(untested)} protein-contrast pairs could not be tested; the 'issue' column says why")


if __name__ == "__main__":
    main()
