#!/usr/bin/env python3
"""Per-protein hypothesis tests between groups of samples, with multiple-testing correction.

One test per row of a (log2) intensity matrix: Student's, Welch's or paired t-test,
Mann-Whitney U, Wilcoxon signed-rank, one-way ANOVA, Kruskal-Wallis, repeated-measures
ANOVA, Friedman; or "auto", which checks normality (Shapiro-Wilk) and equal variance
(Levene) for each protein and picks the test itself. Post hoc comparisons for three or more
groups: Tukey HSD, Dunnett against a control group, Dunn.

Written here because no installed package has them:
  Dunn's test    - Dunn OJ (1964) Multiple comparisons using rank sums. Technometrics 6:241-252,
                   with the tie correction of the Kruskal-Wallis statistic.
  Repeated-measures ANOVA - one within-subject factor, the usual partition of the sum of squares
                   into conditions, subjects and error (Girden ER, 1992, ANOVA: Repeated Measures).
                   No sphericity correction.
Everything else is scipy / statsmodels.
"""

import argparse
import json
import os
import re
import sys
import warnings
from itertools import combinations

import numpy as np
import pandas as pd

# Make the shared proteomics-common helpers importable when run standalone.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "proteomics-common", "scripts"))

from column_detection import detect_identifier_columns, print_column_report  # noqa: E402
from file_utils import get_output_filename  # noqa: E402
from scipy import stats  # noqa: E402
from statsmodels.stats.multitest import multipletests  # noqa: E402

# scipy warns for every protein whose values are all the same; the result (NaN) says it already.
warnings.filterwarnings("ignore", category=stats.ConstantInputWarning)
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)

TWO_GROUP = {"student", "welch", "paired_t", "mann_whitney", "wilcoxon_signed_rank"}
MULTI_GROUP = {"anova", "kruskal", "rm_anova", "friedman"}
PAIRED = {"paired_t", "wilcoxon_signed_rank", "rm_anova", "friedman"}
NAMES = {
    "student": "Student t-test", "welch": "Welch t-test", "paired_t": "Paired t-test",
    "mann_whitney": "Mann-Whitney U", "wilcoxon_signed_rank": "Wilcoxon signed-rank",
    "anova": "One-way ANOVA", "kruskal": "Kruskal-Wallis",
    "rm_anova": "Repeated-measures ANOVA", "friedman": "Friedman",
}


def read_table(path):
    if not os.path.isfile(path):
        sys.exit(f"Error: no such table: {path}")
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        return pd.read_excel(path)
    if ext == ".csv":
        return pd.read_csv(path)
    if ext in (".tsv", ".txt"):
        return pd.read_csv(path, sep="\t")
    sys.exit(f"Error: {os.path.basename(path)} is not a .csv, .tsv, .txt or .xlsx table.")


def parse_group_dict(text):
    """Groups as a JSON string, or the path of a JSON file."""
    if text.strip().startswith("{"):
        try:
            groups = json.loads(text)
        except json.JSONDecodeError as e:
            sys.exit(f"Error: --group_dict is not valid JSON ({e}). Expected for example "
                     '{"control": ["s1", "s2"], "treated": ["s3", "s4"]}')
    elif os.path.exists(text):
        with open(text, encoding="utf-8") as f:
            groups = json.load(f)
    else:
        sys.exit(f"Error: --group_dict is neither JSON nor a file: {text}")
    if not isinstance(groups, dict) or not all(isinstance(v, list) and v for v in groups.values()):
        sys.exit("Error: --group_dict must map each group name to a list of its sample columns.")
    return {str(k): [str(c) for c in v] for k, v in groups.items()}


def looks_normal(groups):
    """The rule of the automatic choice: every group passes Shapiro-Wilk at 0.05.
    A group of fewer than 3 values, or of identical values, cannot be tested and counts as not normal."""
    for g in groups:
        if len(g) < 3 or np.var(g) == 0:
            return False
        if stats.shapiro(g).pvalue < 0.05:
            return False
    return True


def choose(groups, paired):
    """The test "auto" takes for one protein."""
    if paired:
        if len(groups) == 2:
            return "paired_t" if looks_normal([groups[1] - groups[0]]) else "wilcoxon_signed_rank"
        return "rm_anova" if looks_normal(groups) else "friedman"
    normal = looks_normal(groups)
    equal_var = False
    if normal:
        try:
            equal_var = stats.levene(*groups).pvalue >= 0.05
        except Exception:
            equal_var = False
    if len(groups) == 2:
        return "student" if normal and equal_var else "welch" if normal else "mann_whitney"
    return "anova" if normal and equal_var else "kruskal"


def rm_anova(groups):
    """One-way repeated-measures ANOVA. `groups` are equally long arrays, position = subject."""
    x = np.column_stack(groups)                    # subjects x conditions
    n, k = x.shape
    grand = x.mean()
    ss_conditions = n * ((x.mean(axis=0) - grand) ** 2).sum()
    ss_subjects = k * ((x.mean(axis=1) - grand) ** 2).sum()
    ss_error = ((x - grand) ** 2).sum() - ss_conditions - ss_subjects
    df1, df2 = k - 1, (k - 1) * (n - 1)
    if ss_error <= 0 or df2 < 1:
        return np.nan, np.nan
    f = (ss_conditions / df1) / (ss_error / df2)
    return f, stats.f.sf(f, df1, df2)


def run_test(test, groups, alternative):
    """(statistic, p) for one protein. For two groups the order is (reference, other) and the
    alternative speaks of the other group: "greater" = the other group is higher."""
    if test in TWO_GROUP:
        a, b = groups
        if test == "student":
            r = stats.ttest_ind(b, a, equal_var=True, alternative=alternative)
        elif test == "welch":
            r = stats.ttest_ind(b, a, equal_var=False, alternative=alternative)
        elif test == "paired_t":
            r = stats.ttest_rel(b, a, alternative=alternative)
        elif test == "mann_whitney":
            r = stats.mannwhitneyu(b, a, alternative=alternative)
        else:
            r = stats.wilcoxon(b, a, alternative=alternative)
        return float(r.statistic), float(r.pvalue)
    if test == "anova":
        r = stats.f_oneway(*groups)
    elif test == "kruskal":
        r = stats.kruskal(*groups)
    elif test == "friedman":
        r = stats.friedmanchisquare(*groups)
    else:
        return rm_anova(groups)
    return float(r.statistic), float(r.pvalue)


def dunn(groups, pairs, correction):
    """Dunn's test on the pairs (i, j) of groups. Returns z and adjusted p per pair, z for group j minus group i."""
    values = np.concatenate(groups)
    ranks = stats.rankdata(values)
    n = len(values)
    _, counts = np.unique(values, return_counts=True)
    ties = (counts ** 3 - counts).sum() / (12.0 * (n - 1))
    edges = np.cumsum([0] + [len(g) for g in groups])
    mean_rank = [ranks[edges[i]:edges[i + 1]].mean() for i in range(len(groups))]
    z = np.array([(mean_rank[j] - mean_rank[i])
                  / np.sqrt((n * (n + 1) / 12.0 - ties) * (1 / len(groups[i]) + 1 / len(groups[j]))) for i, j in pairs])
    p = 2 * stats.norm.sf(np.abs(z))
    if correction != "none" and np.isfinite(p).all():
        p = multipletests(p, method=correction)[1]
    return z, p


def run_posthoc(method, groups, pairs, control, alternative, correction, seed):
    """p per pair (i, j) of `pairs`, in that order."""
    if method == "tukey":
        p = stats.tukey_hsd(*groups).pvalue
        return [float(p[j, i]) for i, j in pairs]
    if method == "dunnett":
        others = [g for k, g in enumerate(groups) if k != control]
        p = stats.dunnett(*others, control=groups[control], alternative=alternative, random_state=seed).pvalue
        return [float(v) for v in np.atleast_1d(p)]     # pairs are (control, other) in the order of the others
    return [float(v) for v in dunn(groups, pairs, correction)[1]]


def group_statistics(df, values, group_dict, id_columns):
    table = df[id_columns].copy()
    for name, x in values.items():
        n = np.isfinite(x).sum(axis=1)
        mean = np.nanmean(np.where(n[:, None] > 0, x, 0.0), axis=1)
        std = np.nanstd(np.where(n[:, None] > 0, x, 0.0), axis=1)
        table[f"{name}_mean"] = np.where(n > 0, mean, np.nan)
        table[f"{name}_median"] = [np.nanmedian(r) if k else np.nan for r, k in zip(x, n)]
        table[f"{name}_std"] = np.where(n > 0, std, np.nan)
        table[f"{name}_cv"] = np.where((n > 0) & (mean != 0), std / np.where(mean != 0, mean, 1), np.nan)
        table[f"{name}_n"] = n
    return table


def main():
    parser = argparse.ArgumentParser(description="Per-protein statistical tests between sample groups")
    parser.add_argument("--input", required=True, help="Input data file (CSV/TSV/Excel), one row per protein, one column per sample")
    parser.add_argument("--output_dir", required=True, help="Output directory for results")
    parser.add_argument("--group_dict", required=True, help="Group dictionary as JSON string or path to JSON file")
    parser.add_argument("--test", default="auto", choices=["auto", *sorted(TWO_GROUP), *sorted(MULTI_GROUP)], help="Test to run on every protein (default: auto, chosen per protein from normality and variance checks)")
    parser.add_argument("--paired", action="store_true", help="Samples are paired by their position in each group's list")
    parser.add_argument("--alternative", default="two-sided", choices=["two-sided", "greater", "less"], help="For two-group tests and Dunnett: greater = the second (non-control) group is higher")
    parser.add_argument("--posthoc", default="none", choices=["none", "tukey", "dunnett", "dunn"], help="Pairwise comparisons after a test of three or more groups")
    parser.add_argument("--control_group", default=None, help="Reference group: Dunnett and Dunn compare every other group with it; with two groups log2FC is other minus control")
    parser.add_argument("--posthoc_correction", default="bonferroni", choices=["bonferroni", "holm", "fdr_bh", "none"], help="Adjustment of Dunn's p-values across the comparisons of one protein")
    parser.add_argument("--correction_method", default="fdr_bh", choices=["fdr_bh", "bonferroni", "holm", "fdr_by", "none"], help="Multiple testing correction across proteins (default: fdr_bh)")
    parser.add_argument("--alpha", type=float, default=0.05, help="Adjusted p-value below which a protein is marked significant")
    parser.add_argument("--fc_threshold", type=float, default=0.0, help="Two groups: also require |log2FC| of at least this to be marked significant")
    parser.add_argument("--id_columns", nargs="+", default=None, help="Identifier columns (default: auto-detect)")
    parser.add_argument("--calculate_group_stats", action="store_true", help="Calculate descriptive statistics for each group")
    parser.add_argument("--show_column_report", action="store_true", help="Show detailed column detection report")
    parser.add_argument("--seed", type=int, default=0, help="Seed for Dunnett's p-values, which scipy gets by random integration")
    args = parser.parse_args()

    group_dict = parse_group_dict(args.group_dict)
    df = read_table(args.input)
    print(f"Read {os.path.basename(args.input)}: {len(df)} rows, {len(df.columns)} columns")
    if args.show_column_report:
        print_column_report(df)

    # --- the groups ---
    wanted = [c for cols in group_dict.values() for c in cols]
    missing = [c for c in wanted if c not in df.columns]
    if missing:
        sys.exit(f"Error: sample columns not in the table: {', '.join(missing[:10])}"
                 f"{' and %d more' % (len(missing) - 10) if len(missing) > 10 else ''}. "
                 f"Its columns: {', '.join(map(str, df.columns[:20]))}")
    twice = sorted({c for c in wanted if wanted.count(c) > 1})
    if twice:
        sys.exit(f"Error: sample columns in more than one group: {', '.join(twice)}")
    if len(group_dict) < 2:
        sys.exit(f"Error: --group_dict has {len(group_dict)} group; a test needs at least two.")
    if args.control_group is not None and args.control_group not in group_dict:
        sys.exit(f"Error: --control_group '{args.control_group}' is not a group. The groups: {', '.join(group_dict)}")
    names = list(group_dict)
    if args.control_group:       # the reference group goes first
        names = [args.control_group] + [n for n in names if n != args.control_group]
    values = {}
    for name in names:
        block = df[group_dict[name]].apply(pd.to_numeric, errors="coerce")
        bad = [c for c in group_dict[name] if block[c].isna().sum() > df[c].isna().sum()]
        if bad:
            sys.exit(f"Error: sample columns with values that are not numbers: {', '.join(bad)}")
        values[name] = block.to_numpy(float)
        print(f"  {name}: {len(group_dict[name])} samples")
    k = len(names)

    # --- which test ---
    test = args.test
    if args.paired:
        swapped = {"student": "paired_t", "welch": "paired_t", "mann_whitney": "wilcoxon_signed_rank", "anova": "rm_anova", "kruskal": "friedman"}
        if test in swapped:
            print(f"--paired: {NAMES[test]} becomes {NAMES[swapped[test]]}")
            test = swapped[test]
    paired = args.paired or test in PAIRED
    if test in TWO_GROUP and k != 2:
        sys.exit(f"Error: --test {args.test} compares two groups, and --group_dict has {k} ({', '.join(names)}). "
                 "Use anova, kruskal, rm_anova or friedman, or give two groups.")
    if test == "friedman" and k < 3:
        sys.exit("Error: the Friedman test needs three or more groups; for two paired groups use wilcoxon_signed_rank.")
    if paired and len({len(group_dict[n]) for n in names}) > 1:
        sizes = ", ".join(f"{n}: {len(group_dict[n])}" for n in names)
        sys.exit(f"Error: a paired test needs the same number of samples in every group, in matching order ({sizes}).")
    if args.alternative != "two-sided" and (k > 2 and args.posthoc != "dunnett"):
        sys.exit("Error: --alternative greater/less applies to two-group tests and to Dunnett's post hoc only.")
    posthoc = args.posthoc
    if posthoc != "none":
        if k < 3:
            sys.exit(f"Error: --posthoc {posthoc} needs three or more groups; with two the test itself is the comparison.")
        if posthoc == "dunnett" and not args.control_group:
            sys.exit(f"Error: --posthoc dunnett needs --control_group, one of: {', '.join(names)}")
        if paired:
            sys.exit("Error: no post hoc is offered for paired designs (rm_anova, friedman). "
                     "Run paired two-group tests for the pairs of interest instead.")
    if args.control_group and posthoc in ("dunnett", "dunn"):
        pairs = [(0, j) for j in range(1, k)]
    else:
        pairs = list(combinations(range(k), 2))
    labels = [f"{names[j]}_vs_{names[i]}" for i, j in pairs]

    id_columns = []
    for item in args.id_columns or []:
        id_columns += [item] if item in df.columns else [c for c in re.split(r"[,\s]+", item) if c in df.columns]
    if not id_columns:
        id_columns = [c for c in detect_identifier_columns(df) if c not in wanted] or [c for c in df.columns if c not in wanted][:1]
    print(f"Identifier columns: {', '.join(id_columns) or 'none'}")

    # --- one test per protein ---
    stat, pval, used, used_posthoc = [], [], [], []
    posthoc_p = np.full((len(df), len(pairs)), np.nan)
    diffs = np.full((len(df), len(pairs)), np.nan)
    log2fc = np.full(len(df), np.nan)
    for row in range(len(df)):
        groups = [values[n][row] for n in names]
        if paired:
            whole = np.all(np.isfinite(groups), axis=0)
            groups = [g[whole] for g in groups]
        else:
            groups = [g[np.isfinite(g)] for g in groups]
        if k == 2 and min(len(g) for g in groups) > 0:
            log2fc[row] = groups[1].mean() - groups[0].mean()
        if any(len(g) < 2 for g in groups):
            stat.append(np.nan), pval.append(np.nan), used.append("Not enough data"), used_posthoc.append("")
            continue
        this = choose(groups, paired) if test == "auto" else test
        try:
            s, p = run_test(this, groups, args.alternative if k == 2 else "two-sided")
            stat.append(s), pval.append(p), used.append(NAMES[this])
        except Exception:
            stat.append(np.nan), pval.append(np.nan), used.append(NAMES[this] + " (failed)")
        if posthoc == "none":
            used_posthoc.append("")
            continue
        # After a rank test chosen by "auto", a post hoc on means would not match it: Dunn's is used there.
        method = "dunn" if test == "auto" and this == "kruskal" else posthoc
        for n, (i, j) in enumerate(pairs):
            diffs[row, n] = groups[j].mean() - groups[i].mean()
        try:
            posthoc_p[row] = run_posthoc(method, groups, pairs, 0, args.alternative, args.posthoc_correction, args.seed)
            used_posthoc.append(method)
        except Exception:
            used_posthoc.append(method + " (failed)")

    results = df[id_columns].copy()
    if k == 2:
        results["log2FC"] = log2fc
    results["statistic"] = stat
    results["p_value"] = pval
    results["test_used"] = used
    ok = results["p_value"].notna().to_numpy()
    adjusted = np.full(len(df), np.nan)
    if ok.any():
        p_ok = results["p_value"].to_numpy(float)[ok]
        adjusted[ok] = p_ok if args.correction_method == "none" else multipletests(p_ok, method=args.correction_method)[1]
    # The same numbers under three names: p_adjusted is what this skill always wrote, adj_p_value the
    # name the other test skills use, padj what deg-volcano-plot and deg-heatmap read by default.
    results["p_adjusted"] = adjusted
    results["adj_p_value"] = adjusted
    results["padj"] = adjusted
    significant = adjusted < args.alpha
    if k == 2 and args.fc_threshold > 0:
        significant &= np.abs(log2fc) >= args.fc_threshold
    results["significant"] = significant
    if k == 2:
        results["direction"] = np.select([log2fc > 0, log2fc < 0], ["Up", "Down"], default="")
    if posthoc != "none":
        results["posthoc_used"] = used_posthoc
        for n, label in enumerate(labels):
            results[f"diff_{label}"] = diffs[:, n]
            results[f"posthoc_p_{label}"] = posthoc_p[:, n]

    # --- write ---
    os.makedirs(args.output_dir, exist_ok=True)
    results_file = get_output_filename("statistical_test_results", args.input, args.output_dir)
    results.to_csv(results_file, index=False)
    print(f"Wrote {os.path.basename(results_file)}: {len(results)} rows")

    if posthoc != "none":
        long = []
        for n, (i, j) in enumerate(pairs):
            part = df[id_columns].copy()
            part["group"], part["versus"] = names[j], names[i]
            part["mean_difference"] = diffs[:, n]
            part["posthoc_p_value"] = posthoc_p[:, n]
            part["posthoc_used"] = used_posthoc
            part["significant"] = posthoc_p[:, n] < args.alpha
            long.append(part)
        base = os.path.basename(results_file)
        posthoc_file = os.path.join(os.path.dirname(results_file),
                                    base.replace("_results", "_posthoc") if "_results" in base else "statistical_test_posthoc.csv")
        pd.concat(long, ignore_index=True).to_csv(posthoc_file, index=False)
        print(f"Wrote {os.path.basename(posthoc_file)}: {len(labels)} comparisons per protein ({', '.join(labels)})")

    if args.calculate_group_stats:
        stats_file = get_output_filename("group_statistics", args.input, args.output_dir)
        group_statistics(df, values, group_dict, id_columns).to_csv(stats_file, index=False)
        print(f"Wrote {os.path.basename(stats_file)}: mean, median, SD, CV and n per group")

    valid_p, valid_adj = results["p_value"].dropna(), results["p_adjusted"].dropna()
    summary = {
        "total_proteins": len(results),
        "proteins_with_valid_test": len(valid_p),
        "test_distribution": results["test_used"].value_counts().to_dict(),
        "p_value_mean": valid_p.mean() if len(valid_p) else np.nan,
        "p_value_median": valid_p.median() if len(valid_p) else np.nan,
        "p_adjusted_mean": valid_adj.mean() if len(valid_adj) else np.nan,
        "p_adjusted_median": valid_adj.median() if len(valid_adj) else np.nan,
        "significant_0_05": int((valid_adj < 0.05).sum()),
        "significant_0_01": int((valid_adj < 0.01).sum()),
        "significant_0_001": int((valid_adj < 0.001).sum()),
        "test": args.test, "paired": paired, "alternative": args.alternative,
        "correction_method": args.correction_method, "posthoc": posthoc, "control_group": args.control_group,
        "alpha": args.alpha, "fc_threshold": args.fc_threshold, "significant": int(significant.sum()),
        "log2FC": f"mean({names[1]}) - mean({names[0]})" if k == 2 else None,
    }
    summary_file = get_output_filename("testing_summary", args.input, args.output_dir)
    with open(summary_file, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)
    dict_file = get_output_filename("group_dictionary", args.input, args.output_dir)
    with open(dict_file, "w", encoding="utf-8") as f:
        json.dump(group_dict, f, indent=2)

    print(f"Tests run ({args.correction_method} correction over {len(valid_p)} proteins with a p-value):")
    for name, count in summary["test_distribution"].items():
        print(f"  {name}: {count}")
    if k == 2:
        print(f"log2FC = mean({names[1]}) - mean({names[0]})")
    print(f"Significant (adjusted p < {args.alpha:g}"
          f"{', |log2FC| >= %g' % args.fc_threshold if k == 2 and args.fc_threshold > 0 else ''}): {int(significant.sum())}")
    print(f"Wrote {os.path.basename(summary_file)} and {os.path.basename(dict_file)}")


if __name__ == "__main__":
    main()
