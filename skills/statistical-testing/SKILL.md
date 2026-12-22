---
name: statistical-testing
description: >
  Run one classical hypothesis test per protein between groups of samples and
  correct the p-values for multiple testing. Use it when a paper names the test:
  Student's t-test (two-sample, unpaired), Welch's t-test (unequal variance),
  paired t-test, one-sided or two-tailed variants, Mann-Whitney U (Wilcoxon
  rank-sum), Wilcoxon signed-rank, one-way ANOVA (Perseus multi-sample ANOVA)
  with Tukey HSD or Dunnett post hoc, Kruskal-Wallis with Dunn's post hoc,
  repeated-measures (within-subject) ANOVA, Friedman; with Benjamini-Hochberg
  FDR, Benjamini-Yekutieli, Bonferroni, Holm or no correction. With test "auto"
  it picks the test per protein from Shapiro-Wilk and Levene checks. Groups are
  a JSON dictionary of group name to sample columns; two or more groups.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*statistical_test_results.csv"
  - "*statistical_test_posthoc.csv"
  - "*.json"
parameters:
  - name: input
    type: string
    description: Input log2 intensity matrix (CSV, TSV, Excel), one row per protein, one column per sample
    required: true
  - name: output_dir
    type: string
    description: Output directory for results
    required: true
  - name: group_dict
    type: string
    description: >
      JSON mapping of group name to its sample columns, e.g.
      {"control": ["s1","s2","s3"], "treated": ["s4","s5","s6"]}. For paired
      tests the samples of each group are listed in matching order.
    required: true
  - name: test
    type: enum
    values: ["auto", "student", "welch", "paired_t", "mann_whitney", "wilcoxon_signed_rank", "anova", "kruskal", "rm_anova", "friedman"]
    description: >
      The test run on every protein. student = Student's two-sample t-test;
      welch = Welch's unequal-variance t-test; mann_whitney = Mann-Whitney U,
      also called Wilcoxon rank-sum; wilcoxon_signed_rank is the paired one;
      anova = one-way ANOVA; kruskal = Kruskal-Wallis; rm_anova =
      repeated-measures ANOVA. auto chooses per protein.
    default: "auto"
  - name: paired
    type: boolean
    description: Samples are paired by position in each group's list (turns student into paired_t, mann_whitney into wilcoxon_signed_rank, anova into rm_anova)
    default: "false"
  - name: alternative
    type: enum
    values: ["two-sided", "greater", "less"]
    description: Two-group tests and Dunnett. greater = the second (non-control) group is higher; use for one-sided / one-tailed tests
    default: "two-sided"
  - name: posthoc
    type: enum
    values: ["none", "tukey", "dunnett", "dunn"]
    description: Pairwise comparisons for three or more groups. tukey = Tukey HSD, dunnett = each group against control_group, dunn = Dunn's test (after Kruskal-Wallis)
    default: "none"
  - name: control_group
    type: string
    description: Name of the reference group. Needed for dunnett; with dunn it limits the comparisons to those against it; with two groups log2FC is the other group minus this one
  - name: posthoc_correction
    type: enum
    values: ["bonferroni", "holm", "fdr_bh", "none"]
    description: Adjustment of Dunn's p-values across the comparisons within one protein
    default: "bonferroni"
  - name: correction_method
    type: enum
    values: ["fdr_bh", "bonferroni", "holm", "fdr_by", "none"]
    description: Multiple-testing correction across proteins. fdr_bh = Benjamini-Hochberg, fdr_by = Benjamini-Yekutieli
    default: "fdr_bh"
  - name: alpha
    type: number
    description: Adjusted p-value below which a protein is marked significant
    default: "0.05"
  - name: fc_threshold
    type: number
    description: Two groups only. Also require an absolute log2 fold change of at least this to be marked significant (0 = no fold change cutoff)
    default: "0"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated. Those that exist are used; otherwise they are detected
    default: "Protein Gene"
  - name: calculate_group_stats
    type: boolean
    description: Also write per-group mean, median, SD, CV and n
    default: "false"
  - name: show_column_report
    type: boolean
    description: Print a detected-columns report
    default: "false"
  - name: seed
    type: integer
    description: Seed for Dunnett's p-values (scipy computes them by random integration)
    default: "0"
---

# Statistical testing per protein

One hypothesis test per row of a log2 intensity matrix, between the groups of
`--group_dict`, then a multiple-testing correction over all proteins.

**Script**: `scripts/statistical_testing.py`

```bash
# Welch's t-test, Benjamini-Hochberg, significant at FDR 5% and 2-fold
python scripts/statistical_testing.py --input log2.csv --output_dir stats \
  --group_dict '{"control": ["c1","c2","c3"], "treated": ["t1","t2","t3"]}' \
  --test welch --control_group control --fc_threshold 1

# one-way ANOVA with Dunnett's post hoc against WT
python scripts/statistical_testing.py --input log2.csv --output_dir stats \
  --group_dict '{"WT": ["w1","w2","w3"], "KO": ["k1","k2","k3"], "Res": ["r1","r2","r3"]}' \
  --test anova --posthoc dunnett --control_group WT
```

## The tests

| `--test` | What papers call it | Groups |
|----------|--------------------|--------|
| `auto` (default) | - | 2 or more |
| `student` | Student's t-test, two-sample / unpaired t-test (equal variance; the Perseus default) | 2 |
| `welch` | Welch's t-test, unequal-variance t-test | 2 |
| `paired_t` | paired t-test | 2, paired |
| `mann_whitney` | Mann-Whitney U, Wilcoxon rank-sum | 2 |
| `wilcoxon_signed_rank` | Wilcoxon signed-rank (paired Wilcoxon) | 2, paired |
| `anova` | one-way ANOVA, Perseus multiple-sample ANOVA | 3 or more (2 allowed) |
| `kruskal` | Kruskal-Wallis | 3 or more (2 allowed) |
| `rm_anova` | repeated-measures / within-subject ANOVA | 2 or more, paired |
| `friedman` | Friedman test | 3 or more, paired |

`auto` checks each protein: every group normal by Shapiro-Wilk (p >= 0.05; a
group of fewer than 3 values counts as not normal) and equal variances by
Levene. Two groups: Student if both hold, Welch if only normality holds,
Mann-Whitney otherwise. Three or more: ANOVA if both hold, else Kruskal-Wallis.
With `--paired`: paired t-test or Wilcoxon signed-rank (normality of the
differences), repeated-measures ANOVA or Friedman. The test taken is in the
`test_used` column, so different proteins can have different tests; name the
test with `--test` when the paper names one.

A paper that says "Wilcoxon test" on unpaired groups means `mann_whitney`.

**Paired designs**: sample *i* of every group is the same subject, in the order
listed in `--group_dict`. A subject with a missing value in any group is left
out for that protein.

**One-sided**: `--alternative greater` tests that the second group (the one
that is not `--control_group`) is higher, `less` that it is lower.

**Missing values** are left out per protein; a protein needs at least 2 values
(or 2 complete pairs) in every group, otherwise `test_used` is `Not enough data`.

## Post hoc (three or more groups)

- `tukey`: Tukey HSD on all pairs (Tukey-Kramer when group sizes differ).
- `dunnett`: every group against `--control_group`.
- `dunn`: Dunn's test on rank sums with tie correction; all pairs, or only those
  against `--control_group` when it is given. Its p-values are adjusted within
  the protein by `--posthoc_correction` (Bonferroni by default, as GraphPad Prism).

With `--test auto`, a protein tested by Kruskal-Wallis gets Dunn's test even if
`tukey` or `dunnett` was asked for (`posthoc_used` says which was run). Post hoc
p-values are computed for every protein, whatever its ANOVA p-value; filter on
the ANOVA `adj_p_value` first, as the papers do.

## Output files (in `output_dir`, `<input name>` is the input file's stem)

- `<input name>_statistical_test_results.csv`: identifier columns, `log2FC`
  (two groups only: mean of the second group minus mean of the first or control
  group, the matrix being log2), `statistic`, `p_value`, `test_used`, the
  adjusted p-value three times under the names `p_adjusted`, `adj_p_value` and
  `padj` (the last is what `deg-volcano-plot` and `deg-heatmap` read),
  `significant`. With a post hoc also `posthoc_used` and, per comparison,
  `diff_<B>_vs_<A>` (mean of B minus mean of A) and `posthoc_p_<B>_vs_<A>`.
- `<input name>_statistical_test_posthoc.csv` (with a post hoc): one row per
  protein and comparison: `group`, `versus`, `mean_difference`,
  `posthoc_p_value`, `posthoc_used`, `significant`.
- `<input name>_statistical_test_statistics.txt` (with
  `--calculate_group_stats`): comma-separated despite its name; mean, median,
  SD, CV and n per group.
- `<input name>_statistical_test_metadata.json`: counts of tests run and of
  significant proteins, and the settings.
- `<input name>_statistical_test_dictionary.json`: the groups.

## What it does not do

- No moderated statistics: for limma use `limma-differential-expression`, for a
  quick two-group Welch or limma comparison with plots `deg-analysis`.
- No permutation-based FDR and no s0 (Perseus / SAM style).
- No two-way or mixed-design ANOVA, no covariates.
- Repeated-measures ANOVA has one within-subject factor and no sphericity
  correction (Greenhouse-Geisser); no post hoc is offered for paired designs.
- Dunn's test and repeated-measures ANOVA are written in the script from their
  published definitions (no installed package has them); the rest is scipy.
- Post hoc p-values are not corrected across proteins.
- It does not log-transform: give it log2 intensities.
