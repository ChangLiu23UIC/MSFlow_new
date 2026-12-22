---
name: distribution-tests
description: >
  Tests about the shape of data rather than about protein abundance changes:
  two-sample Kolmogorov-Smirnov test (do two sets of values have the same
  distribution), F-test of two variances, Shapiro-Wilk and D'Agostino-Pearson
  normality tests per sample or per protein, chi-squared test on a contingency
  table, and Grubbs' outlier test. Use when a paper checks normality before
  choosing a test, compares two distributions or variances, tests counts in
  categories, or removes outliers by Grubbs. One test is chosen with `test`.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "distribution_tests.csv"
parameters:
  - name: input
    type: string
    description: Table (CSV, TSV, Excel). A matrix of proteins by samples, a long table of values and labels, or a contingency table of counts
    required: true
  - name: output
    type: string
    description: Results table (CSV)
    required: true
  - name: test
    type: enum
    values: ["ks", "f_test", "shapiro", "dagostino", "chi_squared", "grubbs"]
    description: ks = two-sample Kolmogorov-Smirnov; f_test = F-test of variances; shapiro = Shapiro-Wilk; dagostino = D'Agostino-Pearson; chi_squared = chi-squared on a contingency table; grubbs = Grubbs' outlier test
    required: true
  - name: per
    type: enum
    values: ["sample", "protein", "pooled"]
    description: One test per sample column, per protein row, or one for all values together. Default is sample for shapiro, dagostino and grubbs, pooled for ks and f_test
  - name: columns
    type: string
    description: Columns to use, space- or comma-separated. ks / f_test - the two columns to compare; shapiro / dagostino / grubbs - the columns to test (default all numeric); chi_squared - the count columns (default all numeric)
  - name: group1_samples
    type: string
    description: ks / f_test between two groups of samples - columns of the first group, space-separated
  - name: group2_samples
    type: string
    description: ks / f_test between two groups of samples - columns of the second group, space-separated
  - name: value_column
    type: string
    description: ks / f_test on a long table - the column of values (e.g. log2FC)
  - name: label_column
    type: string
    description: ks / f_test on a long table - a column with exactly two different values that splits the rows into two sets. chi_squared - the second category column, with row_column
  - name: row_column
    type: string
    description: chi_squared from raw rows - count the rows over this category column and label_column to make the contingency table
  - name: alternative
    type: enum
    values: ["two-sided", "greater", "less"]
    description: ks and f_test. For f_test, greater = the first variance is larger
    default: "two-sided"
  - name: yates
    type: boolean
    description: chi_squared - apply Yates' continuity correction to a 2x2 table
    default: "false"
  - name: iterative
    type: boolean
    description: grubbs - remove the outlier found and test again until none is left
    default: "false"
  - name: alpha
    type: number
    description: Level for the normal / is_outlier / significant columns
    default: "0.05"
  - name: correction_method
    type: enum
    values: ["fdr_bh", "fdr_by", "bonferroni", "holm", "none"]
    description: Multiple-testing correction across proteins, with per = protein
    default: "fdr_bh"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated; those that exist are used
    default: "Protein Gene"
---

# Distribution tests

**Script**: `scripts/distribution_tests.py`. One kind of test per run.

## What each test takes

| `--test` | Values compared | How to give them |
|----------|-----------------|------------------|
| `ks`, `f_test` | two sets of numbers | two `--columns`; or `--group1_samples` and `--group2_samples` (all values pooled, or `--per protein` for one test per row); or `--value_column` with `--label_column` |
| `shapiro`, `dagostino`, `grubbs` | one set of numbers at a time | `--per sample` (each column, over the proteins), `--per protein` (each row, over the columns), `--per pooled` (everything at once); `--columns` to limit the columns |
| `chi_squared` | a table of counts | the input is the contingency table (one identifier column, the rest counts); or `--row_column` and `--label_column` to count rows of a long table |

```bash
# is each sample's log2 intensity distribution normal?
python scripts/distribution_tests.py --input log2.csv --output normality.csv --test shapiro
# normality per protein, to choose parametric or non-parametric tests
python scripts/distribution_tests.py --input log2.csv --output norm.csv --test shapiro --per protein --columns "c1 c2 c3 c4"
# do fold changes of flagged proteins differ in distribution from the rest?
python scripts/distribution_tests.py --input deg.csv --output ks.csv --test ks --value_column log2FC --label_column is_target
# equal variances of two groups, per protein
python scripts/distribution_tests.py --input log2.csv --output f.csv --test f_test --per protein --group1_samples c1 c2 c3 --group2_samples t1 t2 t3
# chi-squared on a table of counts
python scripts/distribution_tests.py --input counts.csv --output chi2.csv --test chi_squared
```

## Details

- **Kolmogorov-Smirnov**: `scipy.stats.ks_2samp`; statistic D.
- **F-test**: F = variance of the first set / variance of the second, with
  n1-1 and n2-1 degrees of freedom; two-sided p = twice the smaller tail. It is
  sensitive to non-normal data.
- **Shapiro-Wilk**: needs 3 or more values; above 5000 the p-value is
  approximate (a note is printed). **D'Agostino-Pearson** (the omnibus K2 test
  of GraphPad Prism): needs 8 or more. `normal` is True when p >= alpha.
- **Chi-squared**: Pearson's test of independence, without Yates' correction
  unless `--yates`. Empty rows and columns are dropped. A note is printed when
  an expected count is below 5.
- **Grubbs**: two-sided test for a single outlier, G = max|x - mean| / SD, p from
  the t distribution; needs 3 or more values. Reports the most extreme value,
  its label (protein or sample) and `is_outlier`. With `--iterative`, the
  labels of all outliers removed one after another are in `outliers`.
- Missing values are left out. A set too small or with identical values gets an
  empty p-value.

## Output

One CSV: `test`, `set` (what was tested) or the identifier columns with
`--per protein`, the counts (`n`, or `n1` and `n2`), `statistic`, `p_value`,
with `--per protein` also `adj_p_value`, then the columns of the test
(`variance1`, `variance2`; `normal`; `dof`, `min_expected`, `yates`;
`extreme_value`, `extreme_label`, `is_outlier`, `n_outliers`, `outliers`) and
`significant` for ks, f_test and chi_squared.

## What it does not do

- It does not remove outliers from the table or transform it; it reports.
- No one-sample KS test against a named distribution, no Levene / Bartlett
  test, no chi-squared goodness of fit to given proportions, no Fisher's exact
  test (for the overlap of two lists use `list-overlap-test`).
- The "chi-squared test of variance components" some papers report is a
  likelihood-ratio test of mixed models and is not this.
- It does not compare protein abundance between groups: use
  `statistical-testing`.
