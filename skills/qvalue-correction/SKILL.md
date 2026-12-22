---
name: qvalue-correction
description: >
  Add multiple-testing corrections to the p-value column of a results table:
  Storey q-values (Storey & Tibshirani 2003, the R qvalue package, with pi0
  by smoother or bootstrap) and Benjamini-Hochberg (BH, FDR), Benjamini-Yekutieli
  (BY), Bonferroni and Holm adjusted p-values. Use when a paper says "q-value",
  "Storey", "pi0", "FDR-adjusted", "Bonferroni-corrected" or "Holm" and the
  p-values are already computed.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "corrected_pvalues.csv"
parameters:
  - name: input
    type: string
    description: Results table with one row per test and a column of raw p-values
    required: true
  - name: output
    type: string
    description: Output CSV, the input table with the correction columns added
    required: true
  - name: p_column
    type: string
    description: Column of raw p-values. Default is the first of p_value, pvalue, P.Value, PValue, p.value, pval, p, P that exists.
  - name: methods
    type: string
    description: Corrections to add, comma-separated, any of storey, bh, by, bonferroni, holm, or all
    default: "storey"
  - name: pi0_method
    type: enum
    values: ["smoother", "bootstrap", "fixed"]
    description: How Storey's pi0 (share of true nulls) is estimated
    default: "smoother"
  - name: pi0_lambda
    type: number
    description: The single cutoff lambda used when pi0_method is fixed
    default: "0.5"
  - name: threshold
    type: number
    description: Level for the significant column, applied to the first method listed
    default: "0.05"
  - name: group_column
    type: string
    description: Correct separately within each value of this column (for example contrast)
---

# Storey q-value and other multiple-testing corrections

Takes any table with a p-value column and adds corrected values. Nothing else in the
table changes, except that `significant` is (re)written.

```bash
python scripts/qvalue_correction.py --input deg_results.csv --output corrected_pvalues.csv \
  --methods storey,bh
```

## Methods and the columns they add

| Method | Column | What it is |
|--------|--------|------------|
| `storey` | `q_value` | Storey q-value: `pi0 * m * p / rank`, made monotone |
| `bh` | `padj_bh` | Benjamini-Hochberg FDR |
| `by` | `padj_by` | Benjamini-Yekutieli FDR (valid under any dependence) |
| `bonferroni` | `padj_bonferroni` | `p * m`, capped at 1 |
| `holm` | `padj_holm` | Holm step-down |

`significant` is true where the first method listed is at or below `threshold`. If the
input already had a `significant` column (for example one that also used a fold-change
cutoff), it is replaced. A column with one of the names above is replaced too.

## pi0 for the Storey q-value

`pi0(lambda) = #{p >= lambda} / (m * (1 - lambda))` for lambda = 0.05, 0.10, ... 0.95.

- `smoother` (default, as in the paper and the R package): a cubic smoothing spline with
  3 degrees of freedom through pi0(lambda), read at lambda = 0.95.
- `bootstrap`: the lambda whose estimate has the smallest mean squared error about the
  10% quantile of the estimates. As in qvalue 2.x the variance is in closed form, so
  nothing random is drawn and no seed is needed.
- `fixed`: pi0 at the one cutoff `pi0_lambda`.

pi0 is capped at 1 and printed. With pi0 = 1 the q-value equals the BH value.

## Details

- Rows with an empty or non-numeric p-value are kept and get empty corrections; `m` is
  the number of rows that have a p-value.
- With `group_column`, every group is corrected on its own with its own pi0.
- A p-value column with values outside 0 to 1 is refused.

## Where it differs from the R qvalue package

- The smoothing spline is fitted to exactly 3 degrees of freedom; R's `smooth.spline`
  stops its search a little earlier, so pi0 can differ in the third decimal.
- No `pfdr` (robust) variant, no `smooth.log.pi0`, no local FDR (`lfdr`).

## What it does not do

- It does not compute p-values; run a test first (`deg-analysis`,
  `limma-differential-expression`, `statistical-testing`).
- Permutation-based FDR is a different method: see `permutation-fdr-test`.
- `deg-volcano-plot` reads `padj` first; to plot the new column give it `q_value` or
  `padj_bh` as its adjusted p-value column.
