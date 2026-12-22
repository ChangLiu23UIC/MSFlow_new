---
name: fold-change-zscore
description: >
  Give every protein a z-score of its log2 fold change against the distribution
  of all fold changes in the table (mean and SD, or robust median and MAD), a
  two-sided p-value from the normal distribution, and a significance call by a
  z cutoff, optionally combined with an existing p-value column as a second
  cutoff. Use when a paper calls changed proteins by "z-score of the fold
  change", "z-statistics", "z-test" or by fold changes beyond 2 standard
  deviations, typically for experiments without replicates (one ratio per
  protein, SILAC or TMT ratios); also for z-tests on other difference columns
  such as melting temperature shifts.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "fold_change_zscore.csv"
parameters:
  - name: input
    type: string
    description: Table with a log2 fold change (or ratio, or other difference) column; or a log2 intensity matrix together with group1_samples and group2_samples
    required: true
  - name: output
    type: string
    description: The input table with the z-score columns added (CSV)
    required: true
  - name: logfc_col
    type: string
    description: Column to z-score. Default - the first of log2FC, log2FoldChange, logFC that exists
  - name: ratio_is_linear
    type: boolean
    description: The column holds plain ratios (1 = no change), so log2 is taken first
    default: "false"
  - name: group1_samples
    type: string
    description: When there is no fold change column - reference sample columns of a log2 matrix, space-separated
  - name: group2_samples
    type: string
    description: When there is no fold change column - sample columns of the other group; log2FC = mean(group2) - mean(group1)
  - name: method
    type: enum
    values: ["mean_sd", "median_mad"]
    description: mean_sd = (x - mean) / SD; median_mad = robust, (x - median) / (1.4826 x MAD)
    default: "mean_sd"
  - name: z_threshold
    type: number
    description: Absolute z-score at or above which a protein is significant (1.96 is p 0.05, 2 is "two standard deviations", 2.58 is p 0.01)
    default: "1.96"
  - name: pvalue_col
    type: string
    description: An existing p-value column (e.g. from a t-test) used as a second cutoff
  - name: pvalue_threshold
    type: number
    description: With pvalue_col - that p-value must also be below this
    default: "0.05"
  - name: correction_method
    type: enum
    values: ["fdr_bh", "fdr_by", "bonferroni", "holm", "none"]
    description: Multiple-testing correction for the adj_p_value of the z-test
    default: "fdr_bh"
---

# z-score of fold changes

**Script**: `scripts/fold_change_zscore.py`

```bash
python scripts/fold_change_zscore.py --input ratios.csv --output z.csv --logfc_col log2FC
# robust scale, and also require the t-test p-value of the table
python scripts/fold_change_zscore.py --input deg.csv --output z.csv \
  --method median_mad --z_threshold 2 --pvalue_col p_value --pvalue_threshold 0.05
```

## What it does

1. Takes the fold change column (or computes log2FC = mean(group2) -
   mean(group1) from a log2 matrix; or takes log2 of plain ratios with
   `--ratio_is_linear`).
2. Centre and scale of all finite values: mean and sample SD (`mean_sd`), or
   median and 1.4826 x median absolute deviation (`median_mad`), which a few
   strongly changed proteins do not inflate.
3. `z_score` = (value - centre) / scale; `p_value` = 2 x P(Z > |z|) from the
   standard normal; `adj_p_value` by `--correction_method`.
4. `significant` = |z| >= `--z_threshold`, and, with `--pvalue_col`, that
   column below `--pvalue_threshold`.

## Output

The input table with these columns added: `z_score`, `p_value`, `adj_p_value`,
`padj` (same as adj_p_value, the name `deg-volcano-plot` reads), `significant`,
`direction` (Up, Down, NS). If the input already has a column of one of these
names it is kept as `<name>_input` (so an existing `p_value` becomes
`p_value_input`; `--pvalue_col p_value` still refers to it).

## What it does not do

- It is not a test with replicates: the p-value says how unusual a fold change
  is among the fold changes of this table, assuming most proteins do not
  change and the bulk is roughly normal. With replicates use
  `statistical-testing` or `deg-analysis`.
- No intensity-dependent scale (MaxQuant / Perseus "Significance B", which
  bins proteins by intensity) and no separate scale for up and down.
- `significant` uses the z cutoff, not `adj_p_value`; filter on `adj_p_value`
  afterwards if the paper used an FDR on the z-test.
