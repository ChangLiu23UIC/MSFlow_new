---
name: spectral-count-test
description: >
  Differential test between two groups on a table of spectral counts (PSM
  counts, MS/MS counts per protein): normalisation by total count or NSAF, then
  a negative-binomial GLM likelihood-ratio test per protein (the model edgeR
  fits, without edgeR's dispersion shrinkage), Fisher's exact test or G-test on
  pooled counts, a t-test on normalised counts with a fold-change floor (T-fold
  style, as PatternLab's TFold), or a fold-change cutoff alone. Use for
  label-free quantification by spectral counting, AP-MS bait versus control
  counts, or when a paper names edgeR, TFold, NSAF or spectral count ratios.
  Not for intensities.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "spectral_count_test.csv"
  - "*.csv"
parameters:
  - name: input
    type: string
    description: Spectral count table, one row per protein and one column of raw counts per sample
    required: true
  - name: output
    type: string
    description: Results table (CSV)
    required: true
  - name: group1_samples
    type: string
    description: Count columns of group 1, the reference (e.g. control), space-separated
    required: true
  - name: group2_samples
    type: string
    description: Count columns of group 2, space-separated; log2FC is group 2 over group 1
    required: true
  - name: method
    type: enum
    values: ["nb_glm", "fisher", "g_test", "tfold", "fold_change"]
    description: nb_glm = negative-binomial GLM likelihood-ratio test (edgeR-like); fisher = Fisher's exact on pooled counts; g_test = G-test on pooled counts; tfold = t-test on normalised counts plus fold change; fold_change = fold change cutoff only, no test
    default: "nb_glm"
  - name: normalization
    type: enum
    values: ["total", "nsaf", "none"]
    description: total = divide by each sample's total count; nsaf = normalised spectral abundance factor (needs length_col); none
    default: "total"
  - name: length_col
    type: string
    description: For nsaf - the column with each protein's length in amino acids
  - name: dispersion
    type: enum
    values: ["common", "per_protein"]
    description: nb_glm - one dispersion shared by all proteins, or each protein's own estimate (noisy with few replicates)
    default: "common"
  - name: equal_var
    type: boolean
    description: tfold - Student's t-test in place of Welch's
    default: "false"
  - name: fc_threshold
    type: number
    description: Absolute log2 fold change needed to be significant
    default: "1.0"
  - name: padj_threshold
    type: number
    description: Adjusted p-value needed to be significant
    default: "0.05"
  - name: correction_method
    type: enum
    values: ["fdr_bh", "fdr_by", "bonferroni", "holm", "none"]
    description: Multiple-testing correction
    default: "fdr_bh"
  - name: min_count
    type: number
    description: Proteins with fewer counts than this, summed over all samples, are not tested
    default: "1"
  - name: pseudocount
    type: number
    description: Added to every count before normalising, for the fold change only, so a protein absent from one group has a finite log2FC
    default: "0.5"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: output_normalized
    type: string
    description: Also write the normalised count matrix (total-normalised counts or NSAF) to this CSV
---

# Differential test on spectral counts

**Script**: `scripts/spectral_count_test.py`

```bash
python scripts/spectral_count_test.py --input counts.csv --output sc.csv \
  --group1_samples ctrl1 ctrl2 ctrl3 --group2_samples trt1 trt2 trt3

# NSAF, then t-test with a 2-fold floor
python scripts/spectral_count_test.py --input counts.csv --output sc.csv \
  --group1_samples ctrl1 ctrl2 ctrl3 --group2_samples trt1 trt2 trt3 \
  --method tfold --normalization nsaf --length_col Length
```

## Normalisation

- `total`: counts / sample total x mean total.
- `nsaf`: (count / length) / sum over proteins of (count / length), per sample.
- `none`.

Empty cells count as 0.

## Methods

- **`nb_glm`** (default; needs 2 or more samples per group and whole-number
  counts). For each protein a negative-binomial GLM with log link is fitted to
  the raw counts with statsmodels, the normalisation entering as an offset
  (log of the sample total, or of the NSAF denominator), and the model with a
  group term is compared with the model without by a likelihood-ratio test
  (chi-squared, 1 df). The dispersion is estimated first by Cox-Reid adjusted
  profile likelihood: `common` = one value for all proteins (as edgeR's common
  dispersion), `per_protein` = each protein's own.
  **This is not edgeR.** edgeR shrinks per-protein dispersions toward a trend by
  empirical Bayes and normalises by TMM; neither is done here. With the common
  dispersion, proteins more variable than average get p-values that are too
  small and less variable ones too large; with per-protein dispersions and few
  replicates the estimates are noisy and the test is liberal. Total-count
  normalisation is also distorted when many abundant proteins change in one
  direction. Expect p-values close to, not equal to, edgeR's.
- **`fisher`**, **`g_test`**: counts are summed over the replicates of each
  group and the 2x2 table (this protein / all other counts) x (group 1 / group
  2) is tested by Fisher's exact test or the G (likelihood-ratio) statistic.
  Works without replicates. Because pooling ignores the variation between
  replicates, the p-values are too small when replicates differ biologically.
- **`tfold`**: Welch's t-test (Student's with `--equal_var`) on the normalised
  counts, and a protein must also pass `--fc_threshold`. This is the idea of
  PatternLab's TFold; PatternLab's fold cutoff that tightens with the p-value
  (F-stringency) and its low-count L-stringency filter are not reproduced.
- **`fold_change`**: no test; significant = fold change beyond the cutoff
  (for "ratio of spectral counts versus control" analyses).

`log2FC` = log2(mean normalised count of group 2 / group 1) with
`--pseudocount` added to the raw counts first. `significant` = adjusted p <
`--padj_threshold` and |log2FC| >= `--fc_threshold`.

## Output

One CSV: identifier columns, `count_group1`, `count_group2` (raw sums),
`mean_group1`, `mean_group2` (normalised), `log2FC`, `statistic` (likelihood
ratio, odds ratio, G or t), `p_value`, `adj_p_value`, `padj` (same numbers, the
name `deg-volcano-plot` reads), `dispersion` (nb_glm), `significant`,
`direction` (Up = higher in group 2, Down, NS). With `--output_normalized` the
normalised matrix as well.

## What it does not do

- No edgeR dispersion shrinkage, no TMM, no quasi-likelihood F-test, no
  designs beyond two groups (no batch or pairing term).
- No SAINT, no QSpec, no PatternLab TFold stringency optimisation.
- Not for intensity or LFQ values: use `statistical-testing`, `deg-analysis`
  or `limma-differential-expression` on log2 intensities.
