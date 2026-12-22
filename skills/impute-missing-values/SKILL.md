---
name: impute-missing-values
description: >
  Impute (fill in) the missing values of a proteomics intensity matrix by a chosen method:
  Perseus-style random draws from a down-shifted normal distribution (width 0.3, down-shift
  1.8), the minimum or a fraction of the minimum (half-minimum, 75% of the lowest value, lowest
  observed intensity), a fixed value or zero, the mean or median, kNN, QRILC (left-censored
  data), or a probabilistic-PCA imputation used in place of BPCA. Use it on a log-transformed
  matrix before statistics, PCA or clustering. Can impute only where a group has enough valid
  values, write several imputations with different seeds (multiple imputation), and write a mask
  of the imputed cells. For the simple half-of-sample-minimum fill alone, zero-filling does the same.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_imputed.csv"
  - "*_imputed_mask.csv"
  - "*_imputed_rep*.csv"
parameters:
  - name: input
    type: string
    description: Matrix (CSV, TSV or Excel) with identifier columns and one numeric column per sample; log-transformed for normal and qrilc
    required: true
  - name: output
    type: string
    description: Path of the imputed matrix (CSV)
    required: true
  - name: method
    type: enum
    values: ["normal", "min", "low-percentile", "fixed", "mean", "median", "knn", "qrilc", "ppca"]
    description: >
      normal: Perseus down-shifted normal. min: the minimum times --fraction. low-percentile: mean
      of the lowest values. fixed: --value (0 for zero imputation). mean, median: of the protein,
      the sample or the protein's group. knn: k nearest proteins. qrilc: quantile regression for
      left-censored data. ppca: probabilistic PCA (stands in for bpca).
    default: "normal"
  - name: scope
    type: enum
    values: ["default", "sample", "protein", "group", "matrix"]
    description: >
      What the numbers are taken from. normal and low-percentile: sample (default) or matrix.
      min: sample (default), protein or matrix. mean and median: protein (default), sample, or
      group (the protein's valid values in the same group, needs group_dict).
    default: "default"
  - name: width
    type: number
    description: "normal: standard deviation of the draws as a fraction of the sd of the valid values"
    default: "0.3"
  - name: shift
    type: number
    description: "normal: how many standard deviations below the mean the draws are centred"
    default: "1.8"
  - name: fraction
    type: number
    description: "min: the fill is this fraction of the minimum (1 = lowest observed value, 0.5 = half-minimum, 0.75 = 75% of the lowest)"
    default: "1.0"
  - name: percentile
    type: number
    description: "low-percentile: fill with the mean of the values at or below this percentile"
    default: "1.0"
  - name: value
    type: number
    description: "fixed: the value written into every missing cell"
    default: "0"
  - name: k
    type: integer
    description: "knn: number of neighbouring proteins"
    default: "10"
  - name: tune_sigma
    type: number
    description: "qrilc: multiplies the standard deviation of the fitted distribution"
    default: "1.0"
  - name: n_components
    type: integer
    description: "ppca: number of components (fewer than the number of samples)"
    default: "2"
  - name: group_dict
    type: string
    description: 'Groups of samples as JSON, {"control": ["s1","s2"], "treated": ["s3","s4"]}; needed for scope group and min_valid_in_group'
  - name: min_valid_in_group
    type: integer
    description: Fill a protein's gaps in a group only if that group has at least this many valid values for the protein; other gaps stay missing
    default: "0"
  - name: repeats
    type: integer
    description: Write this many imputations, each with its own seed (seed, seed+1, ...), for multiple-imputation workflows; normal and qrilc only
    default: "1"
  - name: write_mask
    type: boolean
    description: Also write a table marking the imputed cells (True) beside the output
    default: "false"
  - name: zeros_as_missing
    type: boolean
    description: Read zeros as missing values
    default: "false"
  - name: seed
    type: integer
    description: Seed of the random draws (normal, qrilc) and of the ppca start
    default: "0"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: sample_columns
    type: string
    description: Sample columns, comma-separated, if not every numeric column outside id_columns is a sample
---

# Impute missing values

Fills the empty cells of the sample columns. Run it on log-transformed intensities (the `normal`
and `qrilc` methods assume a roughly normal distribution and warn when the values look unlogged).

```bash
python scripts/impute_missing_values.py --input log2.csv --output log2_imputed.csv --method normal
python scripts/impute_missing_values.py --input log2.csv --output log2_imputed.csv --method knn --k 10 --write_mask
```

## Methods

| method | what it does |
|---|---|
| `normal` | Perseus "replace missing values from normal distribution": draws from a normal with mean `mean - shift*sd` and sd `width*sd` of the valid values, per sample (`--scope sample`, Perseus' "separately for each column") or of the whole matrix (`--scope matrix`). Defaults 0.3 and 1.8. |
| `min` | The lowest valid value of the sample, the protein or the matrix, times `--fraction`. A fraction other than 1 only makes sense on unlogged values. |
| `low-percentile` | The mean of the values at or below `--percentile` of the sample (or matrix). |
| `fixed` | `--value` everywhere (0 for zero imputation). |
| `mean`, `median` | Of the protein's valid values (default), of the sample, or of the protein's valid values within the same group (`--scope group`: "mean of the available replicates"). |
| `knn` | For each protein, the k proteins nearest to it (Euclidean distance over the samples both have); a gap is filled with the mean of those neighbours that have a value in that sample. scikit-learn `KNNImputer` with proteins as rows, as `impute.knn` treats them; it does not reproduce `impute.knn`'s rule of switching to the row mean when more than half a row is missing or its clustering of large tables. |
| `qrilc` | QRILC (Lazar et al. 2016), following `imputeLCMD::impute.QRILC`: per sample, a line is fitted through the quantiles of the observed values against normal quantiles starting at the missing fraction; its intercept and slope are the mean and sd of the full distribution; gaps are drawn from that normal truncated above at the censoring point. Differences: draws come from scipy's truncated normal, not a Gibbs sampler, so the numbers differ from R's for the same seed; and the fitted slope times `--tune_sigma` is used as the standard deviation, as the method is described, whereas to our reading imputeLCMD passes it to `rtmvnorm` where a variance is expected. |
| `ppca` | Probabilistic PCA (Tipping & Bishop 1999) fitted by EM over the observed cells, proteins as observations and samples as variables; a gap gets its expected value. **This is not BPCA** (Oba et al. 2003, `pcaMethods::pca(method="bpca")`): BPCA puts a prior on the components that switches unneeded ones off (so the number of components matters less) and is fitted by variational Bayes. Here the number of components is fixed by `--n_components` and there is no such prior. For well-determined low-rank data the two give similar fills; they are not interchangeable to the last digit. |

## Options

- `--group_dict` with `--min_valid_in_group N`: a protein's gaps in a group are filled only if
  the group has at least N valid values for it. Other gaps stay missing (and are counted).
- `--repeats N`: for `normal` and `qrilc`, writes N imputations: the output itself (seed) and
  `<output>_rep2.csv` ... `<output>_repN.csv` (seed+1, ...). Run the test on each and combine
  them yourself (for example "significant in at least 60 of 100 imputations").
- `--write_mask`: `<output>_mask.csv` with the identifier columns and True where a cell was imputed.
- `--zeros_as_missing`: zeros are gaps.

Proteins with no value at all stay missing under `knn`, `ppca`, and the per-protein scopes.

## What it does NOT do

- No BPCA proper, no MinDet/MinProb by name (use `min` or `normal`), no random forest, SVD or
  MLE imputation, no mixed MAR/MNAR imputation.
- No requantification of raw data (match between runs, TRIC) — that happens at quantification.
- It does not filter: remove proteins with too few values first with `filter-valid-values`.
- It does not combine the repeated imputations or the tests run on them.
- `zero-filling` remains the one-step "half of each sample's minimum" fill; the same is
  `--method min --fraction 0.5` here.
