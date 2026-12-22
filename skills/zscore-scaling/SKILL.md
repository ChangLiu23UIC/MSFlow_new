---
name: zscore-scaling
description: >
  Scale each protein across its samples (row z-score, row mean or median centring, Pareto
  scaling, scaling each protein to its own maximum, min-max scaling) or each sample across its
  proteins (column z-score / standardisation, total-sum scaling per sample). Use it on a
  log-transformed matrix to prepare a heatmap, clustering or PCA, where proteins of very
  different abundance must be put on one scale; also to z-score any numeric columns such as
  fold changes. Reads a matrix with identifier columns and one numeric column per sample.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_scaled.csv"
parameters:
  - name: input
    type: string
    description: Matrix (CSV, TSV or Excel) with identifier columns and one numeric column per sample
    required: true
  - name: output
    type: string
    description: Path of the scaled matrix (CSV)
    required: true
  - name: method
    type: enum
    values: ["zscore", "mean-center", "median-center", "pareto", "max", "min-max", "sum"]
    description: >
      zscore: (x - mean) / sd. mean-center, median-center: subtract it. pareto: (x - mean) /
      sqrt(sd). max: divide by the maximum. min-max: (x - min) / (max - min), from 0 to 1.
      sum: divide by the total.
    default: "zscore"
  - name: axis
    type: enum
    values: ["row", "column"]
    description: "row: each protein across its samples (row z-score). column: each sample across its proteins (column standardisation, total-sum scaling per sample)"
    default: "row"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: sample_columns
    type: string
    description: Columns to scale, comma-separated, if not every numeric column outside id_columns
---

# Z-score and row scaling

Puts every protein (or every sample) on a common scale. Missing values are skipped when the
mean, standard deviation, minimum, maximum or sum is taken, and stay missing.

```bash
python scripts/zscore_scaling.py --input log2.csv --output log2_scaled.csv --method zscore --axis row
```

| method | `--axis row` (per protein) | `--axis column` (per sample) |
|---|---|---|
| `zscore` | row z-score: (x - mean) / sd | column standardisation |
| `mean-center`, `median-center` | subtract the protein's mean / median | subtract the sample's mean / median |
| `pareto` | Pareto scaling: (x - mean) / sqrt(sd) | same, per sample |
| `max` | each protein relative to its own maximum (highest = 1) | each sample relative to its maximum |
| `min-max` | 0 at the protein's lowest value, 1 at its highest | same, per sample |
| `sum` | each value as a share of the protein's total | total-sum scaling: share of the sample total |

The standard deviation is the sample one (n-1), as in R's `scale` and Perseus' Z-score. A row
(or column) with no spread - one value, or all the same - gets 0 for `zscore`, `pareto` and
`min-max`; with a zero maximum or sum it becomes missing for `max` and `sum`. Both are counted in
the printed lines.

## Output

The same table with the sample columns replaced by the scaled values.

## What it does NOT do

- It does not normalise samples against each other to remove loading differences: use
  `normalize-matrix` (median, quantile, total intensity, VSN) for that, before this step.
- No scaling within groups, no scaling to a control group (see `normalize-matrix --method reference`).
- No log transformation and no imputation; a scaled matrix is for display and clustering, not
  for fold changes or t-tests.
