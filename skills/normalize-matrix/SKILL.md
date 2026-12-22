---
name: normalize-matrix
description: >
  Normalise the samples of a proteomics intensity matrix so they can be compared: median
  centring, mean centring, quantile normalisation, total-intensity (sum, total ion current,
  total peptide amount) scaling, scaling to the lowest sample's total, upper-quartile,
  median-of-ratios (DESeq size factors), column z-score, median-and-scale (MAD), Perseus width
  adjustment, a variance-stabilising normalisation (VSN-style generalised log), or expressing
  every protein relative to reference samples or channels. Use it after quantification and before
  statistics, for label-free intensities, TMT/iTRAQ reporter intensities or spectral counts.
  Reads a matrix with identifier columns and one numeric column per sample; writes the
  normalised matrix and a before/after box plot.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_normalized.csv"
  - "*_boxplot.png"
  - "*_boxplot_stats.csv"
parameters:
  - name: input
    type: string
    description: Intensity matrix (CSV, TSV or Excel) with identifier columns and one numeric column per sample
    required: true
  - name: output
    type: string
    description: Path of the normalised matrix (CSV)
    required: true
  - name: method
    type: enum
    values: ["median", "mean", "quantile", "sum", "sum-lowest", "upper-quartile", "median-of-ratios", "zscore", "median-mad", "width-adjustment", "vsn", "reference", "none"]
    description: >
      median, mean, upper-quartile: equalise that statistic across samples. sum: equal total
      intensity. sum-lowest: every total scaled down to the lowest sample's total. quantile: same
      distribution in every sample. median-of-ratios: DESeq size factors. zscore: each sample to
      mean 0, sd 1. median-mad: equal median and spread. width-adjustment: as in Perseus. vsn:
      variance-stabilising generalised log. reference: each protein relative to --reference_samples.
    default: "median"
  - name: log_space
    type: boolean
    description: Set when the values are already log-transformed (offsets are then added instead of factors multiplied)
    default: "false"
  - name: log_base
    type: number
    description: Base of the logarithm of the input when log_space is set
    default: "2"
  - name: target
    type: enum
    values: ["average", "unit"]
    description: >
      average: samples are brought to the average level of the samples, so the size of the numbers
      is kept. unit: the sample's median / mean / total becomes 1 (0 when logged), e.g. intensity
      as a fraction of the sample total, or log-ratios centred on zero.
    default: "average"
  - name: reference_samples
    type: string
    description: For method reference, the sample columns (one or several, comma-separated) every protein is divided by, e.g. a control pull-down, a reference channel or the lowest-temperature channel
  - name: zeros_as_missing
    type: boolean
    description: Read zeros as missing values
    default: "false"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: sample_columns
    type: string
    description: Sample columns, comma-separated, if not every numeric column outside id_columns is a sample
---

# Normalise a matrix

Makes the sample columns of an intensity matrix comparable. Missing values are skipped by every
method and stay missing.

```bash
python scripts/normalize_matrix.py --input log2.csv --output log2_normalized.csv --method median --log_space
python scripts/normalize_matrix.py --input raw.csv --output vsn_normalized.csv --method vsn
```

## Methods

| method | what it does |
|---|---|
| `median`, `upper-quartile` | Each sample is scaled so its median (75th percentile) equals the samples' average (`--target average`) or 1 (`--target unit`). |
| `sum` | Total-intensity normalisation: every sample gets the same summed intensity. With `--target unit` each value becomes its fraction of the sample total. |
| `sum-lowest` | Total-intensity normalisation in which every sample is scaled down to the smallest sample total. |
| `mean` | Mean centring. Unlogged: divide by the sample mean. Logged: subtract the mean of the logs. |
| `quantile` | Quantile normalisation (Bolstad 2003). Missing values and ties are handled as limma's `normalizeQuantiles` does. |
| `median-of-ratios` | DESeq size factors (Anders & Huber 2010): the median, over proteins seen in every sample, of the ratio to the protein's geometric mean. |
| `zscore` | Each sample: subtract its mean, divide by its standard deviation (n-1). |
| `median-mad` | "Median and scale": subtract the sample median, divide by its MAD (x1.4826); with `--target average` multiplied by the average MAD and moved to the average median. |
| `width-adjustment` | Perseus width adjustment: subtract the median, divide values above it by q3-q2 and values below it by q2-q1. |
| `vsn` | Variance-stabilising normalisation, see below. |
| `reference` | Each protein relative to the mean of `--reference_samples` (a ratio; a difference when logged). Proteins with no reference value become missing. |
| `none` | Nothing; only draws the box plot. |

`median`, `upper-quartile`, `sum` and `sum-lowest` measure the samples on the unlogged scale, so the
result is the same whether the matrix is normalised before or after the log (with `--log_space`
the factor is added as an offset). `mean`, `quantile`, `zscore`, `median-mad`, `width-adjustment`
work on the values as given, so say `--log_space` truthfully and log first if the paper did.

## The `vsn` method, and how it differs from the Bioconductor vsn package

It fits the model of Huber et al. 2002: `h_j(y) = arsinh(a_j + b_j*y)` with an offset `a_j` and a
scale `b_j` per sample, chosen by maximum profile likelihood (every protein has its own mean, all
share one variance), made robust by least trimmed squares (refit on the 90% of proteins with the
smallest residual variance, chosen within 10 intensity bands, up to 7 rounds). It needs unlogged
intensities; with `--log_space` the values are un-logged first. The result is on a generalised
log2 scale: `arsinh(a_j + b_j*y)/ln 2 - log2(2*geometric mean of b)`, close to log2 for strong
signals.

It was written from the paper, not ported from the package: the optimiser (L-BFGS-B), the start
values and the exact trimming rule are this script's own, there are no strata of features with
separate parameters and no fitting against a reference. Expect results close to `vsn2` /
`justvsn` but not identical, and it has not been checked against R on this machine.

## Output

- the normalised matrix (same columns as the input);
- `<output>_boxplot.png`: every sample before and after (unlogged values are drawn as log2);
- `<output>_boxplot_stats.csv`: the box numbers drawn (stage, sample, n, whiskers, quartiles, median).

The factors or offsets per sample are printed.

## What it does NOT do

- No log transformation (use `log2-transform`) and no imputation (use `impute-missing-values`).
- No loess / cyclic-loess, no median polish (MSstats summarisation), no normalisation to
  housekeeping proteins or spiked standards other than through `reference`.
- No spectral-count indices that need protein length or weight (NSAF, emPAI).
- Batches are not handled here: use `batch-correction`. Per-protein scaling (row z-score) is
  `zscore-scaling`.
