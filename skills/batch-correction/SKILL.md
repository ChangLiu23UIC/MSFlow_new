---
name: batch-correction
description: >
  Remove batch effects from a log-transformed proteomics intensity matrix: ComBat (parametric
  empirical Bayes batch-effect correction, as in sva), a linear-model removal of the batch term
  that keeps a group factor (like limma removeBatchEffect), or centring each protein on its
  batch mean or median. Use it when samples were prepared or measured in several batches, runs,
  plexes or sites and batch is a known nuisance factor, after normalisation and before PCA,
  clustering or heatmaps. Batches come from a JSON mapping or a sample-annotation table; writes
  the corrected matrix and a PCA of the samples before and after.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_batch_corrected.csv"
  - "*_pca.png"
  - "*_pca_stats.csv"
  - "batch_correction_log.txt"
parameters:
  - name: input
    type: string
    description: Log-transformed intensity matrix (CSV, TSV or Excel) with identifier columns and one numeric column per sample
    required: true
  - name: output
    type: string
    description: Path of the batch-corrected matrix (CSV)
    required: true
  - name: batch_map
    type: string
    description: 'Batch of each sample as JSON, {"s1": "b1", "s2": "b1", "s3": "b2"} or {"b1": ["s1","s2"], "b2": ["s3","s4"]}; required unless input_annotation is given'
  - name: method
    type: enum
    values: ["combat", "limma", "mean-center", "median-center"]
    description: >
      combat: empirical Bayes adjustment of batch mean and variance. limma: subtract the batch
      term of a linear model. mean-center, median-center: centre each protein within each batch.
    default: "combat"
  - name: condition_map
    type: string
    description: 'Biological group of each sample as JSON, in either form of batch_map; its differences are kept by combat and limma'
  - name: input_annotation
    type: string
    description: Instead of the JSON maps, a sample-annotation table with one row per sample (columns named by sample_column, batch_column, group_column)
  - name: sample_column
    type: string
    description: Column of the annotation table holding the sample column names
    default: "Sample"
  - name: batch_column
    type: string
    description: Column of the annotation table holding the batch
    default: "Batch"
  - name: group_column
    type: string
    description: Column of the annotation table holding the biological group to keep
  - name: mean_only
    type: boolean
    description: "combat: adjust batch means only, not variances (needed when a batch has a single sample)"
    default: "false"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated; those that exist are used
    default: "Protein Gene"
---

# Batch correction

Takes the differences between batches out of a log-intensity matrix. Only the columns that have
a batch are changed; missing values stay missing.

```bash
python scripts/batch_correction.py --input log2.csv --output log2_batch_corrected.csv \
  --batch_map '{"b1": ["S1","S2","S3"], "b2": ["S4","S5","S6"]}' \
  --condition_map '{"case": ["S1","S2","S4"], "ctrl": ["S3","S5","S6"]}' --method combat
```

## Methods

| method | what it does |
|---|---|
| `combat` | ComBat with a parametric prior (Johnson, Li & Rabinovic 2007), following the steps of `sva::ComBat`: per protein a model with batch and group terms; the data are standardised; each batch's shift and scale are shrunk towards the batch-wide prior (normal for the shift, inverse gamma for the variance, both set by moments) by the iterative EB solution (convergence 1e-4); the adjusted data are put back on the original scale. `--mean_only` adjusts the shift alone. |
| `limma` | Per protein: value ~ intercept + group + batch, batch effects coded to sum to zero; the fitted batch part is subtracted. The same arithmetic as `limma::removeBatchEffect(x, batch, design=model.matrix(~group))`. |
| `mean-center`, `median-center` | Each protein minus its mean (median) in the batch, plus the mean of its batch means, so the protein keeps its level. Without groups `mean-center` and `limma` give the same result. Groups are not protected. |

Give the groups (`--condition_map` or `--group_column`) whenever groups are not spread evenly
over the batches, otherwise real group differences are removed with the batch. If a group lies
wholly inside batches that hold no other group, batch and group cannot be separated and the
script stops with that message.

## Where `combat` differs from sva::ComBat

- Parametric prior only (no non-parametric option), no reference batch, one batch factor, and
  the only covariate is the group.
- Missing values: a protein is adjusted only if it has two or more values (one with
  `--mean_only`) and some spread in every batch; the others are **left as they were** and
  counted in the log; sva treats such proteins differently. The pooled variance of a
  protein with gaps is the mean squared residual over its valid values.
- The convergence check uses absolute values in its denominator.
- Not checked against R on this machine (R is not installed); the tests check the properties
  the method must have and exact agreement of the other methods with ordinary least squares.

`limma` fits each protein on the samples it has values in; a protein seen in one batch only, or
whose batches and groups cannot be told apart among its valid samples, is left as it was.

## Output

- the corrected matrix (same columns as the input);
- `<output>_pca.png`: PCA of the samples before and after (proteins with a value in every
  sample, centred per protein; colour = batch, marker = group), and `<output>_pca_stats.csv`
  with the plotted coordinates and the variance each component explains;
- `batch_correction_log.txt`: method, batch sizes, groups, ComBat priors, rows adjusted and left.

## What it does NOT do

- It does not find unknown batches (no SVA / RUV surrogate variables).
- No quantile normalisation between datasets (`normalize-matrix --method quantile`), no
  internal-reference-scaling (IRS) of TMT plexes (see `tmt-irs-normalization`), no QC-sample drift correction.
- The corrected matrix is for visualisation and clustering. For differential testing put batch
  in the model of the test instead; testing on corrected data
  overstates significance.
- "Batches analysed separately" is not a correction: run the analysis once per batch instead.
