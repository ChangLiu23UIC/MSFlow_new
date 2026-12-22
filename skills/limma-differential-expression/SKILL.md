---
name: limma-differential-expression
description: >
  limma moderated t-test (empirical Bayes, eBayes, Smyth 2004) for differential
  abundance between any number of groups, with a list of contrasts such as
  "treated-control" and an optional pairing or batch factor in the design.
  Use when a paper says "limma", "moderated t-test", "empirical Bayes
  moderated statistics", "eBayes", "lmFit" or "DEP". Writes per-protein log2
  fold change, moderated t, p-value and Benjamini-Hochberg adjusted p-value for
  every contrast. Runs in Python; R is not needed.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "limma_results.csv"
  - "limma_*.csv"
parameters:
  - name: input
    type: string
    description: Matrix of log2 intensities, identifier columns plus one numeric column per sample
    required: true
  - name: output_dir
    type: string
    description: Folder for the result tables
    required: true
  - name: group_dict
    type: string
    description: >
      Groups as JSON mapping each group name to its sample columns,
      {"control": ["s1","s2","s3"], "treated": ["s4","s5","s6"]}. Two or more groups.
    required: true
  - name: contrasts
    type: string
    description: >
      Comparisons as "treated-control" (first minus second), several separated by commas.
      Default: every group against the first group of group_dict.
  - name: block_dict
    type: string
    description: >
      Pairing or batch factor as JSON mapping each block (patient, batch, TMT plex) to its
      sample columns, {"patient1": ["s1","s4"], "patient2": ["s2","s5"]}. Makes the test paired.
  - name: padj_threshold
    type: number
    description: Adjusted p-value below which a protein is significant
    default: "0.05"
  - name: fc_threshold
    type: number
    description: Absolute log2 fold change a significant protein must also reach (0 = no fold-change filter)
    default: "0.0"
  - name: prior_df
    type: number
    description: Fix the prior degrees of freedom instead of estimating them (0 gives the ordinary t-test)
  - name: prior_variance
    type: number
    description: Fix the prior variance instead of estimating it
  - name: id_columns
    type: string
    description: Identifier columns to carry into the results, space-separated; those that exist are used
    default: "Protein Gene"
---

# limma moderated t-test

Fits a linear model to every protein of a log2 intensity matrix and tests contrasts
between group means with limma's empirical Bayes moderated t-statistic. The input must
already be log2 (and normalised, if the paper normalised).

```bash
python scripts/limma_differential_expression.py --input log2_matrix.csv --output_dir out \
  --group_dict '{"control": ["c1","c2","c3"], "treated": ["t1","t2","t3"]}' \
  --contrasts treated-control
```

Three groups, two comparisons, samples paired by patient:

```bash
python scripts/limma_differential_expression.py --input log2_matrix.csv --output_dir out \
  --group_dict '{"healthy": ["h1","h2"], "mild": ["m1","m2"], "severe": ["s1","s2"]}' \
  --contrasts "mild-healthy,severe-healthy" \
  --block_dict '{"batch1": ["h1","m1","s1"], "batch2": ["h2","m2","s2"]}'
```

## What it computes

1. Design: one coefficient per group (its mean), plus one per block after the first when
   `block_dict` is given (the same as `~ 0 + group + block` in R).
2. Least squares per protein on the samples it has values for (`lmFit`); a contrast a
   protein's samples cannot estimate (a whole group missing) is left empty.
3. Prior degrees of freedom `d0` and prior variance `s0^2` from the residual variances, as
   limma's `fitFDist`; posterior variance `(d0*s0^2 + d*s^2) / (d0 + d)`; moderated t with
   `d0 + d` degrees of freedom (`eBayes`). The fitted prior is printed.
4. Benjamini-Hochberg adjustment within each contrast (`topTable`).

## Output

`limma_results.csv`: every contrast, one after another, sorted by p-value within a
contrast. With more than one contrast, each is also written on its own as
`limma_<A>_vs_<B>.csv`, ready for `deg-volcano-plot`.

| Column | Meaning |
|--------|---------|
| identifier columns | as in the input |
| `contrast` | e.g. `treated-control` |
| `log2FC` | first group minus second (limma's logFC) |
| `AveExpr` | mean log2 intensity over all samples |
| `t` | moderated t |
| `pvalue`, `padj` | p-value and Benjamini-Hochberg adjusted p-value |
| `significant` | `padj < padj_threshold` and `abs(log2FC) >= fc_threshold` |
| `direction` | Up / Down |
| `sigma`, `s2_post`, `df_total` | residual sd, posterior variance, total degrees of freedom |

The names `log2FC`, `pvalue`, `padj`, `significant`, `direction` are those of `deg-analysis`.

## Where it differs from the R package

- No intensity trend (`eBayes(trend=TRUE)`) and no robust prior (`robust=TRUE`).
- No B-statistic (log odds) and no moderated F-test across contrasts.
- Contrasts are differences of two group means only; no interactions or weighted
  combinations.
- Blocks are a fixed effect in the design; `duplicateCorrelation` (a random effect) is not
  available.
- No array or observation weights, so no `voom` and no `arrayWeights`.

## What it does not do

- No normalisation, imputation or log transform (use those skills first).
- For Storey q-values instead of Benjamini-Hochberg, pass the result to
  `qvalue-correction` with `--group_column contrast`.
- For a plain Welch t-test of two groups use `deg-analysis`; for a t-test with s0 and
  permutation FDR (Perseus) use `permutation-fdr-test`.
