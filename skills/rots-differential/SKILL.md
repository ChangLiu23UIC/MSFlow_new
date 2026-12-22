---
name: rots-differential
description: >
  ROTS, the reproducibility-optimised test statistic (Elo et al. 2008; Suomi
  et al. 2017, the ROTS R/Bioconductor package), for differential abundance
  between two groups. Use when a paper says "ROTS" or "reproducibility-optimized
  test statistic". Bootstrap resampling chooses the statistic
  d = |difference| / (a1 + a2 * standard error) whose top list is most
  reproducible; p-values and FDR come from permuted labels. Writes per-protein
  log2 fold change, ROTS statistic, p-value, FDR and significant flag.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "rots_results.csv"
  - "rots_parameters.csv"
parameters:
  - name: input
    type: string
    description: Matrix of log2 intensities, identifier columns plus one numeric column per sample
    required: true
  - name: output_dir
    type: string
    description: Folder for the results table and the chosen parameters
    required: true
  - name: group1_samples
    type: string
    description: Sample columns of the first (reference, control) group, space-separated
    required: true
  - name: group2_samples
    type: string
    description: Sample columns of the second (treated) group, space-separated
    required: true
  - name: paired
    type: boolean
    description: Paired design; the two groups list the same subjects in the same order
    default: "false"
  - name: n_bootstrap
    type: integer
    description: Number of pairs of bootstrap datasets and of permuted datasets (B in the ROTS package)
    default: "1000"
  - name: max_top_list
    type: integer
    description: Largest top-list size tried (K in the ROTS package). Default is a quarter of the proteins.
  - name: fdr
    type: number
    description: FDR at or below which a protein is significant
    default: "0.05"
  - name: id_columns
    type: string
    description: Identifier columns to carry into the results, space-separated; those that exist are used
    default: "Protein Gene"
  - name: seed
    type: integer
    description: Seed of the bootstrap and the permutations
    default: "0"
---

# ROTS: reproducibility-optimised test statistic

Compares two groups of a log2 intensity matrix with a t-like statistic whose form is
learned from the data. The input must already be log2 and normalised.

```bash
python scripts/rots_differential.py --input log2_matrix.csv --output_dir out \
  --group1_samples ctrl_1 ctrl_2 ctrl_3 --group2_samples kd_1 kd_2 kd_3 \
  --n_bootstrap 1000 --fdr 0.05
```

## What it computes

1. Statistic family: `d = |mean2 - mean1| / (a1 + a2 * se)`, `se` the pooled standard
   error of the difference (of the pair differences with `--paired`). Candidates are the
   package's grid: `a2 = 1` with `a1` from 0 to 5 (81 values; `a1 = 0` is the ordinary
   t-statistic), and `a1 = 1, a2 = 0` (the plain fold change).
2. `n_bootstrap` pairs of bootstrap datasets (samples drawn with replacement within each
   group). For every candidate and every top-list size N, the reproducibility R is the
   average share of the top-N proteins that the two datasets of a pair have in common.
   R0 is the same for pairs of datasets with permuted labels.
3. The candidate and N with the largest `Z = (R - R0) / sd(R)` are chosen.
4. With that statistic on the real data: `pvalue` is the share of all permuted statistics
   at or above the protein's; the FDR is, for each protein, the median over the permuted
   datasets of (permuted at or above it) / (observed at or above it), made monotone.

## Output

`rots_results.csv`, sorted by FDR: the identifier columns, then `log2FC` (group 2 minus
group 1), `mean_group1`, `mean_group2`, `rots_statistic` (signed), `pvalue`, `q_value`
(the ROTS FDR), `significant` (`q_value <= fdr`), `direction`. `deg-volcano-plot` reads it.

`rots_parameters.csv`: one row with the chosen `a1`, `a2`, `top_list_size`, its
`reproducibility`, `null_reproducibility` and `z_score`, and the `n_bootstrap`, `paired`
and `seed` used. A `z_score` below about 2 means the top list is hardly more reproducible
than chance and the result should not be trusted.

## Details and differences from the R package

- Time grows with proteins x `n_bootstrap`: 5 s for 3000 proteins and 100 pairs on a
  desktop, so roughly 45 s for the default 1000.
- The random numbers are numpy's, so the same seed does not reproduce an R run; the
  chosen a1 and top-list size can differ between seeds and from R, as they do between R
  runs.
- A bootstrap draw that picks one sample every time within a group is redrawn, since its
  variance would be zero.
- As in the package, the smallest p-value and FDR can be exactly 0.
- Empty cells are skipped; a protein needs two values in each group (two complete pairs
  with `--paired`) to be tested.
- Two groups only: the package's multi-group, time-series and censored-survival modes are
  not covered.

## What it does not do

- No normalisation, imputation or log transform.
- For limma use `limma-differential-expression`; for a t-test with s0 and permutation FDR
  (Perseus) use `permutation-fdr-test`.
