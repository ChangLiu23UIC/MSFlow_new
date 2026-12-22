---
name: permutation-fdr-test
description: >
  Perseus-style two-sample t-test with the s0 fudge factor and permutation-based
  FDR (SAM, Tusher et al. 2001), or a multi-group ANOVA with permutation-based
  FDR. Use when a paper says "permutation-based FDR", "Perseus volcano plot",
  "s0 = 0.1", "FDR 0.05 with 250 randomizations", "significance analysis of
  microarrays (SAM)" or shows a volcano plot with curved significance lines.
  Student or Welch, paired or unpaired. Writes per-protein log2 difference,
  -log10 p, q-value and significant flag, and the coordinates of the curved
  significance line for a volcano plot.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "permutation_fdr_results.csv"
  - "significance_curve.csv"
parameters:
  - name: input
    type: string
    description: Matrix of log2 intensities, identifier columns plus one numeric column per sample
    required: true
  - name: output_dir
    type: string
    description: Folder for the results table and the significance curve
    required: true
  - name: group1_samples
    type: string
    description: Sample columns of the first (reference, control) group, space-separated. Two-group test only.
  - name: group2_samples
    type: string
    description: Sample columns of the second (treated) group, space-separated. Two-group test only.
  - name: group_dict
    type: string
    description: >
      Groups as JSON, {"control": ["s1","s2"], "treated": ["s3","s4"]}, instead of
      group1_samples and group2_samples. Two groups give the t-test (second minus
      first); three or more give the ANOVA.
  - name: test
    type: enum
    values: ["student", "welch"]
    description: Equal-variance (Student, the Perseus default) or unequal-variance (Welch) t-test
    default: "student"
  - name: paired
    type: boolean
    description: Paired t-test; the two groups list the same subjects in the same order
    default: "false"
  - name: s0
    type: number
    description: Fudge factor added to the standard error; 0 is a plain t-test, larger values demand a larger fold change
    default: "0.1"
  - name: fdr
    type: number
    description: Permutation-based FDR (q-value) at or below which a protein is significant
    default: "0.05"
  - name: n_permutations
    type: integer
    description: Number of label permutations (randomizations)
    default: "250"
  - name: include_observed
    type: boolean
    description: Count the observed labelling among the permutations, as SAM does
    default: "false"
  - name: min_valid
    type: integer
    description: Values a protein needs in every group to be tested (2 or more)
    default: "2"
  - name: id_columns
    type: string
    description: Identifier columns to carry into the results, space-separated; those that exist are used
    default: "Protein Gene"
  - name: seed
    type: integer
    description: Seed of the random permutations
    default: "0"
---

# t-test or ANOVA with s0 and permutation-based FDR (Perseus, SAM)

Tests every protein of a log2 intensity matrix between two groups (t-test) or across
three or more (ANOVA), and controls the false discovery rate by permuting the sample
labels, the way Perseus and SAM do. The input must already be log2; the test does not
transform it.

```bash
python scripts/permutation_fdr_test.py --input log2_matrix.csv --output_dir out \
  --group1_samples ctrl_1 ctrl_2 ctrl_3 --group2_samples kd_1 kd_2 kd_3 \
  --s0 0.1 --fdr 0.05 --n_permutations 250
```

## What it computes

- Two groups: `d = (mean2 - mean1) / (se + s0)`, where `se` is the standard error of the
  difference (pooled for `student`, per-group for `welch`, of the pair differences with
  `--paired`). `log2FC` is the second group minus the first.
- Three or more groups: SAM's multiclass statistic `d = r / (s + s0)`, which for `s0 = 0`
  orders proteins exactly as the one-way ANOVA F statistic does.
- The labels are permuted `n_permutations` times (pairs are swapped within subject for
  `--paired`). When the design has no more distinct relabellings than that (20 for 3 vs 3,
  70 for 4 vs 4), every one is used once and the result does not depend on the seed.
- q-value of a protein: over every cutoff on |d| that still calls it, the smallest
  (permuted |d| at or above the cutoff, per permutation) / (observed |d| at or above it).
  `significant` is `q_value <= fdr`.
- `pvalue` and `neg_log10_p` are the ordinary t-test (or F-test) p-value without s0, which
  is what a Perseus volcano plot has on its y axis.

## Output

`permutation_fdr_results.csv`, sorted by q-value: the identifier columns, then

| Column | Meaning |
|--------|---------|
| `log2FC` | mean of group 2 minus mean of group 1 (two groups) |
| `mean_group1`, `mean_group2` | group means (`mean_<group>` for the ANOVA) |
| `t_statistic` / `F_statistic` | the ordinary statistic |
| `d_statistic` | the statistic with s0 that the FDR is based on |
| `df`, `pvalue`, `neg_log10_p` | degrees of freedom and ordinary p-value |
| `q_value`, `significant`, `direction` | permutation FDR, the call, Up/Down |

`significance_curve.csv` (two groups only): columns `log2FC`, `neg_log10_p`, `side`
(`left`/`right`). These are points of the line `|d| = cutoff`, where the cutoff is the
smallest |d| among the significant proteins; plot them over `log2FC` against
`neg_log10_p` to get the curved Perseus lines. With `s0 = 0` the line is horizontal.
The file has no rows when nothing is significant.

`deg-volcano-plot` reads the results table (it takes `q_value` as the adjusted p-value).

## Where it differs from Perseus and SAM

- A relabelling that reproduces the observed grouping (or swaps two equal groups) gives
  the observed statistics again. It is left out, because counting it puts a floor under
  the FDR (2/20 = 0.1 for 3 vs 3). `--include_observed` counts it, as SAM's `samr` does.
  Perseus does not document which it does, so counts near the threshold can differ.
- SAM multiplies the FDR by an estimate of the share of unchanged proteins (pi0); this
  skill, like Perseus, does not.
- With Welch's test or missing values the degrees of freedom differ between proteins; the
  curve is drawn for their median, so a protein can sit slightly on the other side of it.
  `significant` in the table is the exact call.
- How Perseus puts s0 into its ANOVA is not published; SAM's multiclass form is used.
- Empty cells are skipped per protein. A protein with fewer than `min_valid` values in a
  group is not tested and gets empty statistics.

## What it does not do

- No imputation, normalisation or log transform (use those skills first).
- No one-sided test, no "preserve grouping" permutations for nested designs.
- It does not draw the plot.
- For limma's moderated t-test use `limma-differential-expression`; for Benjamini-Hochberg
  or Storey q-values on an existing p-value column use `qvalue-correction`.
