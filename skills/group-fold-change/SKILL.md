---
name: group-fold-change
description: >
  Average the replicates of each sample group (mean or median, with SD, CV and number of valid
  values) and compute the fold change between groups as a ratio of group means or medians, with
  no statistical test. Use when a paper reports "fold change as ratio of group means", "log2 fold
  change from group medians", "technical replicates were averaged", "fold change relative to
  control / to time zero", "per cent remaining relative to the first time point", or averages
  replicate ratios in log space. Several comparisons ("A vs B") are allowed.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "group_fold_change.csv"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample
    required: true
  - name: output
    type: string
    description: Output table (CSV)
    required: true
  - name: group_dict
    type: string
    description: 'JSON map of group name to its sample columns, e.g. {"control": ["s1","s2"], "treated": ["s3","s4"]}'
    required: true
  - name: comparisons
    type: string
    description: Fold changes to compute, each written "A vs B" (A divided by B) with group names, several separated by commas
  - name: reference_group
    type: string
    description: Compare every other group with this group (adds "X vs reference" for each)
  - name: id_columns
    type: string
    description: Identifier columns to keep, space-separated (those that exist are used)
    default: "Protein Gene"
  - name: center
    type: enum
    values: ["mean", "median"]
    description: Statistic that stands for a group
    default: "mean"
  - name: input_scale
    type: enum
    values: ["raw", "log2", "log10"]
    description: Scale of the numbers in the input
    default: "raw"
  - name: average_in
    type: enum
    values: ["input", "raw", "log"]
    description: Scale on which replicates are averaged. input averages the numbers as given, raw un-logs first (arithmetic mean of intensities), log takes log2 first (geometric mean)
    default: "input"
  - name: paired
    type: boolean
    description: Samples of the two groups are pairs in the order listed. One ratio per pair is computed and the ratios are averaged (in log space when averaging in log)
    default: "false"
  - name: relative_to
    type: string
    description: Group whose mean is set to 100 per cent. Adds each group as a percentage (or fraction) of it
  - name: relative_as
    type: enum
    values: ["percent", "fraction"]
    description: Unit for relative_to
    default: "percent"
  - name: zero_reference
    type: enum
    values: ["empty", "lowest_mean"]
    description: What to do when the mean of the reference (denominator) group is 0 on the raw scale. empty leaves the ratio empty, lowest_mean replaces the 0 by the lowest non-zero mean seen in that group
    default: "empty"
  - name: min_valid
    type: integer
    description: Fewest values a group needs for its mean or median to be written
    default: "1"
  - name: zero_is_missing
    type: boolean
    description: Read a 0 on the raw scale as a missing value rather than as a measured zero
    default: "false"
  - name: collapse_only
    type: boolean
    description: Write only the averaged matrix, one column per group named after the group (for averaging technical replicates before a later step)
    default: "false"
---

# Group means and fold changes

Averages the replicate columns of each group and divides group by group. It reports numbers only:
no p-value is computed.

```bash
python scripts/group_fold_change.py --input matrix.csv --output group_fold_change.csv \
  --group_dict '{"ctrl": ["c1","c2","c3"], "drug": ["d1","d2","d3"]}' --comparisons "drug vs ctrl"
```

## Options

- `center`: mean or median of the replicates.
- `input_scale` and `average_in`: on raw intensities the fold change is the ratio of the group
  means (or medians). On log values it is the difference of the group means, which equals the
  ratio of geometric means. `average_in raw` on a log2 table gives the ratio of arithmetic means;
  `average_in log` on a raw table gives the log-space average.
- `comparisons "A vs B, C vs B"` or `reference_group B`: A is the numerator.
- `paired`: for matched samples (the same individual, the same replicate experiment). One ratio per
  pair, then the mean or median of those ratios. Pairs with a missing or zero member are skipped.
- `relative_to T0`: each group as per cent (or fraction) of group T0.
- `zero_reference`: a reference mean of 0 gives no ratio (`empty`), or is replaced by the lowest
  non-zero mean of that group over all rows (`lowest_mean`), as one of the papers did for
  proteins absent from the control. Such ratios are lower bounds, not measurements.
- `collapse_only`: just the averaged matrix, to feed another step.

## Output

`group_fold_change.csv`: the identifier columns, then for each group `<group>_mean` (or
`_median`), `<group>_sd` (sample SD, on the averaging scale), `<group>_cv_pct` (SD / mean x 100,
always on the raw scale), `<group>_n` (valid values). For each comparison `log2FC` and
`fold_change` (the plain ratio); with more than one comparison the columns are
`log2FC_<A>_vs_<B>` and `fold_change_<A>_vs_<B>`. With `paired`, `n_pairs`. With `relative_to`,
`<group>_pct_of_<ref>` or `<group>_fraction_of_<ref>`. A numerator mean of 0 gives
`fold_change` 0 and an empty `log2FC`.

## What it does not do

- No significance test: use `deg-analysis`, `statistical-testing` or
  `limma-differential-expression`. To call proteins changed from the fold change alone, pass the
  output to `fold-change-filter`.
- No imputation and no normalisation.
- It does not compare one named protein with a plot (`targeted-protein-quant`).
