---
name: fold-change-filter
description: >
  Call proteins up- or down-regulated (or enriched over a control) by a fold change cutoff, with no
  statistical test of its own: fold change alone ("more than 2-fold", "ratio above 1.5"), or fold
  change together with a p-value or q-value column that an earlier step already wrote. Use for
  "fold change cutoff without a test", "fold change and p-value cutoff", affinity purification /
  IP-MS / pull-down designs (bait versus control, enrichment over the highest of several negative
  controls, minimum spectral count), cutoffs required in every replicate pair, and the SILAC
  label-swap rule (forward ratio above and reverse ratio below the cutoff).
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "fold_change_calls.csv"
  - "fold_change_summary.csv"
parameters:
  - name: input
    type: string
    description: Either a results table that already has a fold change column, or a matrix with one numeric column per sample (then give group1_samples and group2_samples)
    required: true
  - name: output_dir
    type: string
    description: Folder for fold_change_calls.csv and fold_change_summary.csv
    required: true
  - name: fc_column
    type: string
    description: Column with the fold change in a results table. Default is log2FC, log2FoldChange or logFC, whichever exists
  - name: fc_scale
    type: enum
    values: ["log2", "ratio"]
    description: Whether fc_column (and reverse_fc_column) holds log2 values or plain ratios
    default: "log2"
  - name: reverse_fc_column
    type: string
    description: SILAC label swap. Column with the fold change of the reverse-labelled experiment, same scale as fc_column. A protein is up only if forward is above and reverse below the cutoff
  - name: group1_samples
    type: string
    description: Control (denominator) sample columns, space-separated. Group 1 is the control, as in deg-analysis
  - name: group2_samples
    type: string
    description: Treatment or bait (numerator) sample columns, space-separated
  - name: more_controls
    type: string
    description: 'JSON of further control groups for a pull-down, e.g. {"beads": ["b1","b2"], "IgG": ["i1","i2"]}. The fold change is taken against whichever control group has the highest mean for that protein'
  - name: input_scale
    type: enum
    values: ["raw", "log2"]
    description: Scale of the sample columns (raw intensities or spectral counts, or log2)
    default: "raw"
  - name: rule
    type: enum
    values: ["group_mean", "every_pair"]
    description: group_mean applies the cutoff to the ratio of group means. every_pair pairs the samples of the two groups in the order listed and requires the cutoff in every pair as well
    default: "group_mean"
  - name: fc_threshold
    type: number
    description: Cutoff for up. A ratio such as 2 or 1.5, or a log2 value if threshold_scale is log2
    default: "2"
  - name: fc_threshold_down
    type: number
    description: Cutoff for down, on the same scale (ratio such as 0.5 or 0.67). Default is the mirror of fc_threshold
  - name: threshold_scale
    type: enum
    values: ["ratio", "log2"]
    description: Scale of fc_threshold and fc_threshold_down
    default: "ratio"
  - name: direction
    type: enum
    values: ["both", "up", "down"]
    description: Call both directions or only one (up only for enrichment over a control)
    default: "both"
  - name: p_column
    type: string
    description: Existing p-value column that must also be at or below p_threshold
  - name: p_threshold
    type: number
    description: Cutoff for p_column
    default: "0.05"
  - name: q_column
    type: string
    description: Existing q-value, FDR or adjusted p-value column that must also be at or below q_threshold
  - name: q_threshold
    type: number
    description: Cutoff for q_column
    default: "0.05"
  - name: min_value
    type: number
    description: Smallest spectral count, peptide count or intensity (raw scale) the higher group must reach, e.g. 3 for "at least three peptides in all replicates"
  - name: min_value_replicates
    type: integer
    description: In how many replicates of the group min_value must be reached. Default is all of them
  - name: pseudocount
    type: number
    description: Number added to both group means before dividing (raw scale), so that a control of 0 gives a finite ratio
    default: "0"
  - name: missing_as_zero
    type: boolean
    description: Read an empty cell as 0 (a protein not seen in a pull-down), raw scale only
    default: "false"
  - name: top_n
    type: integer
    description: Keep the call only for the N changed proteins with the largest absolute fold change
  - name: id_columns
    type: string
    description: Identifier columns to keep when the input is a sample matrix, space-separated
    default: "Protein Gene"
---

# Fold change filter

Marks each protein `up`, `down` or `unchanged` from its fold change. It runs no test. If a p or q
column from an earlier step is named, that cutoff has to hold as well.

```bash
# results table from a test step: 1.5-fold and p <= 0.05
python scripts/fold_change_filter.py --input deg_results.csv --output_dir calls \
  --fc_threshold 1.5 --p_column p_value

# pull-down, spectral counts: bait at least 2-fold over the higher of two controls, 3 counts in every bait replicate
python scripts/fold_change_filter.py --input counts.csv --output_dir calls --direction up \
  --group2_samples bait1 bait2 --group1_samples beads1 beads2 --more_controls '{"IgG": ["igg1","igg2"]}' \
  --missing_as_zero --min_value 3

# SILAC label swap
python scripts/fold_change_filter.py --input ratios.csv --output_dir calls \
  --fc_column "Ratio H/L fwd" --reverse_fc_column "Ratio H/L rev" --fc_scale ratio --fc_threshold 1.5
```

## How the fold change is found

- **From a column** (`fc_column`): read as log2, or as a ratio with `fc_scale ratio`.
- **From sample columns**: mean of group 2 over mean of group 1 (raw scale), or the difference of
  the means (log2). With `more_controls` the denominator is the highest control mean, and
  `control_used` says which control that was.
- A control mean of 0 with a signal in the bait gives `fold_change` `inf`, which counts as up.
  Use `pseudocount` to get finite numbers. 0 over 0 is `not_quantified`.
- **Label swap**: up needs forward >= cutoff and reverse <= the down cutoff; down the opposite.
  The `log2FC` written is (forward - reverse) / 2.

## Rules

- Cutoffs are inclusive (`>=` up, `<=` down). `fc_threshold 2` means up at 2-fold and down at
  0.5-fold unless `fc_threshold_down` says otherwise.
- `rule every_pair`: sample i of group 2 is paired with sample i of group 1, and every pair has
  to pass in the same direction, in addition to the group mean. A pair with a missing value fails.
- `min_value`: for an up call the samples of group 2, for a down call the samples of group 1,
  must reach it (in all replicates, or in `min_value_replicates`).

## Output

- `fold_change_calls.csv`: the input columns (for a sample matrix: the identifier columns, the
  group means, the pair ratios), then `log2FC`, `fold_change`, `rank_score`
  (log2FC x -log10 p, only with `p_column`), `regulation` (`up`, `down`, `unchanged`, or
  `not_quantified` where there is no fold change) and `significant` (true for up and down).
  `p_column` and `q_column` are copied to `p_value` and `adj_p_value` if the table has no such
  columns.
- `fold_change_summary.csv`: how many rows got each call.

## What it does not do

- No p-value, no FDR. A fold change cutoff alone says nothing about error rates; the papers that
  quote an "empirical FDR" for such a cutoff estimated it from replicate-to-replicate ratios,
  which this step does not do.
- No interaction scoring (SAINT, CompPASS, MiST) for affinity purifications; this is the plain
  enrichment-over-control rule.
- No normalisation or imputation before the ratio. For proteins seen in one group only, see
  `presence-absence`. For group means and ratios without calls, see `group-fold-change`.
