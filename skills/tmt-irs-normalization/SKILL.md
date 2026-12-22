---
name: tmt-irs-normalization
description: >
  Align several TMT (or iTRAQ) plexes so their samples can be compared: sample-loading (SL)
  normalisation of the channels, then internal reference scaling (IRS, Plubell et al. 2017)
  across plexes using the pooled-reference ("bridge") channel of each plex, or the average of all
  channels of a plex when there is no reference channel. Use when a paper has more than one TMT
  batch / multiplex and mentions IRS, a pooled reference or common reference sample, sample
  loading normalisation, or batch correction of TMT sets by reference ratios. Reports the CV per
  group before and after and draws a box plot.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "irs_normalized.csv"
  - "sl_normalized.csv"
  - "channel_factors.csv"
  - "irs_factors.csv"
  - "cv_summary.csv"
  - "intensity_boxplot.png"
  - "intensity_boxplot.csv"
parameters:
  - name: input
    type: string
    description: Protein matrix of summed reporter intensities, with the channels of every plex as columns (raw scale, not ratios)
    required: true
  - name: output_dir
    type: string
    description: Folder for the normalised tables, factors, CV summary and box plot
    required: true
  - name: plex_dict
    type: string
    description: 'JSON map of plex name to its channel columns, e.g. {"plex1": ["p1_126","p1_127N","p1_pool"], "plex2": ["p2_126","p2_127N","p2_pool"]}. Needed unless input_annotation is given'
  - name: input_annotation
    type: string
    description: Instead of plex_dict, a table with the columns sample (the channel column name) and plex, and optionally group (for the CV) and reference (yes for pooled-reference channels)
  - name: reference_channels
    type: string
    description: Column names of the pooled reference channels, space-separated, at least one per plex. Without any, IRS uses the average of all channels of each plex
  - name: group_dict
    type: string
    description: 'JSON map of group name to sample columns, used only for the CV before and after, e.g. {"control": ["p1_126","p2_126"], "treated": ["p1_127N","p2_127N"]}'
  - name: sample_loading
    type: enum
    values: ["sum", "median", "none"]
    description: Sample-loading step. sum scales the channels to equal total intensity, median to equal median, none skips it
    default: "sum"
  - name: sl_target
    type: enum
    values: ["plex", "global"]
    description: Channels are scaled to the mean total of their own plex, or to the mean total of all channels of all plexes
    default: "plex"
  - name: irs
    type: enum
    values: ["auto", "reference", "plex_average", "none"]
    description: What IRS scales on. auto uses the reference channels if any are named and the plex average otherwise, none stops after sample loading
    default: "auto"
  - name: require_all_plexes
    type: boolean
    description: Keep only proteins that have a reference value in every plex
    default: "false"
  - name: ratio_to_reference
    type: boolean
    description: Also write log2 of every channel over the reference of its plex (the classical ratio-to-pool table)
    default: "false"
  - name: drop_reference
    type: boolean
    description: Leave the reference channels out of the normalised tables
    default: "false"
  - name: log2_input
    type: boolean
    description: The matrix holds log2 intensities (the normalised tables are then log2 too)
    default: "false"
  - name: id_columns
    type: string
    description: Identifier columns to keep, space-separated (those that exist are used)
    default: "Protein Gene"
---

# TMT sample loading and internal reference scaling

One TMT plex measures its channels together, so they compare well. Two plexes do not: each
protein gets a different random scale in each plex. IRS removes that scale using a sample that is
the same in every plex.

```bash
python scripts/tmt_irs_normalization.py --input protein_matrix.csv --output_dir irs \
  --plex_dict '{"A": ["A_126","A_127","A_pool"], "B": ["B_126","B_127","B_pool"]}' \
  --reference_channels A_pool B_pool \
  --group_dict '{"ctrl": ["A_126","B_126"], "drug": ["A_127","B_127"]}'
```

## Steps

1. Zeros are read as missing.
2. **Sample loading**: each channel is multiplied by target / its total, where the total is the
   sum (or median) over the proteins measured in every channel of its plex, and the target is
   the mean total of the plex (`sl_target plex`) or of all channels (`global`).
3. **IRS**: for each protein and plex, the reference is the mean of the plex's reference channels
   after step 2, or the mean of all its channels (`plex_average`). The target is the geometric
   mean of the references over the plexes that have the protein. Every channel of a plex is
   multiplied by target / reference of that plex.
4. CV (SD / mean x 100, raw scale, proteins with at least two values) of every group at the
   three stages. Without groups, one CV over all non-reference channels.

A protein with values in a plex but no reference there cannot be scaled and is left empty in
that plex. `require_all_plexes` drops such proteins altogether.

## Output

| File | What it is |
|------|------------|
| `irs_normalized.csv` | identifier columns and every channel after sample loading and IRS |
| `sl_normalized.csv` | the same after sample loading only |
| `channel_factors.csv` | per channel: plex, whether it is a reference, column total, sample-loading factor |
| `irs_factors.csv` | per protein: the IRS factor of each plex |
| `cv_summary.csv` | group, stage (`raw`, `sample_loading`, `irs`), proteins, median and mean CV |
| `intensity_boxplot.png` / `.csv` | log10 intensity per channel at the three stages, and the quartiles and whiskers drawn |
| `log2_ratio_to_reference.csv` | with `ratio_to_reference`: log2(channel / reference of its plex) |

## Differences from the original

- Wilmarth's notebooks work on proteins seen in every plex, use the row sum as reference when
  there is no pool, and set the sample-loading target over all plexes. Here proteins missing
  from some plexes are kept (scaled on the plexes that have them), the plex average is a mean
  (the same as a sum when no value is missing), and the default target is per plex. Use
  `require_all_plexes` and `sl_target global` to follow the notebooks; after IRS the two targets
  give the same ratios between samples when the reference is a pool.
- No TMM step (edgeR) after sample loading.

## What it does not do

- It does not extract reporter ions or build the protein matrix: `tmt-reporter-quant` does, one
  plex at a time; join the plexes with `merge-tables` first.
- No IRON (iterative rank-order normalisation), no ComBat or other model-based batch correction
  (`batch-correction`).
- Sample loading by a measured amount (UV absorbance, protein assay) is in
  `reference-normalization` (`input_factors`).
- With `plex_average` and plexes that hold different mixes of conditions, real biological
  differences between plexes are scaled away. Balance the groups over the plexes or use a pool.
