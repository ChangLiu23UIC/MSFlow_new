---
name: reference-normalization
description: >
  Normalise each sample to a reference measured in that sample: divide by (or, on log2 data,
  subtract) the value of one or more reference rows such as the bait protein of a pull-down, a
  tag (GFP), a housekeeping protein (GAPDH, actin, tubulin) or a spike-in standard; or by a
  per-sample factor from a file (protein amount, UV absorbance, cell count, loaded volume); or
  express samples as a ratio to their own control sample (per batch). Optional subtraction of a
  control-sample background first. Use for "normalised to bait intensity", "normalised to GAPDH",
  "relative to spike-in", "ratio to untreated control".
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "reference_normalized.csv"
  - "*_factors.csv"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample
    required: true
  - name: output
    type: string
    description: Normalised matrix (CSV). The factors used are written beside it as <name>_factors.csv
    required: true
  - name: reference
    type: string
    description: Identifier of the reference row or rows (protein accession or gene name of the bait, housekeeping protein, spike-in or tag), several separated by commas
  - name: reference_column
    type: string
    description: Column in which to look for the reference. Default looks in every identifier column. All rows that match are used, so a protein name in a peptide table selects all its peptides
  - name: reference_combine
    type: enum
    values: ["sum", "mean", "median", "geometric_mean"]
    description: How several reference rows become one value per sample. sum for the peptides of one bait, geometric_mean for several housekeeping proteins
    default: "sum"
  - name: input_factors
    type: string
    description: Table of external per-sample factors. First column the sample names as in the matrix, then a numeric column (protein amount, UV absorbance, cell number). Each sample is divided by its factor
  - name: factor_column
    type: string
    description: Which column of input_factors to use. Default is its first numeric column
  - name: background_samples
    type: string
    description: Control sample columns (empty beads, untagged strain) whose row mean is subtracted from every other sample before normalising, space-separated. They are left out of the output
  - name: control_map
    type: string
    description: 'JSON map of a control sample to the samples that are divided by it, row by row, e.g. {"ctrl_batch1": ["drugA_batch1","drugB_batch1"], "ctrl_batch2": ["drugA_batch2"]}. Applied last; the control columns are left out'
  - name: input_scale
    type: enum
    values: ["raw", "log2"]
    description: Scale of the matrix. On log2 the reference is subtracted and the output stays log2
    default: "raw"
  - name: keep_scale
    type: boolean
    description: Divide the factors by their mean first, so values stay near the original intensity scale instead of becoming ratios to the reference
    default: "false"
  - name: drop_reference
    type: boolean
    description: Leave the reference rows out of the output
    default: "false"
  - name: sample_columns
    type: string
    description: Sample columns, space-separated. Default is every numeric column that is not an identifier
  - name: id_columns
    type: string
    description: Identifier columns, space-separated (those that exist are used)
    default: "Protein Gene"
---

# Normalisation to a reference

Makes samples comparable by something measured in each of them, rather than by the whole
distribution.

```bash
# pull-down: every protein relative to the bait
python scripts/reference_normalization.py --input matrix.csv --output reference_normalized.csv --reference GFP

# two housekeeping proteins, values kept on the intensity scale
python scripts/reference_normalization.py --input matrix.csv --output reference_normalized.csv \
  --reference GAPDH,ACTB --reference_column Gene --reference_combine geometric_mean --keep_scale

# protein amount per sample from a file
python scripts/reference_normalization.py --input matrix.csv --output reference_normalized.csv --input_factors amounts.csv
```

## What happens, in this order

1. `background_samples`: the mean of the control samples is subtracted from every other sample,
   row by row, on the raw scale. An empty control cell counts as 0; results below 0 become 0.
2. `reference` and/or `input_factors`: one factor per sample, the combined value of the
   reference rows times the external factor. Every value of the sample is divided by it (on
   `log2` data: log2 of the factor is subtracted). With `keep_scale` the factors are first divided
   by their mean (geometric mean on log2 data).
3. `control_map`: each listed sample is divided row by row by its control sample
   (ratio to control within a batch).

A sample in which the reference is missing or 0 cannot be normalised and is left empty, with a
line in the log. Reference names are matched exactly, then without regard to case; a name that is
not found stops the step with the values that contain it.

## Output

- `reference_normalized.csv`: the input table with the sample columns replaced (ratios to the
  reference, or rescaled intensities with `keep_scale`); background and control columns removed.
- `<output name>_factors.csv`: per sample `reference_value`, `external_factor` and the `factor`
  it was divided by.

## What it does not do

- No distribution-based normalisation (median, quantile, total intensity): `normalize-matrix`.
- No TMT sample-loading or internal reference scaling across plexes: `tmt-irs-normalization`.
  The ratio to a TMT reference channel inside one plex is in `tmt-reporter-quant`
  (`reference_channel`); `control_map` here does the same on any matrix.
- No absolute quantification from a spike-in of known amount (no calibration curve); it only
  divides.
- It does not check that the reference is stable between conditions. A housekeeping protein that
  changes with the treatment will distort every other protein.
