---
name: filter-valid-values
description: >
  Valid-value filter (as in Perseus "filter rows based on valid values"): keep the proteins or
  peptides that were quantified in at least N of M replicates - in every group, in at least one
  group, in a number of groups, or over all samples - given as a count, a fraction or a
  percentage (2 of 3 replicates, 70% of one group, all samples, at least 20 samples). Use it
  before imputation and statistics to remove proteins with too many missing values. Can treat
  zeros as missing, require absence from a negative-control group, and drop failed samples that
  have too few values. Reports how many rows each rule removed.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_filtered.csv"
  - "*_filter_summary.csv"
parameters:
  - name: input
    type: string
    description: Matrix (CSV, TSV or Excel) with identifier columns and one numeric column per sample
    required: true
  - name: output
    type: string
    description: Path of the filtered matrix (CSV)
    required: true
  - name: min_valid
    type: string
    description: "Valid values needed: a count (2), a fraction below 1 (0.7), a percentage (70%) or the word all. Fractions are of the group size (of all samples in mode overall), rounded up"
    default: "2"
  - name: mode
    type: enum
    values: ["every_group", "any_group", "min_groups", "overall"]
    description: >
      Where min_valid must be reached: every_group (each group), any_group (at least one
      group), min_groups (at least min_groups groups), overall (all samples together, no groups).
    default: "any_group"
  - name: min_groups
    type: integer
    description: For mode min_groups, how many groups must reach min_valid
    default: "1"
  - name: group_dict
    type: string
    description: 'Groups of samples as JSON, {"control": ["s1","s2","s3"], "treated": ["s4","s5","s6"]}; needed unless mode is overall'
  - name: absent_in_groups
    type: string
    description: Groups (comma-separated), such as a negative control, in which a kept protein must have no value at all; these groups are not counted for min_valid
  - name: min_valid_per_sample
    type: string
    description: Drop samples (failed runs) with fewer valid values than this, a count, a fraction of the proteins or a percentage; done before the rows are filtered
  - name: zeros_as_missing
    type: boolean
    description: Read zeros as missing values; they are written back as empty cells
    default: "false"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: sample_columns
    type: string
    description: Sample columns, comma-separated; by default the samples named in group_dict, or every numeric column outside id_columns
---

# Valid-value filter

Keeps the rows that have enough non-missing values. A value is valid when it is a number; with
`--zeros_as_missing` a zero is not.

```bash
# at least 2 of 3 replicates in at least one group
python scripts/filter_valid_values.py --input log2.csv --output log2_filtered.csv \
  --group_dict '{"control": ["c1","c2","c3"], "treated": ["t1","t2","t3"]}' --min_valid 2 --mode any_group
# quantified in at least half of all samples
python scripts/filter_valid_values.py --input log2.csv --output log2_filtered.csv --mode overall --min_valid 50%
```

## How the papers' rules map to the options

| rule in the paper | options |
|---|---|
| two of three replicates in at least one group | `--min_valid 2 --mode any_group` |
| at least two replicates in each group / at each time point | `--min_valid 2 --mode every_group` |
| valid values in 70% of one group | `--min_valid 70% --mode any_group` |
| all replicates of at least one group | `--min_valid all --mode any_group` |
| quantified in all samples | `--min_valid all --mode overall` |
| detected in at least 20 samples | `--min_valid 20 --mode overall` |
| more than 80% missing values removed | `--min_valid 20% --mode overall` |
| 4 samples per subgroup in at least four subgroups | `--min_valid 4 --mode min_groups --min_groups 4` |
| in all replicates and absent from the negative control | `--min_valid all --mode every_group --absent_in_groups control` |
| failed samples removed | `--min_valid_per_sample 50%` (or a count) |

A fraction is rounded up to whole samples (50% of 5 is 3), so "at least half" and "more than
half" differ only when the group size is even: for "more than 50%" of 4 give `--min_valid 3`.
A plain `1` is a count of one; for 100% write `all` or `100%`.

## Output

- the filtered matrix: the kept rows, all columns (dropped samples removed);
- `<output>_filter_summary.csv`: one line per rule with `rows_removed`, `rows_left`, `samples_left`.

The same counts are printed, with the number of rows reaching `min_valid` in each group.

## What it does NOT do

- It does not impute (use `impute-missing-values`) or average replicates.
- It does not filter on peptide counts, scores, contaminants or decoys (`contaminant-filter`,
  `filter-table`), nor on coefficient of variation.
- It does not subtract a control's intensity; `--absent_in_groups` only demands complete absence.
