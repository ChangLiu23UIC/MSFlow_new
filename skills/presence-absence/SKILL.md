---
name: presence-absence
description: >
  Find proteins (or sites) detected in one sample group and not in another: presence / absence
  calls, "on/off" or "unique to" proteins, "detected in 2 of 3 replicates of one group only",
  proteins found only with the bait and not in the control pull-down. A protein is present in a
  group when it has a valid value in at least N replicates and absent when it has one in at most
  M. Writes the exclusive list of every group, a membership table and counts per pattern. Use
  when a paper compares groups by which proteins were identified rather than by intensity.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "presence_membership.csv"
  - "only_in_*.csv"
  - "presence_summary.csv"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample (intensities, spectral counts or peptide counts; empty or 0 where not detected)
    required: true
  - name: output_dir
    type: string
    description: Folder for the membership table, the exclusive lists and the summary
    required: true
  - name: group_dict
    type: string
    description: 'JSON map of group name to its sample columns, two or more groups, e.g. {"control": ["c1","c2","c3"], "bait": ["b1","b2","b3"]}'
    required: true
  - name: min_present
    type: integer
    description: Present in a group = a valid value in at least this many of its replicates (2 for "2 of 3")
    default: "2"
  - name: min_present_fraction
    type: number
    description: Instead of min_present, the share of a group's replicates that must have a value (0.5 = half, 1 = all), rounded up
  - name: max_absent
    type: integer
    description: Absent from a group = a valid value in at most this many of its replicates
    default: "0"
  - name: min_value
    type: number
    description: A value counts as detected only if it is at least this (e.g. 2 spectral counts). Default counts every value that is not empty and not 0
  - name: input_scale
    type: enum
    values: ["raw", "log2"]
    description: raw reads a 0 as not detected. log2 reads only empty cells as not detected
    default: "raw"
  - name: pseudo_fc
    type: boolean
    description: Add a pseudo log2 fold change for proteins present in one group and absent in the other, by giving the absent group one fixed low value. It is a stand-in for plotting and ranking, not a measurement
    default: "false"
  - name: fill_value
    type: string
    description: The low value that stands for "absent" in the pseudo fold change. min (lowest value in the table), half_min, or a number on the scale of the input
    default: "min"
  - name: id_columns
    type: string
    description: Identifier columns to keep, space-separated (those that exist are used)
    default: "Protein Gene"
---

# Presence / absence between groups

Counts the valid values of every protein in every group and says where it is present, absent or
neither.

```bash
python scripts/presence_absence.py --input matrix.csv --output_dir presence \
  --group_dict '{"control": ["c1","c2","c3"], "bait": ["b1","b2","b3"]}' --min_present 2 --max_absent 0
```

## Rules

- **Valid value**: not empty and not 0 (`input_scale raw`), not empty (`log2`), or at least
  `min_value` when that is given.
- **Present** in a group: valid in at least `min_present` replicates (or `min_present_fraction`
  of them). A group with fewer samples than `min_present` needs all of its samples.
- **Absent**: valid in at most `max_absent` replicates. A protein between the two is `unclear`
  for that group and cannot be exclusive to another.
- **Exclusive** to a group: present there and absent in every other group.

## Output

- `presence_membership.csv`: identifier columns, then per group `<group>_n_valid` and
  `<group>_call` (`present`, `absent`, `unclear`), then `pattern` (the groups where it is
  present, joined by ` + `, or `none`) and `exclusive_to` (a group name or empty). With
  `pseudo_fc`, one column `pseudo_log2FC_<A>_vs_<B>` per pair of groups, filled only for
  proteins that are on in one and off in the other.
- `only_in_<group>.csv`: the proteins exclusive to that group, with their number of valid values
  and their mean in it.
- `presence_summary.csv`: number of proteins per pattern, and how many of them are exclusive.

## The pseudo fold change

For an on/off protein there is no ratio to measure. `pseudo_fc` puts the absent group at
`fill_value` (by default the lowest valid value anywhere in the table) and writes
log2(mean of the present group / that value), negative when the later group is the present one.
The size of the number depends entirely on the fill value. The column is deliberately not named
`log2FC`.

## What it does not do

- No test of whether absence is real (a protein below the detection limit is absent here).
  With few replicates, absence is weak evidence.
- No Venn or UpSet drawing: pass the lists to `venn-diagram` or `shared-unique-proteins`.
- No trees or clustering from the presence / absence matrix.
- No filtering of the matrix by valid values (`filter-table`) and no imputation (`zero-filling`).
