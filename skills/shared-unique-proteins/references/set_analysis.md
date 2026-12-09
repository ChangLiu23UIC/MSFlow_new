# Shared and Unique Protein Set Analysis

## Overview

This reference explains how identified-protein sets are built from a proteomics
results matrix and how each protein is classified as shared or unique across
samples or experimental groups. The resulting sets are then visualized as a Venn
diagram (or a category bar chart when a Venn is not appropriate).

## From Results Matrix to Sets

The input is a wide results matrix: identifier columns (e.g. `Protein`, `Gene`)
plus one column per sample holding an intensity / abundance value.

```
Protein   Gene     Ctrl_1   Ctrl_2   Treat_1   Treat_2
P12345    TP53     10.5     11.2     0         24.8
P67890    MYC      0        14.9     8.2       7.9
P13579    CDKN1A   5.2      0        12.1      11.8
```

### Definition of "identified"

A protein is considered **identified** in a sample when its value in that
sample's column is:

1. **not NaN** (not missing), and
2. **not zero**.

Every column that is not an identifier column is treated as a sample column.

### Set construction

For each sample column, the set of identified proteins is the set of protein
labels whose value satisfies the identified condition above. The protein label
is built by joining the available identifier columns with `|` (for example
`P12345|TP53`), which keeps labels unique even when one identifier repeats.

### Grouping samples (optional)

When a `group_regex` is supplied, each sample column name is matched against the
regex and the **first capture group** becomes the group name. All samples that
map to the same group are **unioned** into a single set. For example, with
`group_regex = '^(\w+?)_'` the columns `Ctrl_1` and `Ctrl_2` collapse into a
`Ctrl` group and `Treat_1`, `Treat_2` into a `Treat` group. Columns that do not
match the regex keep their full column name as their group.

Without a `group_regex`, each sample column is its own group.

## Shared and Unique Categories

Given the per-group sets, each protein is assigned to exactly one category based
on how many groups contain it:

- **`unique:<group>`** — present in exactly one group. These are candidate
  group-specific proteins (condition-specific markers, technical specificity).
- **`shared:all`** — present in every group. These form the common core proteome
  shared across all conditions (housekeeping, core machinery).
- **`shared:partial`** — present in more than one group but not all. These are
  shared by a subset of conditions (similar responses, partial overlap).

`n_groups` records how many groups contain each protein, which drives the
category assignment.

## Output Tables

### `membership_table.csv`

One row per protein, with a binary (1/0) column per group plus `n_groups` and
`category`. This is the exportable membership list that backs the Venn diagram
and can be filtered (e.g. select all `unique:Treat` proteins for follow-up).

### `summary_counts.csv`

One row per group with:

- **total** — number of proteins identified in the group,
- **unique** — proteins present only in that group,
- **shared_all** — proteins present in every group (the same value on each row,
  i.e. the size of the global intersection).

## Visualization

- **2 or 3 groups** — a proper 2- or 3-circle Venn diagram is drawn with the
  count in each region (only-A, only-B, intersection, etc.).
- **1 group or more than 3 groups** — a Venn becomes unreadable, so a bar chart
  of category counts is drawn as a fallback. For many groups, an UpSet plot is a
  good external alternative.

Region counts follow standard set algebra: `only_A = |A \ (B ∪ C)|`,
`A∩B only = |(A ∩ B) \ C|`, and the centre is `|A ∩ B ∩ C|`.

## Relationship to the Generic Venn in proteomics-plotting

The `proteomics-plotting` skill ships a generic `venn_diagram` script that takes
**already-prepared protein lists** (one file per set) and draws their overlap.
This `shared-unique-proteins` skill is upstream of that: it **derives the sets
directly from a results matrix**, classifies and **exports the membership and
summary tables**, and then renders the Venn itself. Use this skill when you start
from a quantitative results matrix; use the generic venn when you already have
plain protein lists.
