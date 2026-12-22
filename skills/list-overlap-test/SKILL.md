---
name: list-overlap-test
description: >
  Test whether the overlap between two lists of identifiers (proteins, genes,
  sites) is larger than expected by chance: hypergeometric test (the same as a
  one-sided Fisher's exact test), representation factor, expected overlap and
  Jaccard similarity index, for every pair of two or more lists. Use when a
  paper reports the significance of an overlap between two hit lists or data
  sets, an over-enrichment of one list in another, a representation factor, or
  a Jaccard index. Needs the background size (how many identifiers could have
  been listed) for the test.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "list_overlap.csv"
parameters:
  - name: inputs
    type: string
    description: Two or more tables, each holding one list (space- or comma-separated paths); or one table whose columns are the lists
    required: true
  - name: output
    type: string
    description: Results table (CSV), one row per pair of lists
    required: true
  - name: column
    type: string
    description: With several tables - the identifier column in each (default the first column)
  - name: columns
    type: string
    description: With one table - the columns that are the lists, space- or comma-separated (default all columns)
  - name: background_size
    type: integer
    description: Number of identifiers in the background, e.g. all proteins quantified in the experiment or all protein-coding genes
  - name: input_background
    type: string
    description: Table whose first column lists the background identifiers; identifiers of the lists that are not in it are left out
  - name: alternative
    type: enum
    values: ["greater", "less", "two-sided"]
    description: greater = more overlap than chance (over-representation); less = less overlap than chance; two-sided = Fisher's exact two-sided
    default: "greater"
  - name: correction_method
    type: enum
    values: ["fdr_bh", "fdr_by", "bonferroni", "holm", "none"]
    description: Multiple-testing correction across the pairs of lists
    default: "fdr_bh"
  - name: separator
    type: string
    description: Split each cell on this character first, e.g. ";" for protein groups
  - name: ignore_case
    type: boolean
    description: Compare identifiers without regard to upper and lower case
    default: "false"
  - name: no_header
    type: boolean
    description: The files have no header line (the first line is already an identifier)
    default: "false"
  - name: list_shared
    type: boolean
    description: Add a column with the shared identifiers of each pair
    default: "false"
---

# Overlap of lists

**Script**: `scripts/list_overlap_test.py`

```bash
# two hit lists out of 5,000 quantified proteins
python scripts/list_overlap_test.py --inputs hits_a.csv hits_b.csv --column Protein \
  --background_size 5000 --output overlap.csv

# one table with a column per list, background given as a list
python scripts/list_overlap_test.py --inputs lists.csv --columns "up_24h up_48h up_72h" \
  --input_background all_quantified.csv --output overlap.csv
```

## What is computed

For lists A and B with a identifiers and b identifiers, k of them shared, and N
identifiers in the background:

- `expected_overlap` = a x b / N
- `representation_factor` = k / expected overlap (above 1: more overlap than
  chance; below 1: less)
- `p_value`: probability of k or more shared identifiers when b are drawn at
  random from N of which a are marked (hypergeometric upper tail). This is the
  one-sided Fisher's exact test. `--alternative less` gives the lower tail,
  `two-sided` Fisher's exact two-sided p.
- `jaccard` = k / number of identifiers in A or B
- `adj_p_value`: corrected across the pairs.

Identifiers are trimmed, empty cells dropped and duplicates counted once. With
several tables each list is named after its file; with one table after its
column.

## Output

One CSV, one row per pair: `list_a`, `list_b`, `size_a`, `size_b`, `overlap`,
`union`, `jaccard`, `background`, `expected_overlap`, `representation_factor`,
`p_value`, `adj_p_value`, and `shared` with `--list_shared`.

## What it does not do

- Without `--background_size` or `--input_background` only the counts and the
  Jaccard index are written: the test and the representation factor cannot be
  computed without a background, and none is guessed. The result depends
  strongly on it; the right background is what could have been detected, not
  the whole genome, for lists that come from one experiment.
- It does not draw the Venn diagram (`venn-diagram`) and does not test gene
  sets or pathways against a list (`pathway-enrichment`).
- It does not map between identifier types; the lists must use the same kind.
