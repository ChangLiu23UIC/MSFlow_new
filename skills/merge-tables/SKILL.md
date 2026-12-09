---
name: merge-tables
description: >
  General-purpose merge/join of two or more proteomics tables on a shared key
  column (e.g. Protein or Gene), or concatenation of matrices that share an
  identifier. Use as a building block to combine per-sample results into one
  matrix, attach annotations to a results table, or join quantities with
  statistics before visualization.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "merged_table.csv"
parameters:
  - name: inputs
    type: string
    description: Space- or comma-separated paths of tables to merge (2 or more)
    required: true
  - name: output
    type: string
    description: Output path for the merged table
    required: true
  - name: "on"
    type: string
    description: Key column to join on (must exist in all inputs)
    default: "Protein"
  - name: how
    type: enum
    values: ["inner", "outer", "left", "right"]
    description: Join strategy
    default: "outer"
  - name: mode
    type: enum
    values: ["join", "concat"]
    description: Join on a key column, or row-concatenate tables
    default: "join"
  - name: suffixes
    type: string
    description: Comma-separated suffixes to disambiguate overlapping columns
    default: "_x,_y"
---

# Merge Tables

Combine multiple tables by joining on a key column or concatenating rows.

## Usage

Join quantities with statistics on the Protein column:

```bash
python scripts/merge_tables.py --inputs "quant.csv,stats.csv" \
  --output merged_table.csv --on Protein --how outer
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| inputs | string | yes | - | 2+ table paths |
| output | string | yes | - | Output merged table |
| on | string | no | Protein | Key column to join on |
| how | enum | no | outer | inner, outer, left, right |
| mode | enum | no | join | join or concat |
| suffixes | string | no | _x,_y | Overlap-column suffixes |

## Process

1. Load all input tables.
2. Join successively on the key column, or row-concatenate in `concat` mode.
3. Disambiguate overlapping non-key columns with suffixes.
4. Write the merged table.

## Output Files

- `merged_table.csv` — the combined table.

## Notes

- Composable glue: assemble per-run quant matrices, or attach annotations
  before `deg-volcano-plot` / `generate-report`.
