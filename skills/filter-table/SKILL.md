---
name: filter-table
description: >
  General-purpose row filter for a proteomics table or matrix. Keep or drop rows
  by a numeric/string condition on a chosen column (e.g. adj p-value < 0.05,
  log2FC >= 1, gene name contains a pattern, or membership in a value list). Use
  as a flexible building block between steps when no specialized skill fits, such
  as selecting significant rows before enrichment or trimming a matrix.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_filtered.csv"
parameters:
  - name: input
    type: string
    description: Input table or matrix
    required: true
  - name: output
    type: string
    description: Output path for the filtered table
    required: true
  - name: column
    type: string
    description: Column the condition is applied to
    required: true
  - name: operator
    type: enum
    values: ["gt", "ge", "lt", "le", "eq", "ne", "contains", "in", "notin"]
    description: Comparison operator
    required: true
  - name: value
    type: string
    description: Comparison value (or comma-separated list for in/notin)
    required: true
  - name: keep
    type: boolean
    description: Keep matching rows (true) or drop them (false)
    default: "true"
---

# Filter Table

Subset rows of a table by a single column condition.

## Usage

Keep significant rows:

```bash
python scripts/filter_table.py --input deg_results.csv --output sig.csv \
  --column adj_pvalue --operator lt --value 0.05
```

Keep rows whose gene is in a list:

```bash
python scripts/filter_table.py --input matrix.csv --output subset.csv \
  --column Gene --operator in --value "TP53,EGFR,MYC"
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input | string | yes | - | Input table |
| output | string | yes | - | Output filtered table |
| column | string | yes | - | Column to test |
| operator | enum | yes | - | gt, ge, lt, le, eq, ne, contains, in, notin |
| value | string | yes | - | Comparison value / list |
| keep | boolean | no | true | Keep vs drop matches |

## Process

1. Load the table and resolve the target column.
2. Evaluate the operator against `value` row-wise.
3. Keep or drop matching rows per `keep`.
4. Write the filtered table.

## Output Files

- `*_filtered.csv` — the filtered table.

## Notes

- Composable glue: pair with `deg-analysis` → `pathway-enrichment`, or trim a
  matrix before visualization.
