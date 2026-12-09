---
name: normalize-matrix
description: >
  Normalize a proteomics intensity matrix across samples to remove technical
  variation before differential analysis, using a selectable method (median,
  quantile, VSN, sum/total-intensity, or none). Use when you need standalone
  normalization decoupled from the log2 step, or a method other than the
  quantile option built into log2-transform. Operates on CSV/TSV/Excel matrices
  with identifier columns plus one column per sample.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_normalized.csv"
parameters:
  - name: input
    type: string
    description: Input intensity matrix (CSV, TSV, Excel)
    required: true
  - name: output
    type: string
    description: Output path for the normalized matrix
    required: true
  - name: method
    type: enum
    values: ["median", "quantile", "vsn", "sum", "none"]
    description: Normalization method to apply across sample columns
    default: "median"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: log_space
    type: boolean
    description: Treat input as already log-transformed
    default: "false"
---

# Matrix Normalization

Apply a chosen cross-sample normalization to a proteomics intensity matrix.

## Usage

```bash
python scripts/normalize_matrix.py --input data.csv --output data_normalized.csv \
  --method median
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input | string | yes | - | Input matrix |
| output | string | yes | - | Output normalized matrix |
| method | enum | no | median | median, quantile, vsn, sum, none |
| id_columns | string | no | Protein Gene | Identifier columns |
| log_space | boolean | no | false | Input already log-transformed |

## Process

1. Detect identifier vs. sample columns.
2. Apply the selected normalization across sample columns.
3. Write the normalized matrix.

## Output Files

- `*_normalized.csv` — the normalized matrix.

## Notes

- Use before `deg-analysis` / `statistical-testing`. For the common log2 +
  quantile path, `log2-transform --quantile_normalize` already suffices.
- Depends on the shared `column_detection` helper (`proteomics-common`).
