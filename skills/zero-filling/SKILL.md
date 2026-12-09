---
name: zero-filling
description: >
  Impute missing values in a proteomics intensity matrix by filling gaps with
  half of each sample's minimum observed value. Use as the first preprocessing
  step before log2 transformation and statistical analysis when the data
  contains missing/zero intensities. Operates on CSV/TSV/Excel matrices with
  identifier columns plus one column per sample.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_imputed.csv"
parameters:
  - name: input
    type: string
    description: Input data file (CSV, TSV, Excel)
    required: true
  - name: output
    type: string
    description: Output path for the imputed matrix
    required: true
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: show_column_report
    type: boolean
    description: Print a detected-columns report before imputing
    default: "false"
---

# Zero-Filling (Imputation)

Fill missing values with half of each sample's minimum value — a common,
conservative imputation for label-free proteomics intensities.

**Script**: `scripts/zero_filling.py`
**Reference**: `references/zero_filling.md`

## Usage

```bash
python scripts/zero_filling.py --input search_results.csv --output imputed_data.csv
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input matrix (CSV/TSV/Excel) | required |
| `--output` | Output imputed CSV | required |
| `--id_columns` | Identifier columns | `Protein Gene` |
| `--show_column_report` | Print detected-column report | off |

## Process

1. Detect identifier vs. sample columns (override with `--id_columns`).
2. For each sample, compute its minimum non-missing intensity.
3. Replace missing values in that sample with `min / 2`.
4. Write the imputed matrix.

## Output Files

- `*_imputed.csv` — the matrix with missing values filled.

## Notes

- Run this before `log2-transform`.
- Depends on the shared `column_detection` helper (`proteomics-common`).
