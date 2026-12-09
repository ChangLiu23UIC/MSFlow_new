---
name: log2-transform
description: >
  Apply a log2 transformation, with optional quantile normalization, to a
  proteomics intensity matrix to normalize skewed intensity distributions
  ahead of correlation, differential expression, and statistical testing.
  Use after imputation (zero-filling) and before downstream analysis.
  Operates on CSV/TSV/Excel matrices with identifier columns plus one column
  per sample.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_log2.csv"
parameters:
  - name: input
    type: string
    description: Input data file (CSV, TSV, Excel)
    required: true
  - name: output
    type: string
    description: Output path for the log2-transformed matrix
    required: true
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: add_small_value
    type: number
    description: Small constant added before the log to avoid log2(0)
    default: "1.0"
  - name: show_column_report
    type: boolean
    description: Print a detected-columns report before transforming
    default: "false"
  - name: quantile_normalize
    type: boolean
    description: Apply quantile normalization after the log2 transform
    default: "false"
---

# Log2 Transformation

Apply `log2(x + c)` to the sample columns of a proteomics matrix to stabilize
variance and normalize the intensity distribution.

**Script**: `scripts/log2_transform.py`
**Reference**: `references/log2_transform.md`,
`references/quantile_normalization.md`

## Usage

```bash
python scripts/log2_transform.py --input imputed_data.csv --output log2_data.csv
```

With a custom pseudo-count and identifier columns:

```bash
python scripts/log2_transform.py --input data.csv --output log2_data.csv \
  --id_columns Protein Accession --add_small_value 0.5
```

With quantile normalization applied after the log2 transform:

```bash
python scripts/log2_transform.py --input data.csv --output log2_data.csv \
  --quantile_normalize
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input matrix (CSV/TSV/Excel) | required |
| `--output` | Output log2 CSV | required |
| `--id_columns` | Identifier columns | `Protein Gene` |
| `--add_small_value` | Pseudo-count added before log | `1.0` |
| `--show_column_report` | Print detected-column report | off |
| `--quantile_normalize` | Quantile-normalize after log2 | off |

## Process

1. Detect identifier vs. sample columns.
2. Add the pseudo-count to each sample value.
3. Apply `log2`.
4. If `--quantile_normalize` is set, force every sample column to share an
   identical intensity distribution via rank-based quantile normalization.
5. Write the transformed matrix.

## Output Files

- `*_log2.csv` — the log2-transformed matrix.

## Notes

- Run after `zero-filling`, before `correlation-analysis` / `deg-analysis`.
- Depends on the shared `column_detection` helper (`proteomics-common`).
