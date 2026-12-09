---
name: batch-correction
description: >
  Remove batch effects from a proteomics intensity matrix while preserving
  biological condition differences, using ComBat or a limma-style linear
  removal. Use for multi-batch experiments where samples were processed or
  acquired in separate runs and batch is a known confounder. Batches (and
  optionally the biological condition to preserve) are supplied as JSON maps.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_batch_corrected.csv"
  - "batch_correction_log.txt"
parameters:
  - name: input
    type: string
    description: Input (preferably log-transformed) intensity matrix
    required: true
  - name: output
    type: string
    description: Output path for the batch-corrected matrix
    required: true
  - name: batch_map
    type: string
    description: JSON mapping of sample column to batch label
    required: true
  - name: method
    type: enum
    values: ["combat", "limma", "median-center"]
    description: Batch-correction method
    default: "combat"
  - name: condition_map
    type: string
    description: JSON mapping of sample column to biological condition to preserve
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
---

# Batch-Effect Correction

Adjust a proteomics matrix to remove inter-batch technical variation while
keeping condition-driven differences intact.

## Usage

```bash
python scripts/batch_correction.py --input log2_data.csv \
  --output log2_data_batch_corrected.csv \
  --batch_map '{"S1":"b1","S2":"b1","S3":"b2","S4":"b2"}' \
  --condition_map '{"S1":"case","S2":"ctrl","S3":"case","S4":"ctrl"}' \
  --method combat
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input | string | yes | - | Input matrix (log-space recommended) |
| output | string | yes | - | Output corrected matrix |
| batch_map | string | yes | - | JSON sample → batch map |
| method | enum | no | combat | combat, limma, median-center |
| condition_map | string | no | - | JSON sample → condition to preserve |
| id_columns | string | no | Protein Gene | Identifier columns |

## Process

1. Detect identifier vs. sample columns and parse the batch map.
2. Fit the batch model (preserving condition if supplied).
3. Subtract estimated batch effects.
4. Write the corrected matrix.

## Output Files

- `*_batch_corrected.csv` — the corrected matrix.
- `batch_correction_log.txt` — method, batches, and diagnostics.

## Notes

- Run after `log2-transform`, before differential analysis. Verify with
  `pca-analysis` / `correlation-heatmap` before and after.
