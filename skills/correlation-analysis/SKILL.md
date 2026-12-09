---
name: correlation-analysis
description: >
  Compute sample-to-sample correlations from a proteomics intensity matrix and
  generate quality-control visualizations (heatmap and/or clustermap). Use to
  assess reproducibility across replicates and detect outlier samples or batch
  effects before differential analysis. Operates on CSV/TSV/Excel matrices with
  identifier columns plus one column per sample.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "correlation_matrix.csv"
  - "*.png"
parameters:
  - name: input
    type: string
    description: Input data file (CSV, TSV, Excel)
    required: true
  - name: output_dir
    type: string
    description: Output directory for the matrix and plots
    required: true
  - name: correlation_method
    type: enum
    values: ["pearson", "spearman", "kendall"]
    description: Correlation method
    default: "pearson"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: create_heatmap
    type: boolean
    description: Render a correlation heatmap
    default: "false"
  - name: create_clustermap
    type: boolean
    description: Render a hierarchically clustered correlation map
    default: "false"
  - name: heatmap_annot
    type: boolean
    description: Annotate heatmap cells with correlation values
    default: "false"
  - name: show_column_report
    type: boolean
    description: Print a detected-columns report
    default: "false"
---

# Correlation Analysis

Calculate sample correlations and create quality-control visualizations.

**Script**: `scripts/correlation_analysis.py`
**Reference**: `references/correlation_analysis.md`

## Usage

```bash
python scripts/correlation_analysis.py --input log2_data.csv \
  --output_dir correlation_results --create_heatmap
```

Spearman with a clustered map and annotated cells:

```bash
python scripts/correlation_analysis.py --input data.csv --output_dir corr \
  --correlation_method spearman --create_clustermap --heatmap_annot
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input matrix (CSV/TSV/Excel) | required |
| `--output_dir` | Output directory | required |
| `--correlation_method` | `pearson` / `spearman` / `kendall` | `pearson` |
| `--id_columns` | Identifier columns | `Protein Gene` |
| `--create_heatmap` | Render heatmap | off |
| `--create_clustermap` | Render clustered map | off |
| `--heatmap_annot` | Annotate cells | off |
| `--show_column_report` | Print detected-column report | off |

## Process

1. Detect identifier vs. sample columns.
2. Compute the sample-by-sample correlation matrix with the chosen method.
3. Optionally render a heatmap and/or clustermap.
4. Write `correlation_matrix.csv` and any plots to the output directory.

## Output Files

- `correlation_matrix.csv` — sample correlation matrix.
- `*.png` — heatmap / clustermap images.

## Notes

- Run on log2-transformed data for best results.
- For a single one-shot heatmap from a matrix, see also `correlation-heatmap`.
- Depends on shared helpers in `proteomics-common`.
