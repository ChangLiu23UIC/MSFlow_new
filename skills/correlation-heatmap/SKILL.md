---
name: correlation-heatmap
description: >-
  Compute a pairwise sample-by-sample correlation matrix across proteins and
  render a publication-quality heatmap (optionally with hierarchical
  clustering). Use this skill when the user wants to assess sample similarity,
  detect outlier samples or batch effects, evaluate technical replicate
  reproducibility, or visualize correlations between samples in a proteomics
  intensity table. Triggers: "correlation heatmap", "sample correlation",
  "correlation matrix", "how similar are my samples", "QC clustering",
  "replicate reproducibility".
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*.png"
  - "*.pdf"
  - "*.svg"
  - "*_correlation_matrix.csv"
parameters:
  - name: input
    type: str
    required: true
    description: Input data file (CSV/TSV/TXT/Excel).
  - name: output
    type: str
    required: true
    description: Output plot file (PNG, PDF, or SVG).
  - name: method
    type: enum(pearson|spearman|kendall)
    required: false
    description: Correlation method. Default pearson.
  - name: id_columns
    type: list[str]
    required: false
    description: Identifier (non-sample) columns. Default ["Protein", "Gene"].
  - name: title
    type: str
    required: false
    description: Plot title. Default "Sample Correlation Heatmap".
  - name: cmap
    type: str
    required: false
    description: Color palette. Default viridis.
  - name: annot
    type: bool
    required: false
    description: Annotate cells with correlation values. Default false.
  - name: cluster
    type: bool
    required: false
    description: Apply hierarchical clustering (clustermap). Default false.
---

# Correlation Heatmap

Compute a sample-by-sample correlation matrix across proteins and render it as
a heatmap. Useful for quality control: assessing sample similarity, detecting
outliers and batch effects, and verifying replicate reproducibility.

## Usage

```bash
python scripts/correlation_heatmap.py --input proteomics_data.csv \
    --output correlation_plot.png
```

## Parameters

| Parameter      | Type                          | Default                     | Description                                          |
| -------------- | ----------------------------- | --------------------------- | ---------------------------------------------------- |
| `--input`      | str (required)                | —                           | Input data file (CSV/TSV/TXT/Excel).                 |
| `--output`     | str (required)                | —                           | Output plot file (PNG, PDF, SVG).                    |
| `--method`     | enum(pearson/spearman/kendall) | `pearson`                  | Correlation method.                                  |
| `--id_columns` | list[str]                     | `Protein Gene`              | Identifier columns to exclude from samples.          |
| `--title`      | str                           | `Sample Correlation Heatmap` | Plot title.                                          |
| `--cmap`       | str                           | `viridis`                   | Color palette (viridis, coolwarm, plasma, etc.).     |
| `--annot`      | flag                          | `False`                     | Annotate cells with correlation values.              |
| `--cluster`    | flag                          | `False`                     | Apply hierarchical clustering (clustermap).          |

## Process

1. **Load data**: Read the input table (CSV/TSV/TXT/Excel) into a DataFrame.
2. **Select samples**: All columns except `--id_columns` are treated as
   samples; values are coerced to numeric.
3. **Compute correlation**: Calculate the pairwise correlation between samples
   across proteins using the selected method.
4. **Write matrix**: Save the correlation matrix to
   `<output_stem>_correlation_matrix.csv`.
5. **Render heatmap**: Draw the heatmap with `sns.heatmap`, or
   `sns.clustermap` when `--cluster` is set, and save at 300 dpi.
6. **Summarize**: Print sample count, method, and mean off-diagonal
   correlation.

## Examples

Spearman correlation with annotated values:

```bash
python scripts/correlation_heatmap.py --input data.tsv --output corr.png \
    --method spearman --annot
```

Clustered heatmap with a diverging palette:

```bash
python scripts/correlation_heatmap.py --input data.xlsx --output corr.pdf \
    --cluster --cmap coolwarm
```

Custom identifier columns:

```bash
python scripts/correlation_heatmap.py --input data.csv --output corr.png \
    --id_columns Accession Description
```

## Output Files

- **Heatmap figure**: `<output>` (PNG, PDF, or SVG) at 300 dpi.
- **Correlation matrix**: `<output_stem>_correlation_matrix.csv`, the full
  square sample-by-sample correlation table.

## Notes

- Sample columns are every column except `--id_columns`; non-numeric entries
  are coerced to `NaN` before correlating.
- The diagonal of the correlation matrix is always 1.0.
- Use `--annot` only for small sample sets (roughly <= 20); annotations become
  unreadable on large matrices.
- For correlation matrices a diverging palette such as `coolwarm` centered at
  zero is often more interpretable than the default `viridis`.
- Pearson assumes linear, normally distributed data; Spearman and Kendall are
  rank-based and more robust to outliers.
