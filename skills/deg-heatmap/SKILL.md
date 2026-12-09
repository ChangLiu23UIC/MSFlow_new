---
name: deg-heatmap
description: >-
  Select the top differentially expressed genes/proteins (ranked by a statistic
  such as adjusted p-value) and render a row-scaled, hierarchically clustered
  heatmap of their expression across samples. Use this skill when the user wants
  to visualize DEG expression patterns, inspect co-regulated feature clusters,
  validate differential-expression results against the underlying intensities,
  or produce a publication-quality heatmap of significant features. Triggers:
  "DEG heatmap", "differential expression heatmap", "top genes heatmap",
  "cluster significant proteins", "heatmap of DE results".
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
parameters:
  - name: deg_results
    type: str
    required: true
    description: DEG results file with identifier and statistic columns.
  - name: expression_data
    type: str
    required: true
    description: Expression data file with identifier and sample columns.
  - name: output
    type: str
    required: true
    description: Output figure file (PNG, PDF, or SVG).
  - name: id_col
    type: str
    required: false
    description: Feature identifier column. Default "Gene".
  - name: stat_col
    type: str
    required: false
    description: Statistic column to rank features by. Default "padj".
  - name: top_n
    type: int
    required: false
    description: Number of top features to plot. Default 50.
  - name: sample_columns
    type: list[str]
    required: false
    description: >-
      Sample columns in the expression data. Default: inferred numeric columns.
  - name: no_cluster
    type: bool
    required: false
    description: Disable hierarchical clustering. Default false (clustered).
  - name: title
    type: str
    required: false
    description: Figure title. Default "DEG Heatmap".
---

# DEG Heatmap

Select the top differentially expressed features ranked by a statistic (e.g.
adjusted p-value), build an expression matrix restricted to those features, and
render a row-scaled, hierarchically clustered heatmap. Useful for visualizing
DEG expression patterns, discovering co-regulated clusters, and validating
differential-expression results against the underlying intensities.

## Usage

```bash
python scripts/deg_heatmap.py --deg_results deg.csv \
    --expression_data expression.csv --output deg_heatmap.png
```

## Parameters

| Parameter           | Type           | Default      | Description                                          |
| ------------------- | -------------- | ------------ | ---------------------------------------------------- |
| `--deg_results`     | str (required) | —            | DEG results file (CSV/TSV/TXT/Excel).                |
| `--expression_data` | str (required) | —            | Expression data file (CSV/TSV/TXT/Excel).            |
| `--output`          | str (required) | —            | Output figure file (PNG, PDF, SVG).                  |
| `--id_col`          | str            | `Gene`       | Feature identifier column.                           |
| `--stat_col`        | str            | `padj`       | Statistic column used to rank features (ascending).  |
| `--top_n`           | int            | `50`         | Number of top features to plot.                      |
| `--sample_columns`  | list[str]      | inferred     | Sample columns; default is inferred numeric columns. |
| `--no_cluster`      | flag           | `False`      | Disable hierarchical clustering.                     |
| `--title`           | str            | `DEG Heatmap`| Figure title.                                        |

## Process

1. **Load data**: Read the DEG results and expression tables
   (CSV/TSV/TXT/Excel) into DataFrames.
2. **Select features**: Rank by `--stat_col` ascending (smallest p-values
   first) and take the top `--top_n` identifiers from `--id_col`.
3. **Resolve samples**: Use `--sample_columns` if given, otherwise infer the
   numeric, non-identifier columns of the expression data.
4. **Build matrix**: Restrict the expression data to the selected features and
   sample columns, producing a features-by-samples numeric matrix indexed by
   feature id.
5. **Render heatmap**: Z-score each row across samples, then draw a clustered
   heatmap with `sns.clustermap` (or `sns.heatmap` when `--no_cluster`), and
   save at 300 dpi.
6. **Summarize**: Print how many features were plotted across how many samples.

## Examples

Plot the top 30 features by p-value:

```bash
python scripts/deg_heatmap.py --deg_results deg.tsv \
    --expression_data expr.tsv --output heatmap.png --top_n 30
```

Use explicit sample columns and a custom identifier column:

```bash
python scripts/deg_heatmap.py --deg_results deg.csv \
    --expression_data expr.csv --output heatmap.pdf \
    --id_col Protein --sample_columns Control1 Control2 Treat1 Treat2
```

Disable clustering and rank by a different statistic:

```bash
python scripts/deg_heatmap.py --deg_results deg.xlsx \
    --expression_data expr.xlsx --output heatmap.svg \
    --no_cluster --stat_col pvalue
```

## Output Files

- **Heatmap figure**: `<output>` (PNG, PDF, or SVG) at 300 dpi, with row and
  column dendrograms when clustering is enabled.

## Notes

- Features are ranked ascending by `--stat_col`, which is correct for p-values
  and adjusted p-values (smallest = most significant first).
- Rows are z-scored across samples by default so the heatmap emphasizes
  expression pattern over absolute magnitude; the diverging `vlag` palette is
  centered at zero.
- Identifiers present in the DEG results but missing from the expression data
  are skipped silently; the matrix keeps only features found in both tables.
- Sample values are coerced to numeric; non-numeric entries become `NaN`, and
  rows that are entirely missing are dropped before plotting.
- Clustering requires at least a few features and samples; for very small
  matrices use `--no_cluster`.
