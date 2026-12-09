---
name: deg-volcano-plot
description: >-
  Render a publication-quality volcano plot from differential expression (DEG)
  results, plotting log2 fold change against -log10 adjusted p-value with
  features color-coded as up-regulated, down-regulated, or not significant.
  Use this skill when the user wants to visualize DEG/limma/DESeq2 output,
  inspect which proteins or genes are significantly changed, evaluate fold
  change and significance thresholds, or highlight specific features of
  interest. Triggers: "volcano plot", "DEG plot", "differential expression
  plot", "significant proteins", "up/down regulated", "highlight gene".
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
    description: Input DEG results file (CSV/TSV/TXT/Excel).
  - name: output
    type: str
    required: true
    description: Output plot file (PNG, PDF, or SVG).
  - name: logfc_col
    type: str
    required: false
    description: Log2 fold change column name. Default "log2FoldChange".
  - name: padj_col
    type: str
    required: false
    description: Adjusted p-value column name. Default "padj".
  - name: fc_threshold
    type: float
    required: false
    description: Absolute log2FC cutoff for significance. Default 1.0.
  - name: padj_threshold
    type: float
    required: false
    description: Adjusted p-value cutoff for significance. Default 0.05.
  - name: label_col
    type: str
    required: false
    description: Column with feature names used for labeling highlighted points.
  - name: highlight
    type: str
    required: false
    description: Comma-separated feature names to highlight and label.
  - name: title
    type: str
    required: false
    description: Plot title. Default "Volcano Plot".
---

# DEG Volcano Plot

Render a volcano plot from differential expression results. Each feature is
plotted as log2 fold change (x) versus -log10 adjusted p-value (y) and colored
by category: up-regulated, down-regulated, or not significant. Threshold guide
lines mark the fold change and significance cutoffs, and specific features of
interest can be highlighted and labeled.

## Usage

```bash
python scripts/deg_volcano_plot.py --deg_results deg_results.csv \
    --output volcano_plot.png
```

## Parameters

| Parameter          | Type           | Default          | Description                                            |
| ------------------ | -------------- | ---------------- | ------------------------------------------------------ |
| `--deg_results`    | str (required) | —                | Input DEG results file (CSV/TSV/TXT/Excel).            |
| `--output`         | str (required) | —                | Output plot file (PNG, PDF, SVG).                      |
| `--logfc_col`      | str            | `log2FoldChange` | Log2 fold change column name.                          |
| `--padj_col`       | str            | `padj`           | Adjusted p-value column name.                          |
| `--fc_threshold`   | float          | `1.0`            | Absolute log2FC cutoff for significance.               |
| `--padj_threshold` | float          | `0.05`           | Adjusted p-value cutoff for significance.              |
| `--label_col`      | str            | `None`           | Column with feature names for labeling (e.g. Gene).    |
| `--highlight`      | str            | `None`           | Comma-separated feature names to highlight and label.  |
| `--title`          | str            | `Volcano Plot`   | Plot title.                                            |

## Process

1. **Load data**: Read the input table (CSV/TSV/TXT/Excel) into a DataFrame.
2. **Transform significance**: Compute -log10(adjusted p-value), guarding
   against zeros and non-positive values with a small floor.
3. **Classify features**: Label each row "Up" (`logFC >= fc_threshold` and
   `padj <= padj_threshold`), "Down" (`logFC <= -fc_threshold` and
   `padj <= padj_threshold`), or "NS" otherwise.
4. **Plot**: Draw a scatter of log2FC vs -log10(padj) colored by category, add
   dashed threshold guide lines for the fold change and significance cutoffs.
5. **Highlight**: If `--highlight` and `--label_col` are given, draw the named
   features in a distinct color and annotate them with their labels.
6. **Save and summarize**: Save the figure at 300 dpi and print the Up/Down/NS
   counts.

## Examples

Custom column names and thresholds:

```bash
python scripts/deg_volcano_plot.py --deg_results data.tsv --output volcano.png \
    --logfc_col log2FC --padj_col adj.P.Val --fc_threshold 1.5 \
    --padj_threshold 0.01
```

Highlight and label specific genes:

```bash
python scripts/deg_volcano_plot.py --deg_results data.csv --output volcano.pdf \
    --label_col Gene --highlight TP53,MYC,CDKN1A --title "Treatment vs Control"
```

## Output Files

- **Volcano figure**: `<output>` (PNG, PDF, or SVG) at 300 dpi.

## Notes

- Column names are not hard-coded; use `--logfc_col` and `--padj_col` to match
  common variants such as `log2FC`/`logFC` and `padj`/`adj.P.Val`/`FDR`.
- Always use multiple-testing-adjusted p-values for `--padj_col`; the y-axis is
  labeled accordingly.
- Highlighting requires both `--highlight` and `--label_col`; the labels are
  matched against the values in `--label_col`.
- Adjusted p-values equal to zero are floored before the -log10 transform so
  they remain plottable rather than becoming infinite.
- Rows with non-numeric fold change values are dropped from the plot.
