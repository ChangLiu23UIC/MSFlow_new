---
name: barplot-protein-identification
description: >
  Create publication-quality bar plots showing the number of proteins identified
  in each sample, with scientific journal styling, value labels, and a summary
  statistics box. Use to visualize and QC identification depth across samples
  from an intensity matrix, where a protein counts as identified in a sample if
  its value is non-zero and not missing.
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
  - name: input
    type: string
    description: Input data file (CSV, TSV, Excel)
    required: true
  - name: output
    type: string
    description: Output plot file (PNG, PDF, SVG)
    required: true
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: title
    type: string
    description: Plot title
    default: "Protein Identification Across Samples"
  - name: color_palette
    type: string
    description: Matplotlib colormap for bars
    default: "viridis"
  - name: figwidth
    type: number
    description: Figure width in inches
    default: "10"
  - name: figheight
    type: number
    description: Figure height in inches
    default: "6"
---

# Protein Identification Bar Plot

Bar plot of the number of proteins identified per sample, with scientific
journal-level styling.

**Script**: `scripts/barplot_protein_identification.py`
**Reference**: `references/barplot_protein_identification.md`

## Usage

```bash
python scripts/barplot_protein_identification.py \
  --input search_results.csv --output protein_id_barplot.png
```

Publication-ready PDF with custom styling:

```bash
python scripts/barplot_protein_identification.py --input data.xlsx \
  --output figure_1.pdf --title "Protein Identification by Condition" \
  --color_palette plasma --figwidth 8.5 --figheight 5.5
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input matrix (CSV/TSV/Excel) | required |
| `--output` | Output plot (PNG/PDF/SVG) | required |
| `--id_columns` | Identifier columns | `Protein Gene` |
| `--title` | Plot title | `Protein Identification Across Samples` |
| `--color_palette` | Matplotlib colormap | `viridis` |
| `--figwidth` | Figure width (in) | `10` |
| `--figheight` | Figure height (in) | `6` |

## Definition of "Identified"

A protein is counted as identified in a sample when its intensity is **not NaN**
and **not zero**.

## Process

1. Treat all non-identifier columns as samples.
2. Count identified proteins per sample.
3. Render a styled bar chart with value labels and a summary box.
4. Save the figure at 300 DPI.

## Output Files

- `*.png` / `*.pdf` / `*.svg` — the bar plot.

## Notes

- For protein/peptide/PSM counts with replicate grouping and SD error bars, see
  the `id-count-summary` skill.
