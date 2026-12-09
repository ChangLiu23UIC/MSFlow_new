---
name: pca-analysis
description: >
  Run principal component analysis on a proteomics intensity matrix and plot
  samples in PC space, colored by group, to assess clustering, batch effects,
  and outliers. Use for QC and unsupervised structure exploration. Complements
  umap-visualization with a linear, variance-ranked projection and exports the
  PC coordinates and explained-variance ratios.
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
  - "pca_coordinates.csv"
parameters:
  - name: input
    type: string
    description: Input intensity matrix (samples as columns)
    required: true
  - name: output
    type: string
    description: Output path for the PCA plot
    required: true
  - name: group_dict
    type: string
    description: JSON mapping of group name to its sample columns, for coloring
  - name: n_components
    type: number
    description: Number of principal components to compute
    default: "2"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: scale
    type: boolean
    description: Standardize features before PCA
    default: "true"
---

# PCA Analysis

Project samples onto principal components and visualize the leading axes of
variation.

## Usage

```bash
python scripts/pca_analysis.py --input log2_data.csv --output pca.png \
  --group_dict '{"case":["C1","C2","C3"],"control":["K1","K2","K3"]}'
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input | string | yes | - | Input matrix |
| output | string | yes | - | Output plot path |
| group_dict | string | no | - | JSON group → samples for coloring |
| n_components | number | no | 2 | Components to compute |
| id_columns | string | no | Protein Gene | Identifier columns |
| scale | boolean | no | true | Standardize before PCA |

## Process

1. Detect identifier vs. sample columns; transpose to samples-as-rows.
2. Optionally standardize features.
3. Fit PCA and project samples.
4. Plot PC1 vs PC2 (colored by group) and export coordinates.

## Output Files

- `*.png` / `*.pdf` / `*.svg` — the PCA scatter plot.
- `pca_coordinates.csv` — per-sample PC scores and explained variance.

## Notes

- Use for QC alongside `correlation-heatmap` and after `batch-correction`.
- Depends on the shared `column_detection` helper (`proteomics-common`).
