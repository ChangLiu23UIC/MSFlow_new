---
name: umap-visualization
description: >-
  Project samples from a proteomics intensity table into a 2D UMAP embedding
  and render a publication-quality scatter plot. Each sample is treated as a
  point (the intensity matrix is transposed), so the plot reveals sample
  relationships, clusters, batch effects, and outliers. Use this skill when the
  user wants to visualize sample structure with a non-linear dimensionality
  reduction, compare groups or replicates, or detect outlier samples. Triggers:
  "UMAP", "UMAP plot", "dimensionality reduction", "embed my samples",
  "visualize sample clusters", "non-linear projection".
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
    type: str
    required: true
    description: Input data file (CSV/TSV/TXT/Excel).
  - name: output
    type: str
    required: true
    description: Output plot file (PNG, PDF, or SVG).
  - name: id_columns
    type: list[str]
    required: false
    description: Identifier (non-sample) columns. Default ["Protein", "Gene"].
  - name: n_neighbors
    type: int
    required: false
    description: Size of the local neighborhood. Default 15.
  - name: min_dist
    type: float
    required: false
    description: Minimum distance between embedded points. Default 0.1.
  - name: metric
    type: str
    required: false
    description: Distance metric (correlation, euclidean, cosine, ...). Default correlation.
  - name: title
    type: str
    required: false
    description: Plot title. Default "UMAP Projection of Proteomics Data".
---

# UMAP Visualization

Project the samples of a proteomics intensity table into a 2D UMAP embedding
and render a publication-quality scatter plot. The intensity matrix is
transposed so each **sample** becomes one point, exposing sample similarity,
clusters, batch effects, and outliers while preserving both local and global
structure.

## Usage

```bash
python scripts/umap_visualization.py --input proteomics_data.csv \
    --output umap_plot.png
```

## Parameters

| Parameter       | Type           | Default                              | Description                                       |
| --------------- | -------------- | ------------------------------------ | ------------------------------------------------- |
| `--input`       | str (required) | —                                    | Input data file (CSV/TSV/TXT/Excel).              |
| `--output`      | str (required) | —                                    | Output plot file (PNG, PDF, SVG).                 |
| `--id_columns`  | list[str]      | `Protein Gene`                       | Identifier columns to exclude from samples.       |
| `--n_neighbors` | int            | `15`                                 | Size of the local neighborhood (local vs global). |
| `--min_dist`    | float          | `0.1`                                | Minimum distance between embedded points.         |
| `--metric`      | str            | `correlation`                        | Distance metric (correlation, euclidean, cosine). |
| `--title`       | str            | `UMAP Projection of Proteomics Data` | Plot title.                                       |

## Process

1. **Load data**: Read the input table (CSV/TSV/TXT/Excel) into a DataFrame.
2. **Build matrix**: All columns except `--id_columns` are treated as samples;
   values are coerced to numeric, missing entries filled with zero, and the
   matrix is transposed so each sample is one row (`prepare_matrix`).
3. **Run UMAP**: Compute the 2D embedding with `umap-learn` (`run_umap`). The
   neighbor count is automatically capped below the sample count for small
   datasets.
4. **Plot embedding**: Draw the 2D scatter plot, coloring and annotating each
   point by sample name, and save at 300 dpi (`plot_embedding`).

## Examples

Tighter clusters with the euclidean metric:

```bash
python scripts/umap_visualization.py --input data.tsv --output umap.png \
    --metric euclidean --min_dist 0.05
```

Emphasize global structure with more neighbors:

```bash
python scripts/umap_visualization.py --input data.xlsx --output umap.pdf \
    --n_neighbors 30
```

Custom identifier columns and title:

```bash
python scripts/umap_visualization.py --input data.csv --output umap.png \
    --id_columns Accession Description --title "Cohort UMAP"
```

## Output Files

- **UMAP figure**: `<output>` (PNG, PDF, or SVG) at 300 dpi, one labeled point
  per sample.

## Dependencies

- Requires the **`umap-learn`** package (imported as `umap`). Install with
  `pip install umap-learn`.
- Also requires `pandas`, `numpy`, and `matplotlib`.

## Notes

- Samples are the points: the table is transposed so the embedding describes
  how samples relate across all proteins.
- The UMAP computation (`run_umap`) and plotting (`plot_embedding`) are kept in
  separate functions; only `run_umap` uses `umap-learn`, so the data
  preparation and plotting can run without it installed.
- For small datasets `n_neighbors` is automatically reduced to be strictly less
  than the number of samples.
- `correlation` is a strong default metric for expression data; try
  `euclidean` or `cosine` and vary `n_neighbors`/`min_dist` to probe stability.
- Results depend on a random seed (fixed at 42 for reproducibility); rerun with
  different parameters to confirm clusters are robust.
