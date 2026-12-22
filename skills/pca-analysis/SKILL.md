---
name: pca-analysis
description: >
  Principal component analysis (PCA) of the samples of a proteomics matrix, and the
  other sample ordinations except UMAP: classical multidimensional scaling (MDS),
  principal coordinates analysis (PCoA / PCO) on Euclidean, correlation or
  Bray-Curtis distance, and t-SNE. Use for quality control, to see whether samples
  group by condition or batch, and to find outlier samples. Writes the score plot
  coloured by group (optional confidence ellipses, sample labels, group means,
  biplot arrows, 3D), a scree plot, and tables of scores, loadings, top loadings
  and explained variance. Can also ordinate proteins instead of samples. For UMAP
  use umap-visualization.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_scores.csv"
  - "*_scores.png"
  - "*_explained_variance.csv"
  - "*_scree.png"
  - "pca_loadings.csv"
  - "pca_top_loadings.csv"
  - "pca_top_loadings.png"
  - "*_scores_3d.png"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample (log2 intensities for PCA)
    required: true
  - name: output_dir
    type: string
    description: Folder for the tables and plots
    required: true
  - name: method
    type: enum
    values: ["pca", "mds", "pcoa", "tsne"]
    description: pca; mds (classical / metric MDS, cmdscale); pcoa (principal coordinates, the same calculation as mds, axes named PCo); tsne
    default: "pca"
  - name: of
    type: enum
    values: ["samples", "proteins"]
    description: What becomes a point. samples is the usual sample plot; proteins ordinates the rows
    default: "samples"
  - name: group_dict
    type: string
    description: JSON of group name to its sample columns, e.g. {"control":["s1","s2"],"treated":["s3","s4"]}. Colours the samples; when given, only these samples are used
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: n_components
    type: integer
    description: Number of components or axes to write (capped at samples minus one)
    default: "5"
  - name: scaling
    type: enum
    values: ["none", "center", "unit", "pareto"]
    description: Per protein before the ordination. center = subtract the mean (prcomp default), unit = z-score (unit variance), pareto = divide by the square root of the SD. PCA always centres. Not applied to Bray-Curtis
    default: "unit"
  - name: missing
    type: enum
    values: ["complete", "row_mean"]
    description: complete = use only proteins with a value in every sample; row_mean = fill a protein's missing values with its mean over the samples
    default: "complete"
  - name: distance
    type: enum
    values: ["euclidean", "correlation", "braycurtis"]
    description: Distance between points for mds, pcoa and tsne. correlation = 1 - Pearson r. braycurtis needs non-negative, not log-transformed abundances
    default: "euclidean"
  - name: pc_x
    type: integer
    description: Component on the x axis of the score plot
    default: "1"
  - name: pc_y
    type: integer
    description: Component on the y axis of the score plot
    default: "2"
  - name: plot_3d
    type: boolean
    description: Also draw a 3D plot of the first three axes
    default: "false"
  - name: ellipses
    type: boolean
    description: Draw a confidence ellipse around each group of three or more samples
    default: "false"
  - name: ellipse_level
    type: number
    description: Confidence level of the ellipses and of the Hotelling T2 outlier limit
    default: "0.95"
  - name: label_points
    type: boolean
    description: Write each sample's name beside its point
    default: "false"
  - name: group_means
    type: boolean
    description: Mark each group's mean on the score plot
    default: "false"
  - name: biplot
    type: boolean
    description: PCA only. Draw the top loadings as arrows on the score plot
    default: "false"
  - name: top_loadings
    type: integer
    description: PCA only. How many proteins with the largest absolute loading to list per component
    default: "10"
  - name: color_column
    type: string
    description: With of=proteins, a column of the table to colour the points by (for example cluster)
  - name: perplexity
    type: number
    description: t-SNE perplexity; 0 means min(30, (points - 1) / 3)
    default: "0"
  - name: seed
    type: integer
    description: Random seed for t-SNE
    default: "0"
  - name: title
    type: string
    description: Plot title
---

# PCA and other ordinations

Puts each sample at a point so that samples with similar protein profiles sit close together.
`--method pca` is the default; `mds`, `pcoa` and `tsne` cover the other ordinations papers use,
apart from UMAP (`umap-visualization`).

```bash
python scripts/pca_analysis.py --input log2_matrix.csv --output_dir pca \
  --group_dict '{"control":["C1","C2","C3"],"treated":["T1","T2","T3"]}' --ellipses --label_points

python scripts/pca_analysis.py --input lfq_matrix.csv --output_dir pcoa \
  --method pcoa --distance braycurtis --missing row_mean
```

## What it does

- **Samples**: every numeric column that is not in `--id_columns`, or exactly the samples named
  in `--group_dict` when that is given.
- **Missing values** (stated in the log): `complete` keeps only proteins measured in every
  sample; `row_mean` fills each protein's gaps with that protein's mean. No other imputation.
- **Scaling** per protein: `center`, `unit` (default, z-score), `pareto`, or `none`. Proteins
  that do not vary are dropped when scaling by the SD.
- **pca**: exact SVD (scikit-learn `PCA`, full solver). Eigenvalues use n - 1, as R `prcomp`;
  `--scaling center` reproduces `prcomp(t(x))`, `--scaling unit` reproduces
  `prcomp(t(x), scale. = TRUE)`.
- **mds / pcoa**: classical (Torgerson / Gower) scaling of the chosen distance, as R `cmdscale`.
  The two names give the same coordinates. Percent variance is each eigenvalue over the sum of
  the positive eigenvalues; negative eigenvalues (non-Euclidean distances such as Bray-Curtis)
  are reported and not corrected.
- **tsne**: scikit-learn `TSNE`, PCA start for Euclidean distance, random start for the others,
  fixed by `--seed`.
- **Outliers** (PCA): Hotelling's T2 over the two plotted components, flagged against
  A(n²-1)/(n(n-A)) F(level; A, n-A).
- **Ellipses**: normal-theory confidence ellipse of each group (as ggplot2
  `stat_ellipse(type = "norm")`), groups of three or more.

## Output files (in `output_dir`; the prefix is the method)

- `pca_scores.csv` — one row per sample: `sample`, `group`, `PC1`…, `hotelling_T2`, `outlier`
  (`mds_scores.csv`, `pcoa_scores.csv`, `tsne_scores.csv` for the other methods).
- `pca_explained_variance.csv` — `component`, `eigenvalue`, `explained_variance_percent`,
  `cumulative_percent` (also for mds and pcoa).
- `pca_loadings.csv` — the identifier columns and the loading of each protein on each component.
- `pca_top_loadings.csv`, `pca_top_loadings.png` — the largest loadings per component.
- `pca_scores.png` — the score plot; `pca_scree.png` — variance per component;
  `pca_scores_3d.png` with `--plot_3d`.

## What it does not do

- No UMAP (use `umap-visualization`), no non-metric MDS (NMDS), no PERMANOVA.
- No Lingoes or Cailliez correction of negative PCoA eigenvalues, and no "standardise by total"
  before Bray-Curtis: normalise first with `normalize-matrix`.
- No imputation beyond the row mean; impute first if you need a left-censored model.
- t-SNE has no explained variance and no loadings.
- It does not remove the outliers it flags.
