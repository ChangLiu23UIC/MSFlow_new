---
name: plsda-analysis
description: >
  Supervised projection of samples onto the axes that best separate known groups:
  partial least squares discriminant analysis (PLS-DA), a sparse variant in the
  manner of sPLS-DA that keeps the top N proteins per component, and discriminant
  analysis on principal components (PCA-LDA / PCA-DA). Use when a paper shows a
  PLS-DA, sPLS-DA or discriminant analysis score plot, VIP scores, R2/Q2, or a
  permutation test of the model. Unit-variance or Pareto scaling. Writes the score
  plot, VIP table and plot, cross-validated Q2, R2 and accuracy, and a permutation
  test of the class labels. For an unsupervised view use pca-analysis.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_scores.csv"
  - "*_scores.png"
  - "plsda_vip.csv"
  - "plsda_vip.png"
  - "plsda_performance.csv"
  - "*_summary.csv"
  - "*_permutations.csv"
  - "*_permutations.png"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample (log2 intensities)
    required: true
  - name: output_dir
    type: string
    description: Folder for the tables and plots
    required: true
  - name: group_dict
    type: string
    description: JSON of class name to its sample columns, e.g. {"control":["s1","s2","s3"],"treated":["s4","s5","s6"]}. Two or more groups, each sample in one group
    required: true
  - name: method
    type: enum
    values: ["plsda", "pca_lda"]
    description: plsda = PLS-DA (or its sparse variant with sparse_top_n); pca_lda = linear discriminant analysis on the first principal components
    default: "plsda"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: n_components
    type: integer
    description: Number of latent variables (plsda), or of principal components given to the discriminant analysis (pca_lda)
    default: "2"
  - name: scaling
    type: enum
    values: ["unit", "pareto", "center"]
    description: Per protein. unit = unit variance (autoscaling), pareto = divide by the square root of the SD, center = mean-centre only
    default: "unit"
  - name: missing
    type: enum
    values: ["complete", "row_mean"]
    description: complete = use only proteins with a value in every sample; row_mean = fill a protein's missing values with its mean
    default: "complete"
  - name: sparse_top_n
    type: integer
    description: Sparse PLS-DA. Keep only this many proteins (largest weights) on each component; 0 = ordinary PLS-DA
    default: "0"
  - name: cv_folds
    type: integer
    description: Folds of the stratified cross-validation (capped at the size of the smallest group)
    default: "7"
  - name: n_permutations
    type: integer
    description: Number of label shuffles in the permutation test; 0 skips it
    default: "100"
  - name: top_vip
    type: integer
    description: How many proteins the VIP plot shows
    default: "20"
  - name: ellipses
    type: boolean
    description: Draw a confidence ellipse around each group of three or more samples
    default: "false"
  - name: ellipse_level
    type: number
    description: Confidence level of the ellipses
    default: "0.95"
  - name: label_points
    type: boolean
    description: Write each sample's name beside its point
    default: "false"
  - name: seed
    type: integer
    description: Random seed for the folds and the permutations
    default: "0"
  - name: title
    type: string
    description: Title of the score plot
---

# PLS-DA and discriminant analysis

Finds the directions in protein space that separate the groups you name, plots the samples on
them, says which proteins drive the separation (VIP), and checks by cross-validation and by
shuffling the labels whether the separation is more than overfitting.

```bash
python scripts/plsda_analysis.py --input log2_matrix.csv --output_dir plsda \
  --group_dict '{"healthy":["H1","H2","H3","H4"],"disease":["D1","D2","D3","D4"]}' \
  --scaling pareto --ellipses

python scripts/plsda_analysis.py --input log2_matrix.csv --output_dir splsda \
  --group_dict '{"healthy":["H1","H2","H3","H4"],"disease":["D1","D2","D3","D4"]}' --sparse_top_n 50
```

## What it does

- **PLS-DA**: scikit-learn `PLSRegression` of the scaled matrix on one 0/1 column per group. A
  sample is given to the class with the largest predicted value.
- **VIP** by the usual formula (Wold 2001); the mean of VIP² over all proteins is 1, and VIP > 1
  is the customary mark of an important protein.
- **R2X, R2Y** from the model on all samples; **Q2** = 1 − PRESS/TSS and **accuracy** from a
  stratified k-fold cross-validation in which the scaling is learnt from the training samples
  only.
- **Permutation test**: the labels are shuffled `n_permutations` times and the whole
  cross-validation repeated; p = (1 + shuffles at least as good) / (1 + shuffles), for Q2 and
  for accuracy.
- **Sparse variant** (`--sparse_top_n N`): on each component only the N largest weights are kept
  and the rest set to zero (hard threshold). mixOmics sPLS-DA chooses the kept proteins the same
  way (`keepX`) but by soft-thresholding (a lasso penalty), which also shrinks the kept weights,
  so the scores are close to but not the same as mixOmics'.
- **pca_lda**: PCA to `n_components` components, then linear discriminant analysis
  (scikit-learn); the score plot shows the discriminant axes (groups − 1 of them). No VIP, R2 or
  Q2; accuracy and its permutation test are reported.
- **Missing values**: `complete` (default) or `row_mean`, stated in the log.

## Output files (in `output_dir`)

- `plsda_scores.csv` — `sample`, `group`, `LV1`…, `predicted_group_cv` (the class given to the
  sample when it was held out). `pca_lda_scores.csv` has `LD1`….
- `plsda_vip.csv` — identifier columns, `VIP`, `weight_LV1`…, and `selected` for the sparse model;
  sorted by VIP.
- `plsda_performance.csv` — `components`, `R2X`, `R2Y`, `Q2` (cumulative, for 1…n components).
- `plsda_summary.csv` — `metric`, `value`: sizes, R2X, R2Y, Q2, `cv_accuracy`,
  `cv_balanced_accuracy`, `permutation_p_Q2`, `permutation_p_accuracy`.
- `plsda_permutations.csv` / `.png` — Q2 and accuracy of every shuffle, and their histogram with
  the observed value.
- `plsda_scores.png`, `plsda_vip.png`.

## What it does not do

- No OPLS-DA (orthogonal signal correction), no tuning of the number of components or of
  `sparse_top_n` (choose them, and read Q2 in `plsda_performance.csv`).
- Q2 here is 1 − PRESS/TSS of the n-component model, as in ropls and mixOmics `perf`; SIMCA's
  cumulative product over components can differ slightly.
- With few samples and thousands of proteins PLS-DA separates any labels: trust the
  cross-validated numbers and the permutation p, not the score plot.
- It is not a differential test; use `deg-analysis` or `statistical-testing` for p-values per
  protein.
