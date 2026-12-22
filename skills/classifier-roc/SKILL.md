---
name: classifier-roc
description: >
  Train and cross-validate a two-class classifier on protein abundance and
  report ROC curves and AUROC: logistic regression (L1 / LASSO or L2), random
  forest, support vector machine (SVM) or k-nearest neighbours (kNN), with
  repeated stratified k-fold or Monte Carlo cross-validation, optional
  recursive feature elimination (RFE) for panel selection and an optional
  hold-out test set. Also gives every protein's single-marker AUROC with a
  bootstrap confidence interval and a permutation p-value. Use when a paper
  builds a biomarker panel or machine-learning classifier, reports accuracy,
  sensitivity, specificity, AUC or Cohen's kappa, or draws a ROC curve for one
  protein or a panel between two groups.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "cv_metrics.csv"
  - "roc_curve.png"
  - "pr_curve.png"
  - "feature_importance.csv"
  - "single_marker_auc.csv"
  - "*.csv"
parameters:
  - name: input
    type: string
    description: Abundance matrix (identifier columns, one numeric column per sample), log2 values preferred
    required: true
  - name: output_dir
    type: string
    description: Folder for the tables and plots
    required: true
  - name: group_dict
    type: string
    description: >
      JSON with exactly two classes and their sample columns, e.g.
      {"control": ["s1","s2","s3"], "case": ["s4","s5","s6"]}. The second class is the positive one.
    required: true
  - name: positive_class
    type: string
    description: The class counted as positive for sensitivity and AUROC (default is the second class in group_dict)
  - name: id_columns
    type: string
    description: Identifier columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: models
    type: string
    description: >
      One or more classifiers, comma-separated, from logistic_l1 (LASSO), logistic_l2 (ridge),
      random_forest, svm, knn. Each is cross-validated on the same splits and drawn in the same plots.
    default: "logistic_l2"
  - name: cv
    type: enum
    values: ["repeated_kfold", "monte_carlo"]
    description: repeated_kfold = stratified k-fold repeated with new shuffles; monte_carlo = repeated random stratified train/test splits
    default: "repeated_kfold"
  - name: n_splits
    type: integer
    description: Number of folds for repeated_kfold (at most the size of the smaller class)
    default: "5"
  - name: n_repeats
    type: integer
    description: Repeats of the k-fold, or the number of random splits for monte_carlo
    default: "10"
  - name: test_fraction
    type: number
    description: monte_carlo only, the share of samples tested in each split
    default: "0.3"
  - name: holdout_fraction
    type: number
    description: Share of samples set aside first as a test set that cross-validation never sees (0 = none)
    default: "0"
  - name: rfe_features
    type: integer
    description: Recursive feature elimination down to this many proteins, done inside every training part (0 = off)
    default: "0"
  - name: features
    type: string
    description: Use only these proteins or genes, comma-separated, as the panel
  - name: max_missing_fraction
    type: number
    description: Proteins missing in more than this share of samples are dropped before anything else
    default: "0.5"
  - name: regularization
    type: number
    description: C of logistic regression and SVM; smaller means stronger regularisation
    default: "1.0"
  - name: svm_kernel
    type: enum
    values: ["linear", "rbf"]
    description: Kernel of the SVM
    default: "linear"
  - name: n_estimators
    type: integer
    description: Number of trees in the random forest
    default: "500"
  - name: n_neighbors
    type: integer
    description: k of k-nearest neighbours
    default: "5"
  - name: balanced
    type: boolean
    description: Weight the classes by inverse frequency (logistic regression, random forest, SVM); for unequal class sizes
    default: "false"
  - name: skip_single_marker
    type: boolean
    description: Do not compute the per-protein single-marker AUROC table
    default: "false"
  - name: n_bootstrap
    type: integer
    description: Bootstrap resamples for the 95% interval of each single-marker AUROC (0 = none)
    default: "1000"
  - name: n_permutations
    type: integer
    description: Label permutations for the p-value of each single-marker AUROC (0 = none)
    default: "1000"
  - name: seed
    type: integer
    description: Random seed; the same seed gives the same splits and numbers
    default: "0"
---

# Classifier with cross-validation and ROC

Builds two-class classifiers from a protein abundance matrix with scikit-learn and
estimates how well they separate the classes on samples they were not trained on.

```bash
python scripts/classifier_roc.py --input proteins_log2.csv --output_dir out \
  --group_dict '{"healthy": ["h1","h2","h3","h4","h5"], "tumour": ["t1","t2","t3","t4","t5"]}' \
  --models logistic_l1,random_forest,svm --cv repeated_kfold --n_splits 5 --n_repeats 10

# a 5-protein panel by recursive feature elimination, Monte Carlo cross-validation, 20% hold-out
python scripts/classifier_roc.py --input proteins_log2.csv --output_dir out --group_dict '{...}' \
  --models svm --cv monte_carlo --n_repeats 100 --test_fraction 0.3 --rfe_features 5 --holdout_fraction 0.2
```

Samples and classes are given by `--group_dict` (the same JSON as `statistical-testing`),
with exactly two classes.

## What it does

1. Drops proteins missing in more than `max_missing_fraction` of samples and
   proteins with a single value.
2. Optionally sets a stratified hold-out set aside (`holdout_fraction`).
3. Cross-validates each model. In every split, and only on its training part:
   missing values are filled with the protein's median, each protein is scaled to
   mean 0 and SD 1, and (with `rfe_features`) proteins are eliminated recursively
   by the size of their L2 logistic regression coefficients, a fifth at a time.
   The test part goes through the fitted steps unchanged, so nothing leaks.
4. Scores each repeat (k-fold: all out-of-fold predictions of one repeat together;
   Monte Carlo: each split's test part): accuracy, sensitivity, specificity,
   balanced accuracy, AUROC, average precision and Cohen's kappa. The class call
   is the model's own (probability 0.5, or the SVM margin at 0).
5. Averages the ROC and precision-recall curves over repeats on a common grid.
6. With a hold-out set: fits each model on all cross-validation samples and tests
   it once on the hold-out set.
7. Single-marker AUROC of every protein on all samples: the Mann-Whitney estimate
   (ties count half), a percentile bootstrap 95% interval resampled within each
   class, and a two-sided label-permutation p-value, BH adjusted. An AUROC below
   0.5 means the protein is higher in the negative class.

## Output

- `cv_metrics.csv`: `model`, `metric`, `mean`, `sd`, `low_2.5%`, `high_97.5%` over repeats.
- `cv_metrics_per_split.csv`: every metric for every repeat or split.
- `roc_curve.png` + `roc_curve.csv` (`model`, `fpr`, `tpr`, `tpr_sd`), and
  `pr_curve.png` + `pr_curve.csv` (`model`, `recall`, `precision`, `precision_sd`).
- `feature_importance.csv`: per model and protein: `importance` (mean absolute
  coefficient of the scaled protein for logistic regression and linear SVM, mean
  impurity importance for random forest), signed `coefficient`, and
  `selection_frequency` (share of fits that kept the protein, for RFE and L1).
- `predictions.csv`: per sample: class, set, and for each model the mean test
  score and the share of times it was called positive.
- `holdout_metrics.csv`: the hold-out result, when asked for.
- `single_marker_auc.csv`: identifiers, `n_positive`, `n_negative`, `auroc`,
  `ci_low`, `ci_high`, `p_value`, `adj_p_value`, `higher_in`.

## What it does NOT do

- Two classes only: no multi-class models and no regression.
- No tuning of hyperparameters (no nested cross-validation or grid search): C, k,
  the kernel and the number of trees are what you give.
- No feature importance for kNN and the RBF SVM, which have none of their own.
- Recursive feature elimination always ranks by L2 logistic regression, whatever
  the final model, because kNN and the RBF SVM cannot rank features.
- The single-marker table uses all samples, without cross-validation: it describes
  each protein, it is not the performance of a trained model.
- No covariates in the model (a per-protein logistic regression adjusted for age
  or sex is not covered), no kernel density (Parzen window) classifier, no
  GENIE3-style network inference, no DeLong test between two ROC curves.
- With fewer than about ten samples per class the estimates are very unstable;
  the script only refuses when a fold cannot hold both classes.
