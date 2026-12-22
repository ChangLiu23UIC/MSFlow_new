---
name: msstats-differential
description: >
  Protein differential abundance from peptide- or feature-level intensities with
  an MSstats-style linear or mixed model: log2, equalise run medians, Tukey
  median polish (TMP) to one protein value per run, then a per-protein linear
  model (condition fixed; random subject effect when biological replicates
  repeat) and pairwise contrasts with Benjamini-Hochberg adjustment. Use when a
  paper tests proteins from peptide, precursor or fragment intensities with
  MSstats, a "linear mixed-effects model", myProMS's peptide-level linear model
  or mapDIA, and the input is a peptide/feature table rather than a protein
  matrix. A Python approximation of MSstats, not MSstats itself.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "msstats_results.csv"
  - "protein_run_summary.csv"
  - "msstats_results_*.csv"
parameters:
  - name: input
    type: string
    description: Peptide or feature table. Long (one row per feature and run, MSstats layout) or wide (one column per run)
    required: true
  - name: output_dir
    type: string
    description: Folder for the result tables
    required: true
  - name: group_dict
    type: string
    description: >
      JSON of condition -> runs, e.g. {"control": ["r1","r2"], "treated": ["r3","r4"]}.
      Needed for a wide table. A long table may carry a Condition column instead.
  - name: subject_dict
    type: string
    description: >
      JSON of biological replicate -> its runs, e.g. {"mouse1": ["r1","r3"], "mouse2": ["r2","r4"]}.
      Give it when a subject was measured in several conditions (paired, time course) or in
      technical replicates. Left out, every run is its own subject (or the long table's BioReplicate column is used).
  - name: format
    type: enum
    values: ["auto", "long", "wide"]
    description: Table layout. auto takes wide when every run in group_dict is a column
    default: "auto"
  - name: protein_column
    type: string
    description: Protein column (ProteinName is found by itself)
    default: "Protein"
  - name: feature_columns
    type: string
    description: Columns that together name a feature, space-separated; those that exist are used
    default: "Peptide PeptideSequence Sequence PrecursorCharge Charge FragmentIon ProductCharge"
  - name: run_column
    type: string
    description: Long table, the run column
    default: "Run"
  - name: intensity_column
    type: string
    description: Long table, the intensity column
    default: "Intensity"
  - name: condition_column
    type: string
    description: Long table, the condition of each run; used when group_dict is not given
    default: "Condition"
  - name: subject_column
    type: string
    description: Long table, the biological replicate of each run; used when subject_dict is not given
    default: "BioReplicate"
  - name: already_log2
    type: boolean
    description: The intensities are log2 already, so do not transform them
    default: "false"
  - name: normalization
    type: enum
    values: ["equalize_medians", "none"]
    description: equalize_medians shifts every run so that all run medians are equal (the MSstats default)
    default: "equalize_medians"
  - name: summarization
    type: enum
    values: ["tmp", "none"]
    description: >
      tmp summarises each protein's features to one value per run by Tukey median polish, then models the run values.
      none keeps the features and fits condition + feature with a random effect per subject (peptide-level model).
    default: "tmp"
  - name: top_n_features
    type: integer
    description: Keep only each protein's N most intense features (0 keeps all; MSstats "topN" uses 3)
    default: "0"
  - name: min_feature_runs
    type: integer
    description: Drop a feature measured in fewer runs than this
    default: "2"
  - name: contrasts
    type: string
    description: Comparisons as A_vs_B, comma-separated (log2FC = A minus B). Left out, every pair of conditions is compared
  - name: fc_threshold
    type: number
    description: Absolute log2 fold change needed for 'significant'
    default: "1.0"
  - name: padj_threshold
    type: number
    description: Adjusted p-value needed for 'significant'
    default: "0.05"
---

# MSstats-style differential abundance

Tests proteins between conditions starting from peptide, precursor or fragment
intensities, in the way MSstats does it. It follows the MSstats approach (Choi et
al., Bioinformatics 2014) but it is **not MSstats**: it is written in Python with
statsmodels, and its numbers will be close to, not equal to, those of the R package
(see "Where it differs").

```bash
python scripts/msstats_differential.py --input peptides.csv --output_dir out \
  --group_dict '{"control": ["c1","c2","c3"], "treated": ["t1","t2","t3"]}'

# paired design in an MSstats long table (Condition and BioReplicate columns)
python scripts/msstats_differential.py --input msstats_input.tsv --output_dir out \
  --contrasts after_vs_before
```

## Input

- **Wide**: a protein column, columns that name the feature (`Peptide`, `Charge`, ...)
  and one intensity column per run. Runs and conditions come from `--group_dict`.
- **Long** (the MSstats input layout): `ProteinName`, `PeptideSequence`,
  `PrecursorCharge`, `FragmentIon`, `ProductCharge`, `Run`, `Intensity`, and
  optionally `Condition` and `BioReplicate`, which are used when `--group_dict` and
  `--subject_dict` are not given.

Zero, negative and empty intensities are missing values.

## What it does, per protein

1. log2 of the intensities (skip with `--already_log2`).
2. `equalize_medians`: every run is shifted so its median over all features equals
   the median of the run medians.
3. Features measured in fewer than `min_feature_runs` runs are dropped; with
   `top_n_features` only the most intense features are kept.
4. `summarization tmp`: Tukey median polish of the feature x run table (missing
   values skipped); the protein's value in a run is overall + run effect.
5. Model:
   - every subject has one run: linear model `value ~ condition`;
   - a subject has several runs (paired, repeated measures, technical replicates):
     mixed model `value ~ condition + (1 | subject)`, fitted by REML;
   - `summarization none`: `log2 intensity ~ condition + feature + (1 | subject)`
     on the features themselves, where the subject is the run when no subject is given.
6. Each contrast A_vs_B is estimated as mean(A) - mean(B) and tested with a t
   statistic. p-values are Benjamini-Hochberg adjusted within each contrast.

## Output

- `msstats_results.csv`: one row per protein and contrast with `Protein`,
  `contrast`, `log2FC`, `SE`, `t`, `df`, `p_value`, `adj_p_value`, `significant`,
  `n_features`, `n_runs`, `model`, `issue` (why a protein could not be tested).
- `msstats_results_<A>_vs_<B>.csv`: the same rows for one contrast each, written
  when there are several contrasts (one of these is what a volcano plot wants).
- `protein_run_summary.csv`: protein x run matrix of the median-polished log2
  values (with `summarization tmp`); it can feed PCA, heatmaps or another test.

## Where it differs from MSstats

- **No censored-value model.** MSstats by default treats low missing values as
  censored and imputes them with an accelerated failure time model before
  summarising. Here missing values are left out, so proteins with intensity-dependent
  missingness get fold changes closer to zero than MSstats would report.
- **A protein missing entirely in one condition** gets no fold change and no p-value
  (`issue` says so); MSstats reports an infinite fold change.
- **Degrees of freedom** of the mixed model use the between-within rule (within
  subjects: observations - subjects - other fixed terms; between subjects: subjects -
  conditions), not lmerTest's Satterthwaite approximation. The two agree in balanced
  designs (a complete paired design gives exactly the paired t-test) and can differ
  when the design is unbalanced.
- **One random effect.** Only a random intercept per subject is fitted. MSstats adds
  a subject-by-condition term for time courses with technical replicates.
- **No feature selection by quality**, no outlier removal, no `globalStandards` or
  `quantile` normalisation, no sample-size or power calculation.
- A protein whose subjects all have a single value is fitted with the plain linear
  model, which is the same model there.

## What it does NOT do

- It is not mapDIA: mapDIA is a Bayesian hierarchical model on fragment intensities
  with its own fragment selection and a local false discovery rate. A mapDIA step
  run through this skill gets the MSstats-style model instead, with BH adjusted
  p-values.
- It is not myProMS: use `summarization none` for the nearest thing to its
  peptide-level linear model, without myProMS's outlier filtering and ratio handling.
- It does not start from a protein matrix. For that use `deg-analysis`,
  `limma-differential-expression` or `statistical-testing`.
- No plots. Feed one contrast's table to `deg-volcano-plot` (give it
  `padj_col adj_p_value`).
- The mixed model is fitted protein by protein and takes some tens of milliseconds
  each, so several thousand proteins take minutes.
