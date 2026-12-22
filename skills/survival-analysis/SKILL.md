---
name: survival-analysis
description: >
  Survival analysis of protein abundance against patient outcome: univariable
  or multivariable Cox proportional hazards regression per protein (hazard
  ratio, 95% CI, Wald p, BH adjusted), Kaplan-Meier curves and the log-rank
  test for samples split by a protein or a signature score at the median, into
  tertiles, or at the optimal cutpoint (maximally selected log-rank statistic).
  Use when a paper relates protein levels to overall, disease-free or
  progression-free survival with Cox regression, Kaplan-Meier plots or a
  log-rank test. Needs an abundance matrix and a clinical table with time and
  event per sample.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "cox_results.csv"
  - "km_groups.csv"
  - "cox_covariates.csv"
  - "km_*.png"
  - "km_*.csv"
parameters:
  - name: input
    type: string
    description: Abundance matrix (identifier columns, one numeric column per sample), log2 values preferred
    required: true
  - name: input_clinical
    type: string
    description: Clinical table, one row per sample, with the sample name, follow-up time, event and any covariates
    required: true
  - name: output_dir
    type: string
    description: Folder for the tables and plots
    required: true
  - name: id_columns
    type: string
    description: Identifier columns of the matrix, space-separated; those that exist are used
    default: "Protein Gene"
  - name: sample_column
    type: string
    description: Clinical column that holds the matrix's sample column names
    default: "Sample"
  - name: time_column
    type: string
    description: Clinical column with the follow-up time
    default: "Time"
  - name: event_column
    type: string
    description: Clinical column with the event, 1 = happened and 0 = censored (or see event_value)
    default: "Event"
  - name: event_value
    type: string
    description: The value of the event column that means the event happened, e.g. Dead, when it is not 0/1
  - name: covariates
    type: string
    description: Clinical columns to adjust for, comma-separated (makes the Cox models multivariable). Text columns become indicator variables
  - name: proteins
    type: string
    description: Proteins or genes to draw Kaplan-Meier curves for, comma-separated. Left out, the plot_top smallest Cox p-values are drawn
  - name: signature
    type: string
    description: Proteins or genes, comma-separated, whose median per sample is a signature score that is analysed and drawn like a protein
  - name: signature_name
    type: string
    description: Name of the signature score in tables and file names
    default: "signature"
  - name: stratify
    type: enum
    values: ["median", "tertiles", "optimal"]
    description: How samples are split for Kaplan-Meier and log-rank. median = high vs low, tertiles = three groups, optimal = the cutpoint with the largest log-rank statistic
    default: "median"
  - name: min_group_fraction
    type: number
    description: optimal only, the smallest share of samples a group may have
    default: "0.1"
  - name: standardize
    type: boolean
    description: Scale each protein to mean 0 and SD 1 first, so hazard ratios are per standard deviation
    default: "false"
  - name: ties
    type: enum
    values: ["efron", "breslow"]
    description: How tied event times are handled in the Cox model (efron is R's default, breslow is SPSS's and SAS's)
    default: "efron"
  - name: min_events
    type: integer
    description: A protein with fewer events among its measured samples is not analysed
    default: "5"
  - name: plot_top
    type: integer
    description: Number of proteins to draw when neither proteins nor signature is given
    default: "3"
  - name: padj_threshold
    type: number
    description: Adjusted Cox p-value needed for 'significant'
    default: "0.05"
  - name: time_label
    type: string
    description: Label of the time axis, e.g. "Overall survival (months)"
    default: "Time"
---

# Survival analysis (Cox, Kaplan-Meier, log-rank)

Relates each protein's abundance to time-to-event data.

```bash
python scripts/survival_analysis.py --input proteins_log2.csv --input_clinical clinical.csv \
  --output_dir out --time_column OS_months --event_column OS_status --event_value Dead \
  --covariates Age,Stage --proteins TP53,EGFR --stratify optimal
```

## Input

- **Abundance matrix**: identifier columns (`--id_columns`) and one column per sample.
- **Clinical table**: a row per sample. `sample_column` must hold the matrix's
  column names. `time_column` is a number; `event_column` is 1/0, or any text with
  `--event_value` naming the event. Samples without time, event or a covariate are
  left out, as are samples not in both tables.

## What it does

1. **Cox regression per protein** (statsmodels `PHReg`): abundance as a continuous
   variable. Without `covariates` the model is univariable; with them it is
   multivariable and the protein's hazard ratio is adjusted for them. Reports the
   hazard ratio per unit of abundance (per doubling for log2 data, or per SD with
   `--standardize`), its 95% CI, the Wald z and p, and the BH adjusted p. Samples
   where the protein is missing are left out of that protein's model.
2. **Group split and log-rank test per protein**: `median` (above vs at or below),
   `tertiles` (three groups, one test with 2 degrees of freedom), or `optimal`.
3. **Optimal cutpoint**: every cutpoint that leaves `min_group_fraction` of the
   samples on each side is tried and the one with the largest log-rank statistic
   is kept. Because the best of many cutpoints was chosen, `logrank_p_value` is
   the corrected p (Altman et al. 1994, after Miller and Siegmund);
   `logrank_p_at_cutpoint` is the uncorrected one.
4. **Kaplan-Meier curves** for the chosen proteins and the signature score, with
   censoring marks, group sizes and the log-rank p.
5. **Signature score** (`--signature`): the median of the named proteins in each
   sample (of the standardised values when `--standardize` is set).

## Output

- `cox_results.csv`: one row per protein: identifiers, `n`, `events`, `HR`,
  `HR_CI_low`, `HR_CI_high`, `log_HR`, `SE`, `z`, `p_value`, `adj_p_value`,
  `significant`, `cutpoint` (`cutpoint_high` for tertiles), `n_low`, `n_high`
  (`n_mid`), `logrank_chi2`, `logrank_p_value`, `logrank_adj_p_value`, `issue`.
- `cox_covariates.csv`: the Cox model of the covariates alone, one row per term.
- `km_<name>.png` and `km_<name>.csv`: the curve of each chosen protein or
  signature; the CSV has `group`, `time`, `at_risk`, `events`, `censored`,
  `survival`, Greenwood `se` and a 95% interval.
- `km_groups.csv`: per chosen feature and group: `n`, `events`, `median_survival`
  (empty when the curve stays above 0.5) and the feature's Cox and log-rank numbers.

## Where it differs from the usual programs

- Kaplan-Meier, the log-rank test and the cutpoint search are written in the
  script, since `lifelines` is not installed. They agree with statsmodels'
  `SurvfuncRight` and `survdiff`, and so with R's `survfit` and `survdiff`.
- The corrected p-value of the optimal cutpoint is the closed-form approximation,
  not the exact or permutation p-values that R's `maxstat` and `survminer` can
  give. It is unreliable when the uncorrected p is large; then 1 is reported.
- The Kaplan-Meier interval is on the log-log scale (R's default is the log scale).

## What it does NOT do

- No test of the proportional hazards assumption (Schoenfeld residuals), no
  time-dependent covariates, no stratified Cox model, no competing risks.
- No penalised Cox (LASSO) to build a signature and no risk-score model fitted
  from several proteins: the signature is the plain median of the proteins given.
- No forest plot and no number-at-risk table under the curves.
- Tertiles are tested as three groups; top versus bottom tertile alone is not tested.
