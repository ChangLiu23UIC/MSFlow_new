---
name: absolute-quantification
description: >
  Absolute quantification with heavy isotope-labelled standards (AQUA, SRM/PRM,
  Skyline peak areas) and calibration curves. Turns light/heavy peak-area ratios
  times the spiked amount into an amount per sample (fmol, or fmol per mg with a
  protein amount per sample); fits a calibration curve by linear regression
  (unweighted, 1/x or 1/x2 weighted, or log-log), reports R2, LOD and LLOQ,
  back-calculates unknowns and flags values below the LLOQ; gives complex
  subunit stoichiometry (for example 2:2:1) from the absolute amounts; and, in
  ibaq mode, each protein's share of total protein mass and molar share from
  iBAQ. Use when a paper reports amounts in fmol, pmol/mg, copies or a
  calibration curve, not relative fold changes.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "absolute_amounts.csv"
  - "protein_amounts.csv"
  - "calibration_curve.csv"
  - "calibration_points.csv"
  - "calibration_curve.png"
  - "stoichiometry.csv"
  - "mass_share.csv"
  - "molar_share.csv"
parameters:
  - name: input
    type: string
    description: Sample table. standards mode, peak areas per peptide and sample; ibaq mode, a protein table with iBAQ columns
    required: true
  - name: input_calibration
    type: string
    description: Table of calibration standards (known amount and measured response). When given, amounts are back-calculated from the curve
  - name: output_dir
    type: string
    description: Folder for the results
    required: true
  - name: mode
    type: enum
    values: ["standards", "ibaq"]
    description: standards = labelled standards and calibration curves; ibaq = share of total protein from iBAQ values
    default: "standards"
  - name: peptide_column
    type: string
    description: Column naming the peptide (or analyte)
    default: "Peptide"
  - name: protein_column
    type: string
    description: Column naming the protein; peptide amounts are averaged per protein
    default: "Protein"
  - name: sample_column
    type: string
    description: Long table; column naming the sample of each row
    default: "Sample"
  - name: light_column
    type: string
    description: Long table; peak area of the sample (light) peptide
    default: "Light Area"
  - name: heavy_column
    type: string
    description: Long table; peak area of the labelled (heavy) standard
    default: "Heavy Area"
  - name: ratio_column
    type: string
    description: Column with the light to heavy ratio, if it is already computed (used instead of the two areas)
    default: ""
  - name: light_samples
    type: string
    description: Wide table; the light area column of each sample, space- or comma-separated
  - name: heavy_samples
    type: string
    description: Wide table; the heavy area column of each sample, in the same order as light_samples
  - name: spike_amount
    type: number
    description: Amount of heavy standard spiked into every sample, in the unit given by unit
  - name: spike_column
    type: string
    description: Column with the spiked amount, when it differs between peptides
    default: ""
  - name: unit
    type: string
    description: Unit of the spiked amount or of the calibration concentrations
    default: "fmol"
  - name: sample_amount
    type: string
    description: 'Protein amount of each sample, to report amount per mg: one number for all, or JSON by sample such as {"s1": 0.05, "s2": 0.1}'
    default: ""
  - name: sample_amount_unit
    type: string
    description: Unit of sample_amount
    default: "mg"
  - name: concentration_column
    type: string
    description: Calibration table; known amount of each standard
    default: "Concentration"
  - name: response_column
    type: string
    description: Calibration table; measured response. If absent, light_column / heavy_column of the calibration table is used
    default: "Response"
  - name: analyte_column
    type: string
    description: Calibration table; one curve is fitted per value of this column (matched to peptide_column). If absent, one curve serves all
    default: "Peptide"
  - name: weighting
    type: enum
    values: ["none", "1/x", "1/x2"]
    description: Weights of the calibration regression
    default: "none"
  - name: log_log
    type: boolean
    description: Fit log10 response on log10 amount instead of a straight line
    default: "false"
  - name: lloq_method
    type: enum
    values: ["sd_slope", "lowest_standard"]
    description: sd_slope = LOD 3.3 s/slope and LLOQ 10 s/slope (ICH); lowest_standard = lowest level from which all levels back-calculate within accuracy_tolerance
    default: "sd_slope"
  - name: accuracy_tolerance
    type: number
    description: Percent deviation from nominal allowed by lowest_standard
    default: "20"
  - name: lloq
    type: number
    description: A fixed LLOQ, in the unit of the reported amount (for example 0.1 pmol/mg); overrides lloq_method
  - name: below_lloq
    type: enum
    values: ["flag", "blank"]
    description: Keep amounts below the LLOQ and flag them, or leave them empty (not detected)
    default: "flag"
  - name: stoichiometry_reference
    type: string
    description: Protein whose amount is set to 1 for the subunit stoichiometry; "min" takes the least abundant
    default: ""
  - name: sample_columns
    type: string
    description: ibaq mode; the iBAQ columns, one per sample
  - name: mw_column
    type: string
    description: ibaq mode; molecular weight column (any unit), needed for the mass share
    default: "Mol. weight [kDa]"
---

# Absolute quantification

## standards mode

The table has one row per peptide and sample with the light and heavy peak areas (a Skyline
export), or is wide with a light and a heavy column per sample (`light_samples`, `heavy_samples`).

Without a calibration table (AQUA):

    amount = light / heavy x spiked amount          (divided by sample_amount when given)

```bash
python scripts/absolute_quantification.py --input areas.csv --output_dir out \
  --spike_amount 50 --unit fmol --sample_amount '{"s1": 0.05, "s2": 0.1}' --stoichiometry_reference RNaseJ
```

With `input_calibration`: a line `response = slope x amount + intercept` is fitted to the
standards by least squares (statsmodels WLS; weights 1, 1/x or 1/x2), per analyte when the
calibration table has `analyte_column`. The response of a sample is its light/heavy ratio when a
heavy area or ratio column exists, otherwise its light area; the amount is
`(response - intercept) / slope`. With `log_log` both axes are log10.

```bash
python scripts/absolute_quantification.py --input areas.csv --input_calibration standards.csv \
  --output_dir out --weighting 1/x --below_lloq blank
```

Limits: `sd_slope` gives LOD = 3.3 s/slope and LLOQ = 10 s/slope, where s is the residual
standard deviation of the standards about the fitted line (n - 2 degrees of freedom, unweighted
residuals even when the fit is weighted). `lowest_standard` gives as LLOQ the lowest
concentration level from which every level's mean back-calculated value is within
`accuracy_tolerance` percent of nominal, and no LOD; it is always used with `log_log`. `lloq`
sets the limit by hand. Standards at zero are left out of weighted and log-log fits.

Files: `absolute_amounts.csv` (protein, peptide, sample, light, heavy, ratio, `amount`, `unit`,
`LLOQ`, `below_lloq`), `protein_amounts.csv` (protein by sample, mean of the protein's peptides),
`calibration_curve.csv` (slope, intercept, r2, residual_sd, LOD, LLOQ per analyte),
`calibration_points.csv` (each standard with its back-calculated value and accuracy in percent),
`calibration_curve.png` (up to 12 analytes), `stoichiometry.csv` (each protein's amount over the
reference protein's, per sample, with mean, sd and nearest integer).

## ibaq mode

`input` is a protein table with one iBAQ column per sample. `molar_share.csv` is each protein's
percent of the summed iBAQ; `mass_share.csv` is iBAQ x molecular weight as a percent of its sum,
the share of total protein mass. `stoichiometry_reference` gives iBAQ ratios between proteins
(relative copy number of complex members).

## What it does not do

- It does not integrate peaks; it starts from areas (Skyline, MaxQuant, Spectronaut exports).
- Only straight-line and log-log curves: no quadratic, no 4- or 5-parameter logistic.
- LOD from blanks (mean + 3 SD of blank replicates) is not computed.
- It does not compute iBAQ from intensities (it needs the number of theoretical peptides), and
  does not turn shares into copies per cell (no proteomic ruler, no total-protein approach).
- Peptides of a protein are averaged; no choice of a "best" peptide.
