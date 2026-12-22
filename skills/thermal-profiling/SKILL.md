---
name: thermal-profiling
description: >
  Thermal proteome profiling (TPP, CETSA-MS) melting curve analysis, as in the
  Bioconductor TPP package (TPP-TR) and Savitski et al. 2014. Fits the sigmoid
  melting curve to each protein's soluble-fraction ratios across temperatures
  for control and treated samples, reports the melting temperature (Tm), R2,
  plateau and slope, computes the Tm shift (treated minus control) per
  replicate with a z-test on the shifts and Benjamini-Hochberg adjustment,
  applies the R2 / plateau / slope quality filters, calls hits, and draws the
  replicate-versus-replicate Tm shift scatter and melting curves of the hits.
  Use for a temperature-range experiment with a vehicle and a treated (drug,
  knockdown) condition.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "thermal_profiling_results.csv"
  - "tm_shift_scatter.png"
  - "tm_shift_scatter.csv"
  - "melting_curves.png"
  - "melting_curves.csv"
parameters:
  - name: input
    type: string
    description: Protein matrix with identifier columns and, for each curve, one column per temperature (fold change relative to the lowest temperature, or reporter intensities with normalize_to_lowest)
    required: true
  - name: output_dir
    type: string
    description: Folder for the results
    required: true
  - name: curve_dict
    type: string
    description: 'JSON map of curve name -> its columns in the order of temperatures. Curve names are <condition>_<replicate>, e.g. {"vehicle_1": [...], "treated_1": [...], "vehicle_2": [...], "treated_2": [...]}'
    required: true
  - name: temperatures
    type: string
    description: The temperatures in degrees, in the same order as the columns of each curve, space- or comma-separated (at least 5)
    required: true
  - name: control
    type: string
    description: Condition name of the control curves (the part of the curve name before the last underscore)
    default: "vehicle"
  - name: treatment
    type: string
    description: Condition name of the treated curves
    default: "treated"
  - name: normalize_to_lowest
    type: boolean
    description: Divide each curve by its lowest-temperature column first (when the columns are intensities, not fold changes)
    default: "false"
  - name: normalize
    type: boolean
    description: Scale all curves to a common median melting curve before fitting (simplified TPP normalisation)
    default: "false"
  - name: r2_threshold
    type: number
    description: Both curves of a replicate must have R2 above this
    default: "0.8"
  - name: plateau_threshold
    type: number
    description: The control curve's plateau must be below this
    default: "0.3"
  - name: slope_threshold
    type: number
    description: The steepest slope of both curves must be below this (per degree)
    default: "-0.06"
  - name: bin_size
    type: integer
    description: Proteins per slope bin of the z-test
    default: "300"
  - name: two_sided
    type: boolean
    description: Double the tail probability of the z-test
    default: "false"
  - name: p_min_threshold
    type: number
    description: A hit needs an adjusted p-value at or below this in at least one replicate
    default: "0.05"
  - name: p_max_threshold
    type: number
    description: A hit needs an adjusted p-value at or below this in every replicate
    default: "0.1"
  - name: id_columns
    type: string
    description: Identifier columns, space-separated (those that exist are used)
    default: "Protein Gene"
  - name: plot_proteins
    type: string
    description: Identifiers of the proteins whose melting curves are drawn, comma-separated. Default the hits
  - name: top_n
    type: integer
    description: Number of hits drawn (largest mean shift first) when plot_proteins is not given
    default: "9"
---

# Thermal proteome profiling

```bash
python scripts/thermal_profiling.py --input fold_changes.csv --output_dir out \
  --temperatures 37 41 44 47 50 53 56 59 63 67 \
  --curve_dict '{"vehicle_1": ["v1_37", "..."], "treated_1": ["t1_37", "..."], "vehicle_2": ["v2_37", "..."], "treated_2": ["t2_37", "..."]}'
```

## Method

Curve (TPP package form, start values plateau 0, a 550, b 10, the package's bounds):

    f(T) = (1 - plateau) / (1 + exp(-(a / T - b))) + plateau
    Tm   = a / (b - ln((1 - plateau) / (0.5 - plateau) - 1))

A curve needs at least 4 values. `slope` is the steepest slope of the fitted curve within the
measured temperatures. Replicate r compares `<treatment>_r` with `<control>_r`.

z-test per replicate: proteins whose two curves have R2 above `r2_threshold` and whose control
plateau is below `plateau_threshold` are ordered by slope and cut into bins of `bin_size` (a short
last bin joins the one before). In each bin, with the 15.87th, 50th and 84.13th percentiles of the
shifts, `z = (shift - median) / (p84 - median)` above the median and `(median - shift) / (median -
p16)` below it, and `p = 0.5 erfc(z / sqrt 2)`; then Benjamini-Hochberg over all tested proteins.

Hit (`significant`), as in Savitski et al. 2014: passes the R2, plateau and slope filters in
every replicate; shifts have the same sign in all replicates; smallest adjusted p <=
`p_min_threshold` and largest <= `p_max_threshold`; and, with two or more replicates, the smallest
absolute shift is larger than the Tm difference between the two controls. For "p < 0.2 in each of
two replicates" set both p thresholds to 0.2.

## What it writes

- `thermal_profiling_results.csv`: id columns; `tm_`, `r2_`, `plateau_`, `slope_` per curve;
  `delta_tm_`, `p_value_`, `adj_p_value_` per replicate; `mean_delta_tm`, `control_difference`,
  `passes_filters`, `significant`.
- `tm_shift_scatter.png` / `.csv`: shift in replicate 1 against replicate 2, hits in red and
  labelled (two or more replicates).
- `melting_curves.png` / `.csv`: measured points and fitted curves of the hits or of
  `plot_proteins`, control blue, treated red, one line style per replicate.

## Where it differs from the TPP package

- The tail probability follows Cox & Mann's significance B (one tail, `0.5 erfc(z / sqrt 2)`),
  which the package cites; the package's own code was not at hand to check whether it doubles
  it. `two_sided` doubles it.
- `normalize` fits a sigmoid to each curve's median fold changes over the proteins measured at
  every temperature of every curve and scales all curves onto the best-fitting one. The package
  first picks the proteins by fold-change criteria at set temperatures; that selection is not
  done here.
- One starting point per fit, no retries from other starts; a curve that does not converge has
  no Tm.
- Not covered: NPARC (the F-test on whole curves), 2D-TPP and isothermal dose-response
  (TPP-CCR, pEC50), and reading TMT reporter intensities from raw files.
