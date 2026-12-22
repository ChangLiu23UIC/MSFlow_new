---
name: protein-turnover
description: >
  Protein turnover and half-life from pulse or pulse-chase time courses (SILAC
  pulse, BONCAT / AHA chase, cycloheximide chase, heavy-water labelling). For
  each protein, fits a one-level exponential decay and a two-level decay to the
  fraction remaining (or fraction labelled) over time by least squares, keeps
  the model with the lower AIC, and reports the half-life with a confidence
  interval, R2 and the area under the degradation curve by trapezoid. With two
  conditions (for example young and aged) it gives the half-life log2 fold
  change and the difference in area (delta integral) per protein, and draws
  degradation line plots for chosen proteins and the half-life distribution.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "turnover_results.csv"
  - "turnover_comparison.csv"
  - "turnover_comparison_summary.csv"
  - "turnover_curves.png"
  - "turnover_curves.csv"
  - "half_life_distribution.png"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample (a sample is one time point of one replicate)
    required: true
  - name: output_dir
    type: string
    description: Folder for the results
    required: true
  - name: time_dict
    type: string
    description: 'JSON map of time point -> sample columns, e.g. {"0": ["d0_r1","d0_r2"], "3": ["d3_r1","d3_r2"], "7": ["d7_r1","d7_r2"]}. At least 3 time points'
    required: true
  - name: group_dict
    type: string
    description: 'JSON map of condition -> sample columns, e.g. {"young": [...], "aged": [...]}. Each condition is fitted on its own; the first two are compared'
    default: ""
  - name: value_type
    type: enum
    values: ["percent_remaining", "fraction_remaining", "percent_labelled", "fraction_labelled", "intensity"]
    description: What the numbers are. labelled = pulse (remaining is 1 minus labelled). intensity = raw abundance, divided by the protein's mean at the first time point
    default: "percent_remaining"
  - name: model
    type: enum
    values: ["auto", "one_level", "two_level"]
    description: auto fits both and keeps the lower AIC
    default: "auto"
  - name: two_level_form
    type: enum
    values: ["two_pool", "sequential"]
    description: two_pool = a fast and a slow pool decaying side by side; sequential = state A turns into state B, which is degraded
    default: "two_pool"
  - name: min_timepoints
    type: integer
    description: Time points with a value that a protein needs to be fitted
    default: "3"
  - name: ci_level
    type: number
    description: Confidence level of the half-life interval
    default: "0.95"
  - name: bootstrap
    type: integer
    description: Number of residual-bootstrap refits for the interval. 0 uses the Wald interval from the fit
    default: "0"
  - name: seed
    type: integer
    description: Seed of the bootstrap
    default: "0"
  - name: id_columns
    type: string
    description: Identifier columns, space-separated (those that exist are used)
    default: "Protein Gene"
  - name: plot_proteins
    type: string
    description: Identifiers of the proteins to draw, comma-separated. Default the first top_n fitted proteins
  - name: top_n
    type: integer
    description: Number of proteins drawn when plot_proteins is not given
    default: "6"
  - name: time_unit
    type: string
    description: Unit of the time points, for labels
    default: "days"
---

# Protein turnover and half-life

```bash
python scripts/protein_turnover.py --input percent_remaining.csv --output_dir out \
  --time_dict '{"0": ["y0","a0"], "3": ["y3","a3"], "7": ["y7","a7"], "14": ["y14","a14"]}' \
  --group_dict '{"young": ["y0","y3","y7","y14"], "aged": ["a0","a3","a7","a14"]}' \
  --plot_proteins "Syn1,Camk2a"
```

## Models

All replicate points are fitted (not the time-point means), by least squares on the fraction
remaining, with the curve fixed at 1 at time 0.

| Model | Curve | Half-life |
|-------|-------|-----------|
| one-level | `exp(-k t)` | `ln 2 / k` |
| two-level, `two_pool` | `a exp(-k1 t) + (1 - a) exp(-k2 t)`, k1 >= k2 | time at which the curve is 0.5, solved numerically |
| two-level, `sequential` | A -> B -> degraded, curve = A + B | same |

`AIC = n ln(RSS / n) + 2 p`, p the number of fitted rates and fractions (1, 3 and 2); the model
with the lower AIC is kept. A model is only tried when there are more time points than
parameters. A half-life is `inf` when the fitted curve never falls to 50% (a stable pool above
one half, or k = 0).

Interval: one-level, the t-interval of k turned into half-lives (so it is not symmetric);
two-level, the delta method on the numerically solved half-life. With `bootstrap` > 0 the
residuals of the kept model are resampled and the model refitted, and the interval is the
percentile range; the same `seed` gives the same interval.

## What it writes

- `turnover_results.csv`: one row per protein and condition: `n_points`, `n_timepoints`, `model`,
  `half_life`, `half_life_ci_low`, `half_life_ci_high`, `r2`, `auc` (trapezoid over the
  time-point means of the fraction remaining), `aic_one_level`, `aic_two_level`,
  `half_life_one_level`, `half_life_two_level`, `parameters` (k; or a k1 k2; or k1 k2).
- `turnover_comparison.csv` (two conditions): half-life of each, `log2FC` = log2(second / first),
  area of each, `delta_auc` = second minus first.
- `turnover_comparison_summary.csv`: over proteins with a half-life in both, the median log2
  change, a paired t-test and a Wilcoxon signed-rank test on log2 half-lives.
- `turnover_curves.png` and `turnover_curves.csv`: measured points and fitted curve per chosen
  protein. `half_life_distribution.png`: histogram outline per condition on a log axis (its
  numbers are `turnover_results.csv`).

## What it does not do

- The exact equations of the "one-level and two-level decay models" of the BONCAT pulse-chase
  paper in the catalogue (PXD056569) were not available here; the two forms above are the usual
  two-compartment models, and which one matches that paper's code is not checked. The paper
  minimised with MATLAB fmincon; this uses scipy `least_squares` from three starting points.
- No correction for cell division or dilution, no precursor-pool (label recycling) model, no
  fitting of a free starting value or plateau.
- No per-protein significance test between conditions (one curve per condition gives no
  replicate half-lives); compare the intervals, or fit replicates separately and use
  `statistical-testing`. No clustering of trajectories.
- It does not compute fraction labelled from heavy and light intensities; give H / (H + L).
