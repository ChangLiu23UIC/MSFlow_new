---
name: profile-line-plot
description: >
  Line plot of the profile of chosen proteins, peptides, sites or cluster means
  across ordered conditions: a time course, a dose series, developmental stages
  or fractions. Points are single samples in order, or group means with SD or SEM
  error bars; profiles can be scaled to the first point (ratio or log difference),
  to their maximum, or z-scored; x positions can be real times or doses, on a log
  axis if wanted; one panel for all proteins or small multiples, one per protein.
  Use when a paper shows one protein's level over time, a degradation or
  dose-response trajectory, or log2 fold change over a time course.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "profile_line_plot.png"
  - "profile_line_plot_values.csv"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample (or per condition, e.g. cluster_centroids.csv of profile-clustering)
    required: true
  - name: output_dir
    type: string
    description: Folder for the plot and its numbers
    required: true
  - name: proteins
    type: string
    description: Rows to plot (comma-separated), as written in any identifier column, e.g. "ALB,TTR". May be left out for a table of 30 rows or fewer, which is plotted whole
  - name: group_dict
    type: string
    description: JSON of condition name to its replicate columns, conditions in order, e.g. {"0h":["a1","a2"],"2h":["b1","b2"],"8h":["c1","c2"]}. Points are the group means
  - name: sample_order
    type: string
    description: Sample columns in order (comma-separated), one point each, when there is no group_dict; default is every numeric column in table order
  - name: x_values
    type: string
    description: One number per condition (comma-separated) to place the points at real times, doses or fraction numbers, e.g. "0,2,8,24"; default is even spacing
  - name: log_x
    type: boolean
    description: Logarithmic x axis; needs x_values above zero
    default: "false"
  - name: error
    type: enum
    values: ["sd", "sem", "none"]
    description: Error bars of the group means
    default: "sd"
  - name: scale
    type: enum
    values: ["none", "first_ratio", "first_difference", "max", "zscore"]
    description: Per protein. first_ratio = divide by the first point (linear data); first_difference = subtract the first point (log data, gives log fold change from the start); max = divide by the maximum; zscore = mean 0, SD 1 over the conditions
    default: "none"
  - name: small_multiples
    type: boolean
    description: One panel per protein instead of all lines in one panel
    default: "false"
  - name: show_points
    type: boolean
    description: Draw the individual replicates behind the means
    default: "false"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: xlabel
    type: string
    description: Label of the x axis (e.g. "time (h)")
  - name: ylabel
    type: string
    description: Label of the y axis
  - name: title
    type: string
    description: Plot title
---

# Profile line plot

```bash
python scripts/profile_line_plot.py --input log2_matrix.csv --output_dir lines \
  --group_dict '{"0h":["a1","a2","a3"],"2h":["b1","b2","b3"],"8h":["c1","c2","c3"],"24h":["d1","d2","d3"]}' \
  --proteins MYC,JUN,FOS --x_values 0,2,8,24 --scale first_difference --xlabel "time (h)"

python scripts/profile_line_plot.py --input cluster_centroids.csv --output_dir cluster_lines \
  --id_columns "cluster n_proteins n_core" --small_multiples
```

## What it does

- **Conditions** in the order of `--group_dict` (each point the mean of that group's samples,
  missing values left out), or of `--sample_order`, or of the numeric columns as they stand.
- **Error bars**: SD (n − 1) or SEM of the replicates; none when every condition has one sample.
- **Scaling**, per protein, from the plotted means: `first_ratio`, `first_difference`, `max`,
  `zscore`. Error bars are divided by the same number as the means. A protein whose first point
  is missing or zero cannot be scaled to it and stops the run with its name.
- **x axis**: evenly spaced and labelled with the condition names, or at `--x_values` (still
  labelled with the names), optionally logarithmic.
- **Panels**: up to 8 proteins share one panel with a legend; more are drawn as thin lines of one
  colour without a legend; `--small_multiples` gives each its own panel (at most 30).
- Missing points are skipped and the line joins the points on either side.

## Output files (in `output_dir`)

- `profile_line_plot.png`
- `profile_line_plot_values.csv` — `protein`, `condition`, `x`, `n`, `mean`, `sd`, `sem`,
  `plotted` (after scaling), `plotted_error`.

## What it does not do

- No curve fitting (dose-response EC50, degradation half-life, slopes), no smoothing, no test
  over time.
- No survival (Kaplan-Meier), ROC or precision-recall curves, and no scatter with a regression
  line: those are other skills.
- It does not cluster profiles: `profile-clustering` does, and its `cluster_centroids.csv` can
  be drawn here.
