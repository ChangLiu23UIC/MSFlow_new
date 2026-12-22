---
name: abundance-boxplot
description: >
  Box plot, violin plot or dot (strip) plot of the abundance of chosen proteins,
  peptides or sites in each group of samples, with the individual samples as
  points, the group mean with SD or SEM, and optional significance marks (stars
  or p-values) read from a results table. Also a quality-control view: the
  distribution of all values in each sample as boxes or violins. Use when a paper
  shows one protein's level across groups, or box plots of log intensities per
  sample or replicate. It draws and summarises; it does not test.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "abundance_boxplot.png"
  - "abundance_boxplot_values.csv"
  - "abundance_boxplot_summary.csv"
  - "abundance_boxplot_marks.csv"
parameters:
  - name: input
    type: string
    description: Matrix with identifier columns and one numeric column per sample
    required: true
  - name: output_dir
    type: string
    description: Folder for the plot and its numbers
    required: true
  - name: group_dict
    type: string
    description: JSON of group name to its sample columns, in plotting order, e.g. {"control":["s1","s2","s3"],"treated":["s4","s5","s6"]}. Needed for view=protein; colours the samples in view=sample
  - name: proteins
    type: string
    description: Proteins to plot (comma-separated), as written in any identifier column, e.g. "ALB,TTR" or "P02768". One panel each, at most 30. Needed for view=protein
  - name: view
    type: enum
    values: ["protein", "sample"]
    description: protein = the chosen proteins, one box per group; sample = all values of each sample, one box per sample (QC)
    default: "protein"
  - name: kind
    type: enum
    values: ["box", "violin", "dot"]
    description: box (Tukey), violin, or dot = every sample as a point with the group mean and error bar
    default: "box"
  - name: error
    type: enum
    values: ["sd", "sem"]
    description: Error bar of the dot plot around the mean
    default: "sd"
  - name: show_points
    type: boolean
    description: Draw the individual samples over the boxes or violins
    default: "false"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: log2
    type: boolean
    description: Plot log2 of the values (for a table of raw intensities)
    default: "false"
  - name: input_results
    type: string
    description: Optional results table with a p-value per protein (deg-analysis, statistical-testing), for significance marks
  - name: p_column
    type: string
    description: p-value column of the results table; default is the first it has of adj_p_value, padj, adj.P.Val, q_value, p_value, pvalue, P.Value
  - name: marks
    type: enum
    values: ["stars", "p_value"]
    description: Significance marks as stars (* < 0.05, ** < 0.01, *** < 0.001, ns) or as the p-value
    default: "stars"
  - name: ylabel
    type: string
    description: Label of the value axis
  - name: title
    type: string
    description: Plot title
  - name: seed
    type: integer
    description: Seed of the sideways jitter of the points
    default: "0"
---

# Abundance box, violin and dot plots

```bash
python scripts/abundance_boxplot.py --input log2_matrix.csv --output_dir boxplot \
  --group_dict '{"control":["C1","C2","C3"],"treated":["T1","T2","T3"]}' \
  --proteins ALB,TTR --kind box --show_points --input_results deg_results.csv

python scripts/abundance_boxplot.py --input log2_matrix.csv --output_dir qc --view sample
```

## What it does

- **view protein**: finds each name of `--proteins` in the identifier columns (exact, case
  ignored) and draws one panel per protein with one box, violin or dot column per group of
  `--group_dict`, in the order written. Missing values are left out and counted in `n`.
- **kind**: `box` is Tukey's box (quartiles, median, whiskers to 1.5 IQR); `violin` falls back to
  a box for a group of fewer than three values; `dot` draws every sample with the group mean and
  ± SD or SEM (`--error`).
- **Significance marks** come only from `--input_results`, matched on a shared identifier column.
  If that table has `group1` and `group2` columns (pairwise tests) one bracket is drawn per row;
  with two groups the single p-value is put on one bracket; with more groups and one p-value per
  protein (ANOVA) the mark is written at the top of the panel.
- **view sample**: one box or violin per sample over all rows, coloured by group, to compare
  distributions before and after normalisation. Other numeric columns of a table (ratios, fold
  changes per comparison) are drawn the same way.

## Output files (in `output_dir`)

- `abundance_boxplot.png`
- `abundance_boxplot_values.csv` — `protein`, `group`, `sample`, `value` (every plotted point).
- `abundance_boxplot_summary.csv` — per protein and group (or per sample): `n`, `mean`, `sd`,
  `sem`, `median`, `q1`, `q3`, `min`, `max`.
- `abundance_boxplot_marks.csv` — the marks drawn: `protein`, `group1`, `group2`, `p`, `mark`.

## What it does not do

- No statistical test: run `statistical-testing`, `deg-analysis` or
  `limma-differential-expression` first and pass the table as `input_results`.
- No bars (`abundance-barplot`), no lines over time (`profile-line-plot`).
- It does not combine several rows of one protein (peptides, sites): each name plots the first
  row it matches.
