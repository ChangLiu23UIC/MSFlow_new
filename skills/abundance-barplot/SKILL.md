---
name: abundance-barplot
description: >
  Bar chart for chosen proteins, peptides or sites: the mean abundance of each
  group of samples with SD or SEM error bars and optional individual points, or
  the log2 fold change (or another score such as a kinase z-score) of each protein
  across one or more comparisons. Grouped bars, stacked bars, or percent-stacked
  bars (each protein's share of the total). Use when a paper shows a bar chart of
  one or several proteins' abundance across groups or samples, or of fold changes
  of selected proteins. It draws and summarises; it does not test.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "abundance_barplot.png"
  - "abundance_barplot_values.csv"
parameters:
  - name: input
    type: string
    description: For value=abundance, a matrix with identifier columns and one numeric column per sample; for value=fold_change, a results table with one or more fold-change columns
    required: true
  - name: output_dir
    type: string
    description: Folder for the plot and its numbers
    required: true
  - name: value
    type: enum
    values: ["abundance", "fold_change"]
    description: abundance = group means of the sample columns; fold_change = the values of fc_columns as they stand
    default: "abundance"
  - name: proteins
    type: string
    description: Proteins to plot (comma-separated), as written in any identifier column, e.g. "ALB,TTR"
  - name: top_n
    type: integer
    description: Without proteins, plot the n rows with the largest absolute fold change (first fc column) or the largest mean abundance; 0 plots every row of a table of 40 rows or fewer
    default: "0"
  - name: group_dict
    type: string
    description: JSON of group name to its sample columns, in plotting order, e.g. {"control":["s1","s2","s3"],"treated":["s4","s5","s6"]}. Without it every sample is its own bar
  - name: fc_columns
    type: string
    description: For value=fold_change, the columns to plot, one per comparison (comma-separated); default is the first of log2FC, log2FoldChange, logFC the table has. Any numeric score column works (z_score)
  - name: layout
    type: enum
    values: ["grouped", "stacked", "percent"]
    description: grouped = bars side by side per protein; stacked = the proteins stacked within each group; percent = stacked and scaled so each group adds up to 100
    default: "grouped"
  - name: error
    type: enum
    values: ["sd", "sem", "none"]
    description: Error bars of the group means
    default: "sd"
  - name: show_points
    type: boolean
    description: Draw the individual samples over the bars
    default: "false"
  - name: sort
    type: boolean
    description: Order the proteins by value (of the first group or comparison), largest first
    default: "false"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: log2
    type: boolean
    description: Take log2 of the abundances before averaging
    default: "false"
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

# Abundance and fold-change bar charts

```bash
python scripts/abundance_barplot.py --input matrix.csv --output_dir bars \
  --group_dict '{"control":["C1","C2","C3"],"treated":["T1","T2","T3"]}' \
  --proteins ALB,TTR,APOA1 --error sem --show_points

python scripts/abundance_barplot.py --input deg_results.csv --output_dir fc_bars \
  --value fold_change --fc_columns log2FC --top_n 20 --sort
```

## What it does

- **abundance**: for each chosen protein, the mean of each group's samples (missing values left
  out) with SD (n − 1) or SEM error bars. One protein gives one bar per group; several proteins
  give a cluster of bars per protein with a legend of groups. Without `--group_dict` each sample
  is one bar (a protein's level per sample).
- **fold_change**: one bar per protein and comparison, read from `--fc_columns` of a results
  table (for example the `log2FC` column of `deg-analysis`, or several comparisons joined with
  `merge-tables`). No error bars: the table has one value per protein.
- **stacked / percent** (abundance only, at most 8 proteins, values not negative): the proteins'
  means stacked within each group, as they are or as a share of the group's total. Use linear
  intensities, not log values, for shares to mean anything.
- Proteins are found by exact match (case ignored) in any identifier column and labelled as you
  wrote them.

## Output files (in `output_dir`)

- `abundance_barplot.png`
- `abundance_barplot_values.csv` — abundance: `protein`, `group`, `n`, `mean`, `sd`, `sem`
  (and `percent` for the percent form); fold change: `protein`, `comparison`, `value`.

## What it does not do

- No statistical test and no significance marks (`abundance-boxplot` draws marks from a results
  table).
- No error bars on fold changes, no normalising of a site to its protein: compute that first.
- Not the bar chart of identification counts (`barplot-protein-identification`) nor of enriched
  pathways (`pathway-enrichment`).
- More than 8 bars per protein are refused in the grouped form; group the samples or plot one
  protein.
