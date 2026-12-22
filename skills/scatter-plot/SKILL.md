---
name: scatter-plot
description: >
  Scatter plot of two quantities: any two numeric columns of one table, or one column from each
  of two tables joined on an identifier. Use for replicate versus replicate, sample versus sample,
  forward versus reverse SILAC ratio, log2 fold change versus log2 fold change of two comparisons
  or two datasets or two software tools, ratio versus intensity, and MA plots. Options: log axes,
  identity line, regression line with Pearson r / R2 / Spearman, threshold lines, quadrant counts,
  colour by a category or number, bubble size by a third column, labels for chosen proteins,
  density colouring, scatter matrix of several columns.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "scatter_plot.png"
  - "scatter_points.csv"
  - "scatter_summary.csv"
  - "quadrant_counts.csv"
parameters:
  - name: input
    type: string
    description: Table with the x column (and the y column when there is one table)
    required: true
  - name: input_second
    type: string
    description: Optional second table holding the y column; its rows are matched to the first table on the identifier column
  - name: output_dir
    type: string
    description: Folder for the plot and its tables
    required: true
  - name: x
    type: string
    description: Column on the x axis (from the first table)
  - name: "y"
    type: string
    description: Column on the y axis (from the second table when one is given)
  - name: columns
    type: string
    description: Three or more columns, comma-separated, to draw every pair as a scatter matrix instead of x against y
  - name: "on"
    type: string
    description: Identifier column both tables share; default is the first of id_columns found in both
  - name: id_columns
    type: string
    description: Identifier columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: x_transform
    type: enum
    values: ["none", "log2", "log10"]
    description: Take the log of x before plotting (values of zero or less are left out)
    default: "none"
  - name: y_transform
    type: enum
    values: ["none", "log2", "log10"]
    description: Take the log of y before plotting (values of zero or less are left out)
    default: "none"
  - name: ma
    type: boolean
    description: MA-style plot, the mean of x and y on the x axis and y minus x on the y axis (after the transforms)
    default: "false"
  - name: line
    type: enum
    values: ["none", "identity", "regression", "both"]
    description: Draw the y = x line, the least-squares regression line, or both
    default: "none"
  - name: annotate
    type: enum
    values: ["r", "r2", "spearman", "none"]
    description: Which correlation to print on the plot
    default: "r"
  - name: x_thresholds
    type: string
    description: Vertical lines at these x values, comma-separated (for example -1,1)
  - name: y_thresholds
    type: string
    description: Horizontal lines at these y values, comma-separated
  - name: quadrants
    type: boolean
    description: Count the points in the four quadrants cut at the first x and y threshold (0 and 0 when none is given)
    default: "false"
  - name: color_by
    type: string
    description: Column to colour points by; a category column gives one colour per category, a numeric column a colour scale
  - name: size_by
    type: string
    description: Numeric column that sets the point size (bubble plot)
  - name: density
    type: boolean
    description: Colour points by how many points share their place, for crowded plots
    default: "false"
  - name: label_ids
    type: string
    description: Identifiers to circle and label, comma-separated; matched against the id columns
  - name: x_label
    type: string
    description: Axis title for x; default is the column name
  - name: y_label
    type: string
    description: Axis title for y; default is the column name
  - name: title
    type: string
    description: Plot title
---

# Scatter plot of two quantities

Plots one numeric column against another and reports how well they agree. The two columns can
sit in one table (two replicate columns of an intensity matrix, `log2FC` against mean intensity)
or in two tables (the `log2FC` of two `deg-analysis` results): give the second table as
`input_second` and the rows are matched on the identifier column; only identifiers in both are
plotted.

```bash
python scripts/scatter_plot.py --input matrix.csv --x rep1 --y rep2 \
  --x_transform log2 --y_transform log2 --line both --density --output_dir out

python scripts/scatter_plot.py --input deg_A.csv --input_second deg_B.csv --x log2FC --y log2FC \
  --on Protein --quadrants --x_thresholds=-1,1 --y_thresholds=-1,1 --label_ids TP53,EGFR --output_dir out
```

## Options

- `x_transform`, `y_transform`: log2 or log10 of the values. Rows where either value is missing,
  not a number, or not above zero under a log are left out, and the count is printed.
- `ma`: plots A = (x + y) / 2 against M = y - x. Give two log intensity columns (or raw ones with
  the log2 transforms).
- `line`: `identity` (dashed y = x), `regression` (ordinary least squares, `scipy.stats.linregress`).
- `annotate`: Pearson r, R squared, or Spearman rho printed above the plot with the point count.
  All of them are always written to `scatter_summary.csv`.
- `x_thresholds`, `y_thresholds`: dotted lines. With `quadrants`, the points are counted in the
  four regions cut at the first x threshold and the first y threshold; a point exactly on a line
  counts as "at or below".
- `color_by`: a text column, or a numeric column with at most 8 different values, gives one
  colour per category (the 7 largest keep a colour and the rest share grey when there are more
  than 8). A numeric column with more values gives a colour scale.
- `size_by`: point area grows linearly from the smallest to the largest value of the column.
- `density`: each point is coloured by the number of points in its cell of a 60 x 60 grid over
  the plot. This is a count per cell, not a kernel density estimate.
- `label_ids`: the named identifiers are circled and labelled; those not found are listed.
- `columns`: three or more columns drawn as a scatter matrix (scatter below the diagonal, Pearson
  r above, histogram on it). `x_transform` is applied to all of them. The other options do not
  apply to the matrix.

## What it writes

- `scatter_plot.png` (200 dpi).
- `scatter_points.csv`: the identifier columns, `x`, `y` as plotted, and the colour, size,
  `density`, `quadrant` and `labelled` columns when those options are used.
- `scatter_summary.csv`: `statistic,value` rows: `n_points`, `pearson_r`, `r_squared`,
  `pearson_p_value`, `spearman_rho`, `spearman_p_value`, `slope`, `intercept`. For a scatter
  matrix: one row per pair with `n_points`, `pearson_r`, `spearman_rho`.
- `quadrant_counts.csv` with `quadrants`: the count and percent in each quadrant.

## What it does not do

- No statistical test between the two columns beyond the correlation p-values, and no fold-change
  calculation: compute `log2FC` first with `deg-analysis` or `statistical-testing`.
- No volcano plot (`deg-volcano-plot`) and no sample-by-sample correlation heatmap
  (`correlation-heatmap`).
- No Deming or robust regression; the line is ordinary least squares of y on x.
- Labels are not moved apart when they overlap.
