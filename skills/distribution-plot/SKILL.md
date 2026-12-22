---
name: distribution-plot
description: >
  Histogram, kernel density curve, cumulative distribution, box plot, ridgeline plot, or
  ranked-abundance curve (dynamic range plot, S-curve) of the values in one or more numeric
  columns, drawn per sample or per group. Use to show the intensity distribution of each sample
  or TMT channel or batch, the distribution of fold changes or of a peptide property per
  condition, or proteins ranked by abundance with chosen proteins marked. Optional log2 / log10
  scale. Writes the plotted numbers and a per-sample summary table (n, mean, SD, median,
  quartiles, min, max).
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "distribution_plot.png"
  - "distribution_data.csv"
  - "distribution_summary.csv"
parameters:
  - name: input
    type: string
    description: Table with identifier columns and one or more numeric columns (an intensity matrix, a results table)
    required: true
  - name: output_dir
    type: string
    description: Folder for the plot and its tables
    required: true
  - name: kind
    type: enum
    values: ["histogram", "density", "cumulative", "box", "ridgeline", "rank"]
    description: Histogram, kernel density, cumulative distribution, box plot, ridgeline of densities, or values against their rank (dynamic range)
    default: "histogram"
  - name: columns
    type: string
    description: Numeric columns to plot, comma-separated; default is the samples of group_dict, or else every numeric column that is not an identifier
  - name: id_columns
    type: string
    description: Identifier columns, space-separated; those that exist are used
    default: "Protein Gene"
  - name: group_dict
    type: string
    description: 'Groups of sample columns as JSON, e.g. {"control": ["s1","s2"], "treated": ["s3","s4"]}; samples are coloured by group'
  - name: pool_groups
    type: boolean
    description: With group_dict, draw one distribution per group (all values of its samples together) instead of one per sample
    default: "false"
  - name: split_by
    type: string
    description: For a long table, a category column (condition, modification, batch); one distribution of the single value column per category
  - name: transform
    type: enum
    values: ["none", "log2", "log10"]
    description: Take the log of the values first (values of zero or less are left out)
    default: "none"
  - name: zero_is_missing
    type: boolean
    description: Treat zeros as missing values rather than as measurements
    default: "false"
  - name: bins
    type: integer
    description: Number of histogram bins, shared by all samples
    default: "50"
  - name: label_ids
    type: string
    description: Identifiers to mark and name on the rank plot, comma-separated; matched against the id columns
  - name: x_label
    type: string
    description: Title of the value axis
  - name: title
    type: string
    description: Plot title
---

# Histogram or density of values

Shows how the values of each sample (column) are spread. One curve, outline or box per sample,
coloured by group when `group_dict` is given; or one per group with `pool_groups`; or, for a
long table, one per category of `split_by`.

```bash
python scripts/distribution_plot.py --input matrix.csv --kind density --transform log2 \
  --group_dict '{"control": ["c1","c2"], "treated": ["t1","t2"]}' --output_dir out

python scripts/distribution_plot.py --input matrix.csv --kind rank --columns mean_intensity \
  --transform log10 --label_ids ALB,TP53 --output_dir out
```

## Options

- `kind`
  - `histogram`: counts in `bins` equal bins between the smallest and largest value of all the
    series; filled bars for one series, outlines for several.
  - `density`: Gaussian kernel density (`scipy.stats.gaussian_kde`, Scott's bandwidth) on 200
    points.
  - `cumulative`: empirical cumulative distribution, the fraction of values at or below x.
  - `box`: box from first to third quartile with the median, whiskers to the last value within
    1.5 x IQR, points beyond drawn singly.
  - `ridgeline`: the densities stacked one row per series, all to one scale.
  - `rank`: values sorted from high to low against their rank (dynamic range / S-curve). Each
    column is ranked on its own. `label_ids` marks the named proteins with a dot on every curve
    and names them on the first.
- `group_dict` takes groups the way `statistical-testing` does. With `pool_groups`, a group's
  distribution is all the values of its samples together; for `rank`, each protein's mean over
  the group's samples is ranked instead.
- `split_by`: needs exactly one column in `columns`, the values; rows are split by the category.
- `transform`: `log2` or `log10`. Missing values are always left out; zeros are kept as numbers
  unless `zero_is_missing` or a log is asked for.
- More than 8 series cannot each have a colour that can be told from the others: shades of one
  colour are used and the legend is dropped past 12. Give `group_dict` to colour by group.

## What it writes

- `distribution_plot.png` (200 dpi).
- `distribution_data.csv`, the plotted numbers: for a histogram `bin_left`, `bin_right` and the
  count per series; for density and ridgeline `x` and the density per series; for cumulative `x`
  and the fraction at or below x per series; for box `whisker_low`, `q1`, `median`, `q3`,
  `whisker_high`, `n_outliers` per series; for rank `series`, the identifier columns, `rank`,
  `value` (and `labelled`).
- `distribution_summary.csv`: per series `n_values`, `mean`, `sd`, `median`, `q1`, `q3`, `min`,
  `max` (after the transform), with its `group` when samples are grouped.

## What it does not do

- No test of whether two distributions differ (Kolmogorov-Smirnov, t-test): use
  `statistical-testing`.
- No normalisation: the values are plotted as given. To compare before and after, run it on
  both tables.
- No two-dimensional density: a scatter with density colouring is `scatter-plot`.
- Peptide length, mass error, missed cleavage and coverage distributions are
  `id-quality-plots`.
