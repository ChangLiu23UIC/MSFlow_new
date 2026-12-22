---
name: category-pie-chart
description: >
  Pie chart, donut chart or horizontal bar chart of how many proteins (rows) fall in each category
  of an annotation column, or of the summed intensity per category, with small categories merged
  into "other". Use for the composition of a protein list by subcellular localisation, protein
  class, GO category, kinase family, modification type, regulation (up / down / unchanged) or
  molecular weight range, for one table or one chart per sample or group. Writes the counts and
  percentages as a table.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "category_chart.png"
  - "category_counts.csv"
parameters:
  - name: input
    type: string
    description: Table with one row per protein (or peptide, site) and a column holding its category
    required: true
  - name: output_dir
    type: string
    description: Folder for the chart and the counts table
    required: true
  - name: category
    type: string
    description: Column holding the category of each row (for example Localization, Class, significant)
    required: true
  - name: value
    type: string
    description: Numeric column to sum per category (for example an intensity) instead of counting rows
  - name: kind
    type: enum
    values: ["auto", "pie", "donut", "bar"]
    description: Chart type; auto draws a pie for up to 8 categories and a horizontal bar chart for more
    default: "auto"
  - name: top_n
    type: integer
    description: Keep this many largest categories and merge the rest into "other"
    default: "8"
  - name: min_percent
    type: number
    description: Categories smaller than this percent of the total are merged into "other"
    default: "0"
  - name: other_label
    type: string
    description: Name of the merged category
    default: "other"
  - name: separator
    type: string
    description: Text that separates several categories in one cell (for example ";"); the row is counted once in each
  - name: bins
    type: string
    description: Comma-separated edges that cut a numeric category column into ranges, for example 10,25,50,100 for molecular weight in kDa
  - name: drop_missing
    type: boolean
    description: Leave out rows with no category instead of counting them as "not annotated"
    default: "false"
  - name: missing_label
    type: string
    description: Name given to rows with no category
    default: "not annotated"
  - name: split_by
    type: string
    description: Column naming the sample or group of each row; one chart is drawn per value (at most 12)
  - name: title
    type: string
    description: Chart title
---

# Pie or donut chart of categories

Counts the rows of a table per value of one column and draws the shares. With `value`, a numeric
column is summed per category instead (share of total intensity rather than share of proteins).

```bash
python scripts/category_pie_chart.py --input annotated_proteins.csv --category Localization \
  --separator ";" --top_n 6 --kind donut --output_dir out

python scripts/category_pie_chart.py --input proteins.csv --category "Mol. weight [kDa]" \
  --bins 10,25,50,100 --output_dir out
```

## Options

- `kind`: `pie`, `donut` (the total is written in the hole), `bar` (horizontal bars, largest on
  top, each labelled with its count and percent). `auto` picks a bar chart when more than 8
  categories are shown, because a pie with many slices cannot be read.
- `top_n`, `min_percent`: categories ranked after `top_n`, or under `min_percent` of the total,
  are merged into `other_label`. A single small category is left as it is. At most 8 categories
  get a colour of their own; "other" and "not annotated" are grey.
- `separator`: a cell such as `nucleus;cytoplasm` counts the row in both categories, so the
  counts can add up to more than the number of rows (and with `value`, the row's value is added
  to each of its categories).
- `bins`: turns a numeric column into ranges `< a`, `a to b`, ..., `>= z` (the lower edge belongs
  to the range) and keeps them in that order; nothing is merged into "other".
- Rows with an empty category are counted as `missing_label` unless `drop_missing` is set.
- `split_by`: one chart per sample or group. The categories kept are chosen on the whole table
  and shown with the same colour in every chart; the others are "other" in each.

## What it writes

- `category_chart.png` (200 dpi).
- `category_counts.csv`: `category`, `count` (or `sum_of_<value>`), `percent`, and the
  `split_by` column first when it is used. These are the plotted numbers.

## What it does not do

- It does not look up annotations (localisation, class, GO): the category column must already be
  in the table.
- No waffle (dot) chart and no sunburst of a nested ontology; one level of categories only.
- No test of whether a category is over-represented: that is `pathway-enrichment`.
- Counts per sample from a wide intensity matrix are `id-count-summary`.
