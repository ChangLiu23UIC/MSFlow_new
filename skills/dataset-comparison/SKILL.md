---
name: dataset-comparison
description: >
  Compare two results tables on a shared identifier: protein against mRNA
  (proteome vs transcriptome), two comparisons of the same experiment, or own
  data against a published dataset. Draws the scatter of the two log2 fold
  changes with Pearson and Spearman correlation and the linear regression
  line, counts proteins per quadrant (concordant up/up and down/down,
  discordant, changed in one only) with fold-change and optional adjusted-p
  thresholds, writes the list for each quadrant, and with more than two
  tables a correlation matrix. Use when a paper reports protein-mRNA
  correlation, correlation of fold changes between datasets, or
  agreement with published data.
inputs:
  - "deg_results.csv"
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "comparison_table.csv"
  - "comparison_stats.csv"
  - "quadrant_counts.csv"
  - "comparison_scatter.png"
  - "*.csv"
  - "*.png"
parameters:
  - name: input
    type: string
    description: First results table (x axis), with the shared identifier and a log2 fold change column
    required: true
  - name: input_other
    type: string
    description: Second results table (y axis), for example the mRNA or the published dataset
    required: true
  - name: input_more
    type: string
    description: Further results tables for the correlation matrix (several comma-separated on the command line); they use id_column and logfc_column
  - name: output_dir
    type: string
    description: Folder for the tables and plots
    required: true
  - name: id_column
    type: string
    description: Identifier column the tables share
    default: "Gene"
  - name: id_column_other
    type: string
    description: Identifier column of the second table, if it has another name
  - name: logfc_column
    type: string
    description: Numeric column to compare (log2 fold change; any numeric column works)
    default: "log2FC"
  - name: logfc_column_other
    type: string
    description: That column in the second table, if it has another name
  - name: label
    type: string
    description: Name of the first dataset on the axis and in column names (default its file name)
  - name: label_other
    type: string
    description: Name of the second dataset
  - name: fc_threshold
    type: number
    description: Absolute log2 fold change from which a protein counts as changed in the first table
    default: "1.0"
  - name: fc_threshold_other
    type: number
    description: The threshold for the second table (default the same as fc_threshold)
  - name: padj_column
    type: string
    description: Adjusted p-value column, read when padj_threshold is given
    default: "adj_p_value"
  - name: padj_threshold
    type: number
    description: If given, a change counts in a table only when its adjusted p-value is also at or below this
  - name: correlation_method
    type: enum
    values: ["pearson", "spearman"]
    description: Correlation used in the matrix across more than two tables
    default: "pearson"
  - name: duplicates
    type: enum
    values: ["mean", "first", "error"]
    description: What to do when an identifier is on several rows of a table
    default: "mean"
  - name: ignore_case
    type: boolean
    description: Match identifiers without regard to letter case
    default: "false"
  - name: log2
    type: boolean
    description: Take log2 of the compared columns first, for abundances, spectral counts or TPM (values of zero or below are left out)
    default: "false"
  - name: label_top
    type: integer
    description: Number of points farthest from the origin to name on the scatter
    default: "0"
  - name: title
    type: string
    description: Plot title (default the correlation and the regression line)
---

# Comparison of protein with mRNA or another dataset

Joins two results tables on an identifier they share and asks how well their
changes agree.

## Usage

Protein against mRNA fold changes:

```bash
python scripts/dataset_comparison.py --input protein_deg.csv --input_other rnaseq_deg.csv \
  --id_column Gene --logfc_column log2FC --logfc_column_other log2FoldChange \
  --label protein --label_other mRNA --fc_threshold 1 --padj_threshold 0.05 \
  --output_dir protein_vs_mrna
```

Abundance against a published abundance table, on a log scale:

```bash
python scripts/dataset_comparison.py --input ibaq.csv --input_other published.tsv \
  --logfc_column iBAQ --logfc_column_other copies_per_cell --log2 --output_dir vs_published
```

## Options

| Parameter | Meaning | Default |
|-----------|---------|---------|
| `--id_column`, `--id_column_other` | shared identifier | `Gene` |
| `--logfc_column`, `--logfc_column_other` | column compared | `log2FC` |
| `--label`, `--label_other` | dataset names | file names |
| `--fc_threshold`, `--fc_threshold_other` | changed if absolute value is at least this | 1.0 |
| `--padj_threshold`, `--padj_column` | also require an adjusted p-value | off, `adj_p_value` |
| `--duplicates` | repeated identifier: `mean`, `first`, `error` | `mean` |
| `--ignore_case` | case-insensitive join | off |
| `--log2` | log2 of both columns first | off |
| `--input_more`, `--correlation_method` | correlation matrix over more tables | -, `pearson` |
| `--label_top`, `--title` | plot | 0, - |

Only identifiers with a number in both tables are compared. The adjusted
p-value column is also found under the names `padj`, `adj.P.Val`, `FDR`,
`q_value`.

Quadrants, by the thresholds: `up_up` and `down_down` (concordant), `up_down`
and `down_up` (discordant; first table's direction is named first),
`only_first`, `only_other`, `unchanged`.

## Output files

- `comparison_table.csv`: the identifier, the two values
  (`<column>_<label>`), adjusted p-values where the tables had them, and
  `quadrant`. These are the points of the scatter.
- `comparison_stats.csv`: `n_first`, `n_other`, `n_shared`, `pearson_r`,
  `pearson_p`, `spearman_rho`, `spearman_p`, `slope`, `intercept`,
  `r_squared`, `slope_stderr` (least squares of the second on the first),
  `percent_same_sign`, `n_changed_in_both`, `n_concordant`,
  `percent_concordant_of_changed_in_both`.
- `quadrant_counts.csv`: number and percentage per quadrant.
- `quadrant_<name>.csv`: the list for each quadrant that is not empty (not
  written for `unchanged`).
- `comparison_scatter.png`: scatter coloured by quadrant with the regression
  line and threshold lines.
- `correlation_matrix.csv`, `correlation_matrix_n.csv` (identifiers shared by
  each pair) and `correlation_matrix.png`, with `--input_more`.

## What it does not do

- No overlap of protein lists as sets: use `venn-diagram` or
  `shared-unique-proteins`. No annotation against a hit list: use
  `annotate-proteins`.
- No correlation between samples of one matrix: use `correlation-analysis` or
  `correlation-heatmap`.
- No identifier mapping between the tables (accession to gene symbol,
  orthologues); join on a column both already have.
- No per-gene protein-mRNA correlation across samples, no codon or sequence
  feature analysis, no overlaid time profiles; it compares one number per
  identifier from each table.
- The regression is ordinary least squares of the second table on the first;
  no Deming or robust fit.
