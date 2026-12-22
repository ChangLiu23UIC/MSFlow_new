---
name: enrichment-dot-plot
description: >
  Plot an enrichment results table that already exists (GO, KEGG, Reactome terms from Enrichr /
  gseapy, clusterProfiler, DAVID, STRING, g:Profiler, Metascape, or pathway-enrichment and
  stringdb-enrichment in this project): bar chart of -log10 p-value or FDR, dot / bubble plot
  (dot size = gene count, colour = p-value, x = gene ratio or fold enrichment), mirrored bars of
  terms enriched among up- and down-regulated proteins, dot plot of several comparisons or
  clusters side by side, and heatmap of enrichment p-values across comparisons. Use after an
  enrichment step to draw its top terms; it does not compute the enrichment.
inputs:
  - "pathway_enrichment_results.csv"
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "enrichment_plot.png"
  - "enrichment_plot_data.csv"
parameters:
  - name: input
    type: string
    description: Enrichment results table with one row per enriched term (per comparison and direction when there are several)
    required: true
  - name: output_dir
    type: string
    description: Folder for the plot and its table
    required: true
  - name: kind
    type: enum
    values: ["dot", "bar", "mirror", "heatmap"]
    description: Dot (bubble) plot, bar chart of -log10 p, mirrored bars for up and down, or heatmap of -log10 p across comparisons
    default: "dot"
  - name: term_column
    type: string
    description: Column with the term name, when it is not found by name (Term, Description, Pathway, ...)
  - name: p_column
    type: string
    description: p-value or FDR column to plot; default is an adjusted one when the table has one (Adjusted P-value, p.adjust, FDR, ...)
  - name: count_column
    type: string
    description: Column with the number of genes in the term (Count, Overlap as k/n, ...); sets the dot size
  - name: ratio_column
    type: string
    description: Column for the x axis of the dot plot (GeneRatio, Rich factor, Fold Enrichment, Odds Ratio, NES, ...)
  - name: direction_column
    type: string
    description: Column saying whether the term is from the up or the down proteins (text, or a signed score)
  - name: comparison_column
    type: string
    description: Column naming the comparison, cluster or condition of each row
  - name: category_column
    type: string
    description: Column naming the library of the term (GO BP / CC / MF, KEGG); colours and groups the bars of the bar chart
  - name: comparison
    type: string
    description: Keep only the rows of this comparison (needed for bar and mirror when the table holds several)
  - name: up_value
    type: string
    description: How the direction column writes up-regulated (start of the word, any case)
    default: "up"
  - name: down_value
    type: string
    description: How the direction column writes down-regulated (start of the word, any case)
    default: "down"
  - name: p_cutoff
    type: number
    description: Only terms with the p-value (or FDR) at or below this are plotted
    default: "0.05"
  - name: top_n
    type: integer
    description: Number of terms shown, the smallest p first; per comparison and direction when there are several
    default: "15"
  - name: max_label_length
    type: integer
    description: Term names longer than this many characters are cut
    default: "55"
  - name: title
    type: string
    description: Plot title
---

# Enrichment bar, dot and heatmap plots

Draws the top terms of an enrichment table. The columns are found by the names the common tools
write (case is ignored) and can be named with the `..._column` parameters. A count written as
`5/120` (Enrichr `Overlap`, clusterProfiler `GeneRatio`) is read as count 5 and ratio 5/120.

```bash
python scripts/enrichment_dot_plot.py --input pathway_enrichment_results.csv --kind dot \
  --comparison "treated_vs_control" --top_n 20 --output_dir out

python scripts/enrichment_dot_plot.py --input enrichment_all.csv --kind heatmap \
  --comparison_column Cluster --p_column p.adjust --output_dir out
```

## Kinds

- `dot`: one row per term, the smallest p on top. x is the ratio column when every plotted term
  has one, else -log10 p; dot area follows the gene count; colour is -log10 p. When the table
  holds several comparisons, the comparisons become the x axis instead (one column of dots per
  comparison, and per direction when there is one), as in clusterProfiler's compareCluster plot.
- `bar`: horizontal bars of -log10 p, the gene count written at the end of each bar. With a
  category column the bars are grouped and coloured by library (up to 8).
- `mirror`: needs a direction column. Terms from the up proteins point right, terms from the
  down proteins point left, `top_n` of each.
- `heatmap`: terms in rows, comparisons (and directions) in columns, colour is -log10 p. A grey
  cell means the term is not in that comparison's rows at the cutoff; it is not drawn as zero.

For `dot` across comparisons and for `heatmap`, the terms shown are the `top_n` of each
comparison put together, and each is shown in every comparison where it passes `p_cutoff`.

## Notes

- Terms above `p_cutoff` are never plotted. If none passes, it stops and reports the smallest p
  in the table.
- When the same term is listed twice in one comparison and direction (two libraries), the row
  with the smaller p is kept.
- A p-value of exactly 0 is drawn as 1e-300.

## What it writes

- `enrichment_plot.png` (200 dpi).
- `enrichment_plot_data.csv`: the plotted rows in plot order: `term`, `comparison`,
  `direction`, `category` when present, the p column under its own name, `neg_log10_p`
  (`signed_neg_log10_p` for mirror), `count`, `ratio`.

## What it does not do

- It does not run an enrichment or correct p-values: use `pathway-enrichment` or
  `stringdb-enrichment` first, or bring a table from another tool.
- No GSEA running-score curve, no term-gene network (cnetplot), no clustering of the heatmap
  rows, no merging of redundant GO terms.
