---
name: taxonomy-summary
description: >
  Metaproteomics taxonomy summary: assigns each peptide to the lowest common
  ancestor (LCA) of the lineages it matches, sums the intensity of
  taxon-specific (taxon-unique) peptides per taxon and rank in every sample,
  and reports each taxon's share as a biomass estimate, with a stacked bar
  chart of taxon composition per sample and a taxon-by-function summed
  intensity table. Use for microbiome / mixed-species samples (MetaLab,
  Unipept style output, or a peptide table with a species column in a
  co-culture) when the question is "how much of the sample is each taxon".
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "taxon_share.csv"
  - "taxon_intensity.csv"
  - "peptide_taxonomy.csv"
  - "taxonomy_stacked_bar.png"
  - "taxonomy_stacked_bar.csv"
  - "taxon_function.csv"
parameters:
  - name: input
    type: string
    description: Peptide (or protein) table with one intensity column per sample, and a taxon column unless input_lineage is given
    required: true
  - name: input_lineage
    type: string
    description: Optional peptide-to-lineage table, joined on peptide_column; a peptide may have several rows (one per matching lineage)
  - name: output_dir
    type: string
    description: Folder for the results
    required: true
  - name: sample_columns
    type: string
    description: Intensity columns, space- or comma-separated. Default every numeric column
  - name: peptide_column
    type: string
    description: Peptide identifier; the key shared with input_lineage
    default: "Peptide"
  - name: taxon_column
    type: string
    description: Column with a taxon name or a lineage string such as Bacteria;Firmicutes;Clostridia
    default: "Taxon"
  - name: rank_columns
    type: string
    description: Use these columns, one per rank from highest to lowest (e.g. "Superkingdom Phylum Genus"), instead of a lineage string
  - name: ranks
    type: string
    description: Names of the levels of the lineage string, highest first, space-separated
    default: "superkingdom phylum class order family genus species"
  - name: lineage_separator
    type: string
    description: Character between the ranks of one lineage
    default: ";"
  - name: alternatives_separator
    type: string
    description: Character between the lineages when one cell lists several
    default: "|"
  - name: function_column
    type: string
    description: Column with the function of each row (COG, KEGG, GO term); gives taxon_function.csv
    default: ""
  - name: share_of
    type: enum
    values: ["assigned", "all"]
    description: Shares as percent of the intensity assigned at that rank, or of all intensity including unassigned peptides
    default: "assigned"
  - name: min_peptides
    type: integer
    description: Taxon-specific rows a taxon needs to be reported
    default: "1"
  - name: plot_rank
    type: string
    description: Rank drawn in the stacked bar chart and used for the function table. Default the deepest rank that still holds at least half of the intensity
    default: ""
  - name: top_n
    type: integer
    description: Taxa shown in the chart; the rest are summed as Other
    default: "15"
  - name: title
    type: string
    description: Chart title
    default: ""
---

# Taxonomy summary (metaproteomics)

```bash
python scripts/taxonomy_summary.py --input peptides.csv --output_dir out \
  --taxon_column Lineage --ranks "superkingdom phylum class order family genus species" \
  --plot_rank family --function_column COG

# co-culture: one species column, shared peptides written "Homo sapiens;Mus musculus"
python scripts/taxonomy_summary.py --input peptides.tsv --output_dir out \
  --taxon_column Species --ranks species --lineage_separator ">" --alternatives_separator ";"
```

In a table with a single rank, set `lineage_separator` to a character that does not occur in the
names (such as `>`), so that the `;` between species is read as "either of these".

## How taxa are given

- a lineage string per row (`taxon_column`), ranks separated by `lineage_separator`, several
  matching lineages separated by `alternatives_separator`;
- or one column per rank (`rank_columns`);
- or a second table (`input_lineage`) with the same key column and either of the above, with
  as many rows per peptide as it has matching lineages.

A lineage ends at its first blank rank (blank, NA, unassigned, unclassified).

## Method

1. LCA: a peptide gets the longest common start of all its lineages. A peptide shared by two
   genera of one family is assigned to the family; one shared by two species in a `species`-only
   table gets no taxon.
2. At each rank, the peptides whose LCA is at that rank or deeper are taxon-specific there. Their
   intensities are summed per taxon and sample.
3. Share = a taxon's sum as percent of the sum over all taxa at that rank (`assigned`) or of all
   peptide intensity (`all`).

## What it writes

- `peptide_taxonomy.csv`: per row `n_lineages`, `lca_rank`, `lca_taxon`, `lca_lineage`.
- `taxon_intensity.csv` and `taxon_share.csv`: `rank`, `taxon`, `n_peptides`, one column per
  sample (summed intensity; percent).
- `taxonomy_stacked_bar.png` and `.csv`: shares at `plot_rank`, top taxa and Other.
- `taxon_function.csv`: `rank`, `taxon`, `function`, summed intensity per sample, at `plot_rank`.

## What it does not do

- It does not look taxa up: no Unipept or NCBI query, no database search. Lineages must be in
  the tables.
- Taxa are matched by name at each rank; two different taxa with the same name at one rank are
  merged.
- No correction for genome or proteome size, so the share is a biomass (protein mass) estimate,
  not a cell count.
- No statistics between groups (pass `taxon_intensity.csv` to `statistical-testing`), no
  taxon-specific functional enrichment, no chord diagrams or co-occurrence networks.
