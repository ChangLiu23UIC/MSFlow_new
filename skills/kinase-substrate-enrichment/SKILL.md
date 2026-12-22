---
name: kinase-substrate-enrichment
description: >
  Kinase activity inferred from phosphoproteomics by kinase-substrate
  enrichment analysis (KSEA): scores each kinase by the log2 fold change of its
  known substrate phosphosites against all quantified sites (z-score of Casado
  et al. 2013 as in the KSEA App of Wiredja et al. 2017), with p-values,
  Benjamini-Hochberg correction and a bar chart of kinase z-scores. Use after a
  differential test on phosphosites when a paper reports KSEA, kinase activity
  inference, upstream kinase analysis or kinase-substrate enrichment. Needs a
  kinase-substrate table as a file (PhosphoSitePlus Kinase_Substrate_Dataset,
  or columns kinase, substrate, site).
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "Kinase_Substrate_Dataset*"
outputs:
  - "ksea_results.csv"
  - "ksea_kinase_substrate_links.csv"
  - "ksea_barplot.png"
  - "*.csv"
  - "*.png"
parameters:
  - name: input
    type: string
    description: Phosphosite results table with a gene column, the site (residue and position) and a log2 fold change
    required: true
  - name: input_kinase_substrate
    type: string
    description: Kinase-substrate table. Either the PhosphoSitePlus Kinase_Substrate_Dataset (columns GENE, KINASE, KIN_ORGANISM, SUB_GENE, SUB_ORGANISM, SUB_MOD_RSD) or a table with columns kinase, substrate, site
    required: true
  - name: output_dir
    type: string
    description: Folder for the result tables and plots
    required: true
  - name: gene_column
    type: string
    description: Column with the gene symbol of the phosphoprotein
    default: "Gene"
  - name: site_column
    type: string
    description: Column with residue and position together, such as S15 or Y204 (several sites separated by ; are each counted)
    default: "Site"
  - name: residue_column
    type: string
    description: Column with the residue letter, when residue and position are in separate columns
  - name: position_column
    type: string
    description: Column with the position in the protein, when residue and position are in separate columns
  - name: logfc_column
    type: string
    description: Column of log2 fold changes
    default: "log2FC"
  - name: organism
    type: string
    description: Keep only kinase-substrate pairs where kinase and substrate are of this organism (PhosphoSitePlus table only), for example human or mouse
  - name: min_substrates
    type: integer
    description: Fewest substrate sites of a kinase that must be in the data for the kinase to be scored
    default: "5"
  - name: tail
    type: enum
    values: ["two-sided", "one-sided"]
    description: p-value from the normal distribution, two-sided or one-sided (the KSEA App reports one-sided)
    default: "two-sided"
  - name: padj_threshold
    type: number
    description: Adjusted p-value at or below which a kinase is marked significant
    default: "0.05"
  - name: top_n
    type: integer
    description: Kinases shown in the bar chart, by absolute z-score
    default: "30"
  - name: sample_columns
    type: string
    description: Columns to score one by one for a kinase z-score per sample, comma-separated (log2 ratios, or log2 intensities with center_rows)
  - name: center_rows
    type: boolean
    description: Subtract each site's mean over the sample columns before per-sample scoring
    default: "false"
---

# Kinase-substrate enrichment analysis (KSEA)

Infers which kinases changed activity from the phosphosites they are known to
phosphorylate. For each kinase with at least `min_substrates` substrate sites
in the data:

    z = (mean log2FC of its substrate sites - mean log2FC of all sites) * sqrt(m) / SD

`m` is the number of substrate sites found, `SD` the standard deviation of
log2FC over all sites in the table. p comes from the standard normal
distribution and is corrected over kinases by Benjamini-Hochberg.

## Usage

```bash
python scripts/kinase_substrate_enrichment.py --input phospho_deg.csv \
  --input_kinase_substrate Kinase_Substrate_Dataset.txt --organism human \
  --output_dir ksea --gene_column Gene --site_column Site --logfc_column log2FC
```

With residue and position in separate columns, and a score per sample:

```bash
python scripts/kinase_substrate_enrichment.py --input sites.tsv \
  --input_kinase_substrate ks.csv --output_dir ksea \
  --residue_column "Amino acid" --position_column Position \
  --sample_columns "ratio_1,ratio_2,ratio_3"
```

## The two input tables

- Phosphosites: one row per site (or peptide). Gene symbols are compared
  without regard to letter case; of `GENE1;GENE2` the first is used. Sites may
  be written `S15`, `s15`, `Ser15`, `pS15` or `S15-p`. Rows for the same gene
  and site are averaged first, as the KSEA App does.
- Kinase-substrate table: the PhosphoSitePlus download
  (`Kinase_Substrate_Dataset`, tab-separated, its leading note lines are
  skipped; the kinase is named by its `GENE` column) or any table with columns
  `kinase`, `substrate`, `site`. The file is not shipped with the skill:
  PhosphoSitePlus has its own licence and must be downloaded by the user.

## Options

| Parameter | Meaning | Default |
|-----------|---------|---------|
| `--gene_column`, `--site_column` | gene symbol; residue+position | `Gene`, `Site` |
| `--residue_column`, `--position_column` | when the site is in two columns | - |
| `--logfc_column` | log2 fold change | `log2FC` |
| `--organism` | filter PhosphoSitePlus pairs | all organisms |
| `--min_substrates` | substrate sites needed per kinase | 5 |
| `--tail` | `two-sided` or `one-sided` p | `two-sided` |
| `--padj_threshold` | BH-adjusted p marked significant | 0.05 |
| `--top_n` | kinases in the bar chart | 30 |
| `--sample_columns`, `--center_rows` | a z-score per sample column | off |

## Output files

- `ksea_results.csv`: `Kinase`, `n_substrates`, `mean_log2FC`, `enrichment`
  (mean of substrates minus mean of all sites), `z_score`, `p_value`,
  `adj_p_value`, `significant`, `direction`, `substrates` (`GENE_SITE;...`).
- `ksea_kinase_substrate_links.csv`: every kinase-substrate site pair found in
  the data with its log2FC: an edge list for a kinase-substrate network.
- `ksea_barplot.png` and `ksea_barplot.csv`: z-scores of the top kinases.
- `ksea_sample_scores.csv` and `.png` (with `--sample_columns`): kinases by
  samples matrix of z-scores, each sample scored against its own mean and SD.

## Where it differs from the KSEA App

- The default p-value is two-sided; the KSEA App reports the one-sided
  `pnorm(-|z|)`. `--tail one-sided` gives the App's value (half the two-sided).
- Only pairs in the table you give are used. The App can add NetworKIN
  predictions; to do the same, add them as rows of the table.
- Fold changes are taken as log2 already (the App takes linear fold changes
  and logs them).

## What it does not do

- No kinase-substrate prediction from sequence (NetworKIN, RoKAI, motif
  scoring), no INKA score, no KEA3 kinase-library enrichment, no PTM-SEA.
- No kinome tree drawing and no network picture; the links table can be opened
  in Cytoscape.
- It does not test the phosphosites: run `deg-analysis` or
  `statistical-testing` on the site table first.
