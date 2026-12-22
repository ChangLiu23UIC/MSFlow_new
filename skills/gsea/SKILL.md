---
name: gsea
description: >
  Gene set enrichment analysis (GSEA) on a ranked list of all measured genes, or
  one enrichment score per gene set and sample (single-sample GSEA, ssGSEA,
  GSVA). Use when a paper reports GSEA, GSEAPreranked, fgsea, normalised
  enrichment scores (NES), leading-edge genes, a running enrichment score plot,
  or ssGSEA / GSVA pathway scores per sample. Reads the gene sets from a local
  GMT file (MSigDB hallmark, Reactome, KEGG, GO, regulons, any custom sets).
  Unlike pathway-enrichment it needs no cutoff: every gene is used, ranked by
  log2 fold change, signed -log10 p, or t statistic.
inputs:
  - "deg_results.csv"
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.gmt"
outputs:
  - "gsea_results.csv"
  - "ssgsea_scores.csv"
  - "gsva_scores.csv"
  - "*.png"
  - "*.csv"
parameters:
  - name: input
    type: string
    description: Results table with a gene column and a ranking statistic (prerank), or a matrix of genes by samples (ssgsea, gsva)
    required: true
  - name: input_gmt
    type: string
    description: Gene sets as a GMT file (tab-separated lines of set name, description, genes). Needed unless enrichr_library is given
  - name: output_dir
    type: string
    description: Folder for the result tables and plots
    required: true
  - name: method
    type: enum
    values: ["prerank", "ssgsea", "gsva"]
    description: prerank is GSEA on a ranked results table; ssgsea and gsva give one score per gene set and sample from a matrix
    default: "prerank"
  - name: gene_column
    type: string
    description: Column of gene names, written the same way as in the gene sets
    default: "Gene"
  - name: rank_by
    type: enum
    values: ["log2FC", "signed_p", "t", "column"]
    description: What to rank genes by. signed_p is the sign of the fold change times -log10 p; column is any numeric column named in rank_column
    default: "log2FC"
  - name: logfc_column
    type: string
    description: Column of log2 fold changes
    default: "log2FC"
  - name: p_column
    type: string
    description: Column of p-values, for rank_by signed_p
    default: "p_value"
  - name: t_column
    type: string
    description: Column of t statistics, for rank_by t
    default: "t_statistic"
  - name: rank_column
    type: string
    description: Column to rank by when rank_by is column
  - name: sample_columns
    type: string
    description: Sample columns to score with ssgsea or gsva, comma-separated (default every numeric column)
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns of the matrix, space-separated
    default: "Protein Gene"
  - name: min_size
    type: integer
    description: Fewest genes of a set that must be in the data for the set to be tested
    default: "15"
  - name: max_size
    type: integer
    description: Most genes of a set in the data
    default: "500"
  - name: permutations
    type: integer
    description: Number of gene-set permutations for prerank
    default: "1000"
  - name: weight
    type: number
    description: Exponent on the ranking score in the running sum (default 1 for prerank, 0.25 for ssgsea; 0 is the classic unweighted score)
  - name: sample_norm
    type: enum
    values: ["rank", "log", "log_rank", "custom"]
    description: How ssgsea transforms each sample before scoring (rank is the original method; custom uses the values as they are)
    default: "rank"
  - name: kcdf
    type: enum
    values: ["Gaussian", "Poisson", "none"]
    description: Kernel for gsva (Gaussian for log intensities, Poisson for counts, none for the empirical distribution)
    default: "Gaussian"
  - name: fdr_threshold
    type: number
    description: FDR q-value at or below which a gene set is marked significant
    default: "0.25"
  - name: top_n
    type: integer
    description: Gene sets shown in the NES bar chart (half up, half down) or in the per-sample heatmap
    default: "20"
  - name: n_enrichment_plots
    type: integer
    description: Number of running-score enrichment plots to draw, for the sets with the largest absolute NES
    default: "5"
  - name: create_dot_plot
    type: boolean
    description: Also draw a dot plot of the top gene sets (NES, size, FDR)
    default: "false"
  - name: enrichr_library
    type: string
    description: Name of an Enrichr library (for example KEGG_2021_Human) to download in place of a GMT file. Needs network access; off unless given
  - name: organism
    type: string
    description: Organism of the Enrichr library
    default: "human"
  - name: seed
    type: integer
    description: Seed for the permutations
    default: "0"
  - name: threads
    type: integer
    description: Threads for gseapy
    default: "2"
---

# GSEA and single-sample GSEA

Enrichment of gene sets along a ranked list of every measured gene (preranked
GSEA), or a score per gene set in each sample (ssGSEA, GSVA). The statistics
are computed by `gseapy`; the gene sets come from a GMT file on disk.

## Usage

Preranked GSEA from a differential-expression table:

```bash
python scripts/gsea.py --input deg_results.csv --input_gmt h.all.symbols.gmt \
  --output_dir gsea --rank_by signed_p --p_column pvalue
```

ssGSEA scores per sample from a log2 matrix:

```bash
python scripts/gsea.py --input log2_matrix.csv --input_gmt reactome.gmt \
  --output_dir ssgsea --method ssgsea
```

## Options

| Parameter | Meaning | Default |
|-----------|---------|---------|
| `--method` | `prerank`, `ssgsea` or `gsva` | `prerank` |
| `--gene_column` | gene names, as in the gene sets | `Gene` |
| `--rank_by` | `log2FC`, `signed_p` (sign of log2FC x -log10 p), `t`, or any `column` | `log2FC` |
| `--logfc_column`, `--p_column`, `--t_column`, `--rank_column` | where the ranking statistic is | `log2FC`, `p_value`, `t_statistic`, - |
| `--min_size`, `--max_size` | genes of a set that must be in the data | 15, 500 |
| `--permutations` | gene-set permutations | 1000 |
| `--weight` | exponent on the score | 1 (prerank), 0.25 (ssgsea) |
| `--sample_columns`, `--id_columns` | which columns of the matrix are samples | all numeric; `Protein Gene` |
| `--sample_norm` | ssGSEA transform of each sample | `rank` |
| `--kcdf` | GSVA kernel | `Gaussian` |
| `--fdr_threshold` | q-value marked significant | 0.25 |
| `--top_n`, `--n_enrichment_plots`, `--create_dot_plot` | what is drawn | 20, 5, off |
| `--enrichr_library`, `--organism` | download an Enrichr library instead of reading a GMT (network) | off |
| `--seed` | permutation seed | 0 |

A gene on several rows of the results table keeps the row with the largest
absolute score; in a matrix its rows are averaged. Rows with a missing value in
any chosen sample are left out of ssGSEA/GSVA. A p-value of exactly 0 is ranked
as the smallest non-zero p-value in the table.

## Output files

`prerank`:

- `gsea_results.csv`: one row per gene set: `Term`, `ES`, `NES`, `p_value`
  (nominal), `adj_p_value` (FDR q-value), `fwer_p_value`, `set_size`,
  `matched_size`, `leading_edge_size`, `leading_edge_genes` (`;`-separated),
  `significant`, `direction` (Up = enriched at the top of the ranking).
- `ranked_list.csv`: the ranking that was tested.
- `gsea_nes_barplot.png` and `.csv`: NES of the top sets in each direction
  (faded bars are above the FDR threshold); `gsea_dot_plot.png` if asked.
- `enrichment_<set>.png` and `.csv`: running enrichment score, hit positions and
  ranking score for the top sets.

`ssgsea` / `gsva`:

- `ssgsea_scores.csv` (normalised scores, gene sets x samples) and
  `ssgsea_raw_scores.csv`, or `gsva_scores.csv`. The first column is `Term`;
  pass `--id_columns Term` to `statistical-testing`, `deg-analysis` or
  `deg-heatmap` to compare the scores between groups.
- `<method>_scores_heatmap.png` and `.csv`: the `top_n` most variable sets,
  z-scored per set.

## What it does not do

- No over-representation test on a list of significant proteins: use
  `pathway-enrichment` or `stringdb-enrichment`.
- Only gene-set permutation (GSEAPreranked, fgsea). The phenotype-permutation
  GSEA of the Broad desktop program, which shuffles sample labels on the
  expression matrix, is not run. p-values are limited by the number of
  permutations (smallest is about 1 / permutations); fgsea's adaptive
  multilevel p-values are not computed, so very small p-values differ from fgsea.
- ssGSEA normalised scores are gseapy's: the raw score divided by the range of
  all raw scores, not the per-sample z-scores some R scripts report.
- No enrichment-map network of overlapping gene sets, no cisTarget motif
  discovery (a regulon or motif target list works as a gene set if given as GMT).
- It does not map identifiers: the gene column and the GMT must use the same
  names (symbols with symbols, same species and letter case).
