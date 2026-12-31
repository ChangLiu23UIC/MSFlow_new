---
name: pathway-enrichment
description: >
  Over-representation analysis via Enrichr for significant genes, genes passing
  a paper-defined symmetric linear fold threshold, or an explicit author list.
  Use gsea for ranked data. Enrichr receives selected gene symbols.
inputs:
  - "deg_results.csv"
  - "*.csv"
  - "*.tsv"
  - "*.txt"
outputs:
  - "pathway_enrichment_results.csv"
  - "*.png"
parameters:
  - name: selection
    type: enum
    values: ["significance", "fold_change", "author_list"]
    default: "significance"
    description: Gene selection rule supported by the paper
  - name: fold_threshold
    type: number
    description: Minimum linear fold ratio above one, applied symmetrically
  - name: input_author
    type: string
    description: Supplied author_genes.csv with Gene symbols or Protein identifiers
  - name: deg_results
    type: string
    description: DEG results table with gene identifiers and statistics
    required: true
  - name: output_dir
    type: string
    description: Output directory for enrichment results and plots
    required: true
  - name: gene_sets
    type: string
    description: Comma-separated Enrichr libraries
    default: "KEGG_2021_Human"
  - name: organism
    type: enum
    values: ["human", "mouse", "yeast", "fly", "worm", "fish"]
    description: Organism for Enrichr
    default: "human"
  - name: comparison_col
    type: string
    description: Column identifying the comparison (for multi-comparison input)
  - name: padj_cutoff
    type: number
    description: Adjusted p-value cutoff for selecting input genes
    default: "0.05"
  - name: top_n_pathways
    type: number
    description: Number of top pathways to show in plots
    default: "20"
  - name: create_dot_plot
    type: boolean
    description: Render an enrichment dot plot
    default: "false"
  - name: create_heatmap
    type: boolean
    description: Render an enrichment heatmap across comparisons
    default: "false"
---

# Pathway Enrichment Analysis

Identify enriched biological pathways from DEG results.

**Script**: `scripts/pathway_enrichment.py`
**Reference**: `references/pathway_enrichment.md`

## Usage

```bash
python scripts/pathway_enrichment.py --deg_results deg_results/deg_results.csv \
  --output_dir pathway_results --create_dot_plot
```

Multiple libraries:

```bash
python scripts/pathway_enrichment.py --deg_results deg.csv --output_dir pathways \
  --gene_sets "KEGG_2021_Human,GO_Biological_Process_2021" --create_dot_plot
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--deg_results` | DEG results table | required |
| `--output_dir` | Output directory | required |
| `--gene_sets` | Enrichr libraries (comma-separated) | `KEGG_2021_Human` |
| `--organism` | Organism | `human` |
| `--comparison_col` | Comparison-identifier column | — |
| `--padj_cutoff` | Adjusted p-value cutoff for input genes | `0.05` |
| `--top_n_pathways` | Top pathways in plots | `20` |
| `--create_dot_plot` | Render dot plot | off |
| `--create_heatmap` | Render enrichment heatmap | off |

## Process

1. Select significant genes from the DEG results by `--padj_cutoff`.
2. Query the specified Enrichr libraries via gseapy.
3. Collect enriched terms with their statistics.
4. Write `pathway_enrichment_results.csv` and optional plots.

## Output Files

- `pathway_enrichment_results.csv` — enriched pathways with statistics.
- `*.png` — dot plot / enrichment heatmap when requested.

## Dependencies

Requires `gseapy` (and network access to Enrichr):

```bash
pip install gseapy
```

## Notes

- Input typically comes from `deg-analysis` or `statistical-testing`.
