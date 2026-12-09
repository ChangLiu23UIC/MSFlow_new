# Pathway Enrichment Analysis Reference

## Overview

Pathway enrichment analysis identifies biological pathways, processes, and functions that are over-represented in a set of differentially expressed genes/proteins. This helps interpret DEG results in the context of biological systems.

## Algorithm

### Function: `run_pathway_enrichment()`

```python
def run_pathway_enrichment(deg_df, gene_sets='KEGG_2021_Human', organism='human', padj_cutoff=0.05):
    # For each comparison and direction (Up/Down):
    # 1. Extract significant genes
    # 2. Run gseapy Enrichr (Over-Representation Analysis)
    # 3. Filter for significant pathways (padj < cutoff)
    # 4. Combine results across comparisons
    # 5. Return enriched pathways dataframe
```

### Steps:
1. **Input preparation**: Extract significant genes from DEG results
2. **Gene set selection**: Choose appropriate biological databases
3. **Statistical testing**: Hypergeometric test (Fisher's exact test)
4. **Multiple testing correction**: Benjamini-Hochberg FDR adjustment
5. **Result integration**: Combine across comparisons and directions

## Statistical Method

### Over-Representation Analysis (ORA)
- **Principle**: Tests if genes in a pathway are over-represented in DEG list
- **Statistical test**: Hypergeometric distribution (Fisher's exact test)
- **Null hypothesis**: Genes in pathway are randomly distributed
- **Alternative**: Genes in pathway are enriched in DEG list

### Hypergeometric Test Formula:
\[
P(X = k) = \frac{\binom{K}{k} \binom{N-K}{n-k}}{\binom{N}{n}}
\]

Where:
- \( N \): Total genes in background
- \( K \): Genes in pathway
- \( n \): DEGs in input list
- \( k \): DEGs in pathway

### Odds Ratio:
\[
\text{Odds Ratio} = \frac{k/(K-k)}{(n-k)/(N-K-n+k)}
\]
Measures strength of association (OR > 1 indicates enrichment)

## Gene Set Databases

### Common Databases:

#### 1. **KEGG Pathways**
- `KEGG_2021_Human`, `KEGG_2021_Mouse`, etc.
- Curated metabolic and signaling pathways
- Well-annotated, widely used

#### 2. **Gene Ontology (GO)**
- **Biological Process** (`GO_Biological_Process_2021`)
- **Molecular Function** (`GO_Molecular_Function_2021`)
- **Cellular Component** (`GO_Cellular_Component_2021`)
- Hierarchical ontology of gene functions

#### 3. **Reactome**
- `Reactome_2022`
- Curated human biological pathways
- Detailed mechanistic information

#### 4. **WikiPathways**
- `WikiPathways_2021_Human`
- Community-curated pathways
- Includes disease pathways

#### 5. **MSigDB Collections**
- **Hallmark** (`MSigDB_Hallmark_2020`): 50 well-defined biological states
- **Curated** (`MSigDB_Curated_2020`): Expert-curated gene sets
- **Regulatory** (`MSigDB_Regulatory_2020`): Regulatory target sets

## Interpretation

### Key Columns in Results:
- **`Term`**: Pathway/process name
- **`Overlap`**: Format "X/Y" where X = genes in both sets, Y = genes in pathway
- **`P-value`**: Raw hypergeometric p-value
- **`Adjusted P-value`**: FDR-corrected p-value
- **`Odds Ratio`**: Strength of enrichment
- **`Combined Score`**: Combined metric of p-value and enrichment
- **`Genes`**: List of overlapping genes
- **`comparison`**: DEG comparison name
- **`direction`**: "Up" or "Down" regulated

### Significance Criteria:
- **Statistical**: `Adjusted P-value < threshold` (default: 0.05)
- **Biological**: Consider odds ratio and gene overlap
- **Consistency**: Check across multiple comparisons

### Odds Ratio Interpretation:
- **OR = 1**: No enrichment
- **OR > 1**: Positive enrichment (more DEGs in pathway than expected)
- **OR < 1**: Negative enrichment (fewer DEGs than expected)
- **OR > 2**: Strong enrichment
- **OR > 5**: Very strong enrichment

## Usage Example

### Input DEG Results:
```
Protein    Gene    log2FC   padj     significant direction comparison
P12345     TP53    2.5      0.001    True        Up        Treatment_vs_Control
P67890     MYC     1.8      0.005    True        Up        Treatment_vs_Control
P13579     CDKN1A  1.2      0.010    True        Up        Treatment_vs_Control
```

### Command:
```bash
python scripts/pathway_enrichment.py --deg_results deg_results.csv --output_dir enrichment_results
```

### Output Results:
```
Term                          Overlap  P-value  Adjusted P-value  Odds Ratio  comparison           direction
p53 signaling pathway         5/68     1.2e-05  0.001            4.8         Treatment_vs_Control Up
Cell cycle                    7/124    3.4e-05  0.003            3.9         Treatment_vs_Control Up
Apoptosis                     4/56     0.0002   0.012            4.2         Treatment_vs_Control Up
```

## Command Line Usage

```bash
# Basic enrichment analysis
python scripts/pathway_enrichment.py --deg_results deg_results.csv --output_dir enrichment_results

# Multiple gene sets
python scripts/pathway_enrichment.py --deg_results deg_results.csv --output_dir results \
  --gene_sets "KEGG_2021_Human,GO_Biological_Process_2021"

# Custom parameters
python scripts/pathway_enrichment.py --deg_results deg_results.csv --output_dir results \
  --organism mouse --padj_cutoff 0.01 --comparison_col contrast

# With visualizations
python scripts/pathway_enrichment.py --deg_results deg_results.csv --output_dir results \
  --create_dot_plot --create_heatmap --top_n_pathways 15

# Specific gene sets
python scripts/pathway_enrichment.py --deg_results deg_results.csv --output_dir results \
  --gene_sets "Reactome_2022,MSigDB_Hallmark_2020"
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--deg_results` | DEG results file (CSV/TSV/Excel) | Required |
| `--output_dir` | Output directory for results | Required |
| `--gene_sets` | Enrichr library name(s) | `KEGG_2021_Human` |
| `--organism` | Organism for analysis | `human` |
| `--padj_cutoff` | Adjusted p-value threshold | `0.05` |
| `--comparison_col` | Column with comparison labels | `comparison` |
| `--create_dot_plot` | Create enrichment dot plot | `False` |
| `--create_heatmap` | Create enrichment heatmap | `False` |
| `--top_n_pathways` | Top pathways for plots | `10` |

## Output Files

### Generated Files:
1. **`pathway_enrichment_results.csv`**: Complete enrichment results
2. **`enrichment_summary.json`**: Summary statistics
3. **`enrichment_dot_plot.png`**: Dot plot visualization (if requested)
4. **`enrichment_heatmap.png`**: Heatmap visualization (if requested)

### Results Columns:
- `Term`: Pathway/process name
- `Overlap`: Gene overlap (X/Y format)
- `P-value`: Raw p-value
- `Adjusted P-value`: FDR-corrected p-value
- `Odds Ratio`: Enrichment strength
- `Combined Score`: Combined metric
- `Genes`: Overlapping gene symbols
- `comparison`: DEG comparison
- `direction`: "Up" or "Down"

## Visualization

### 1. Dot Plot
- **X-axis**: Odds ratio (enrichment strength)
- **Y-axis**: Pathway names
- **Color**: -log10(adjusted p-value)
- **Size**: Gene overlap count
- **Purpose**: Visualize top enriched pathways

### 2. Heatmap
- **Rows**: Pathways
- **Columns**: Comparisons × directions
- **Color**: -log10(adjusted p-value)
- **Purpose**: Compare enrichment across multiple conditions

## Best Practices

### Before Enrichment Analysis:
1. **Quality DEG results**: Ensure robust differential expression
2. **Gene symbol mapping**: Use consistent gene symbols
3. **Background definition**: Use appropriate background gene set
4. **Multiple testing**: Apply FDR correction

### Parameter Selection:
1. **Gene sets**: Choose relevant to organism and study
   - Human studies: KEGG, Reactome, GO
   - Disease studies: Disease-specific databases
   - Signaling studies: Pathway databases
2. **P-value cutoff**: Balance discovery vs. false positives
   - `0.05`: Standard threshold
   - `0.01`: More stringent
   - `0.10`: More sensitive (exploratory)
3. **Minimum genes**: At least 3-5 genes per set recommended

### Interpretation:
1. **Consider biological context**: Known pathways vs. novel findings
2. **Check consistency**: Similar pathways across comparisons
3. **Validate findings**: Independent methods if possible
4. **Integrate with literature**: Compare with published studies

## Limitations

### 1. **Gene Set Coverage**
- Not all genes are annotated in databases
- Pathway definitions may be incomplete
- Organism-specific databases vary in quality

### 2. **Statistical Power**
- Small DEG lists reduce power
- Large pathways may show weak enrichment
- Multiple testing reduces significance

### 3. **Biological Interpretation**
- Enrichment ≠ causality
- Pathways may be indirectly affected
- Consider upstream regulators and downstream effects

### 4. **Technical Considerations**
- Gene symbol mapping issues
- Database version differences
- Background gene set definition

## Advanced Applications

### 1. **Gene Set Enrichment Analysis (GSEA)**
- Considers all genes, not just significant ones
- Uses ranked gene list (e.g., by fold change)
- Identifies subtle coordinated changes

### 2. **Network Enrichment**
- Protein-protein interaction networks
- Regulatory networks (TF-target, miRNA-target)
- Metabolic networks

### 3. **Multi-omics Integration**
- Integrate proteomics with transcriptomics
- Cross-validate pathway findings
- Identify post-transcriptional regulation

### 4. **Temporal Analysis**
- Time-course enrichment
- Dynamic pathway activation
- Sequential pathway engagement

## Installation Requirements

```bash
# Required package
pip install gseapy

# Optional for better performance
pip install matplotlib seaborn pandas numpy scipy
```

## References

1. Subramanian, A. (2005). "Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles." Proceedings of the National Academy of Sciences.
2. Kuleshov, M. V. (2016). "Enrichr: a comprehensive gene set enrichment analysis web server 2016 update." Nucleic Acids Research.
3. Kanehisa, M. (2000). "KEGG: Kyoto Encyclopedia of Genes and Genomes." Nucleic Acids Research.
4. Ashburner, M. (2000). "Gene ontology: tool for the unification of biology." Nature Genetics.
5. Fabregat, A. (2018). "The Reactome pathway knowledgebase." Nucleic Acids Research.