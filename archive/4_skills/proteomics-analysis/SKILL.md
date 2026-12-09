---
name: proteomics-analysis
description: Analyze proteomics data from search results files. Use when the user needs to perform statistical analysis, visualization, normalization, or dimensionality reduction on proteomics search results. This skill handles zero-filling, log2 transformation, correlation analysis, differential expression, statistical tests, pathway enrichment, and provides comprehensive analysis tools for proteomics data interpretation.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*_imputed.csv"
  - "*_log2.csv"
  - "correlation_matrix.csv"
  - "deg_results.csv"
  - "statistical_test_results.csv"
  - "pathway_enrichment_results.csv"
  - "*.png"
  - "*.json"
parameters:
  - name: analysis_type
    type: enum
    values: ["zero_filling", "log2_transform", "correlation", "deg", "statistical_test", "pathway_enrichment"]
    description: Type of analysis to perform
    default: "deg"
  - name: input_file
    type: string
    description: Input data file (CSV, TSV, Excel)
  - name: output_dir
    type: string
    description: Output directory for results
---

# Proteomics Data Analysis

Comprehensive analysis toolkit for proteomics data from search engine results. This skill provides a complete pipeline from data preprocessing to biological interpretation.

## Available Analysis Tools

### 1. Zero-Filling (Imputation)
Fill missing values with half of each sample's minimum value.

**Script**: `scripts/zero_filling.py`
**Reference**: `references/zero_filling.md`

```bash
python scripts/zero_filling.py --input search_results.csv --output imputed_data.csv
```

### 2. Log2 Transformation
Apply log2 transformation to normalize intensity distributions.

**Script**: `scripts/log2_transform.py`
**Reference**: `references/log2_transform.md`

```bash
python scripts/log2_transform.py --input imputed_data.csv --output log2_data.csv
```

### 3. Correlation Analysis
Calculate sample correlations and create quality control visualizations.

**Script**: `scripts/correlation_analysis.py`
**Reference**: `references/correlation_analysis.md`

```bash
python scripts/correlation_analysis.py --input log2_data.csv --output_dir correlation_results --create_heatmap
```

### 4. Differential Expression (DEG) Analysis
Identify differentially expressed proteins between two groups.

**Script**: `scripts/deg_analysis.py`
**Reference**: `references/deg_analysis.md`

```bash
python scripts/deg_analysis.py --input log2_data.csv --output_dir deg_results \
  --group1_samples Control1 Control2 Control3 \
  --group2_samples Treatment1 Treatment2 Treatment3 \
  --create_volcano
```

### 5. Comprehensive Statistical Testing
Automatic test selection (t-test, ANOVA, non-parametric) with assumption checking.

**Script**: `scripts/statistical_testing.py`
**Reference**: `references/statistical_testing.md`

```bash
python scripts/statistical_testing.py --input log2_data.csv --output_dir stats_results \
  --group_dict '{"WT": ["WT1", "WT2"], "KO": ["KO1", "KO2"], "Mut": ["Mut1", "Mut2"]}'
```

### 6. Pathway Enrichment Analysis
Identify enriched biological pathways from DEG results.

**Script**: `scripts/pathway_enrichment.py`
**Reference**: `references/pathway_enrichment.md`

```bash
python scripts/pathway_enrichment.py --deg_results deg_results/deg_results.csv \
  --output_dir pathway_results --create_dot_plot
```

## Complete Analysis Pipeline

### Typical Workflow:

```bash
# 1. Preprocessing
python scripts/zero_filling.py --input raw_data.csv --output imputed.csv
python scripts/log2_transform.py --input imputed.csv --output log2_data.csv

# 2. Quality Control
python scripts/correlation_analysis.py --input log2_data.csv --output_dir qc --create_heatmap

# 3. Differential Expression
python scripts/deg_analysis.py --input log2_data.csv --output_dir deg_results \
  --group1_samples Control1 Control2 --group2_samples Treatment1 Treatment2 \
  --create_volcano

# 4. Biological Interpretation
python scripts/pathway_enrichment.py --deg_results deg_results/deg_results.csv \
  --output_dir pathway_results --create_dot_plot
```

## Input Data Format

### Required Columns:
- **Identifier columns**: `Protein`, `Gene` (customizable)
- **Sample columns**: Any number of sample intensity columns

### Example Input:
```
Protein, Gene, Control1, Control2, Control3, Treatment1, Treatment2, Treatment3
P12345, TP53, 10.5, 11.2, 10.8, 25.1, 24.8, 26.3
P67890, MYC, 15.3, 14.9, 15.7, 8.2, 7.9, 8.5
```

### Supported File Formats:
- CSV (`.csv`)
- TSV/Tab-delimited (`.tsv`, `.txt`)
- Excel (`.xlsx`, `.xls`)

## Output Files

### Common Outputs:
1. **Processed data**: Imputed, log2-transformed files
2. **Statistical results**: DEG, test results with p-values
3. **Visualizations**: Volcano plots, heatmaps, dot plots
4. **Summary files**: JSON summaries, statistics
5. **Pathway results**: Enriched pathways with statistics

### File Naming Convention:
- `*_imputed.csv` - Zero-filled data
- `*_log2.csv` - Log2-transformed data
- `correlation_matrix.csv` - Sample correlations
- `deg_results.csv` - Differential expression results
- `statistical_test_results.csv` - Comprehensive test results
- `pathway_enrichment_results.csv` - Enriched pathways
- `*.png` - Visualization plots
- `*.json` - Summary statistics

## Data Requirements

### Minimum Requirements:
- At least 2 samples per group for statistical testing
- Protein and Gene identifier columns
- Numeric intensity values in sample columns
- Consistent sample naming across analyses

### Quality Considerations:
- **Missing values**: Handle with zero-filling or filtering
- **Normalization**: Consider additional normalization if needed
- **Batch effects**: Account for in experimental design
- **Replicates**: Minimum 3 per group recommended

## Parameter Reference

### Common Parameters Across Scripts:

| Parameter | Description | Common Values |
|-----------|-------------|---------------|
| `--input` | Input file path | Required |
| `--output` / `--output_dir` | Output location | Required |
| `--id_columns` | Identifier columns | `['Protein', 'Gene']` |
| `--padj_threshold` | Adjusted p-value cutoff | `0.05` |

### Script-Specific Parameters:

#### DEG Analysis:
- `--group1_samples`, `--group2_samples`: Sample columns for each group
- `--fc_threshold`: Log2 fold change threshold (default: `1.0`)
- `--create_volcano`, `--create_ma_plot`: Visualization flags

#### Statistical Testing:
- `--group_dict`: JSON dictionary of group assignments
- `--correction_method`: Multiple testing correction (`fdr_bh`, `bonferroni`, etc.)
- `--calculate_group_stats`: Generate descriptive statistics

#### Pathway Enrichment:
- `--gene_sets`: Enrichr libraries (`KEGG_2021_Human`, `GO_Biological_Process_2021`, etc.)
- `--organism`: Organism (`human`, `mouse`, `yeast`)
- `--top_n_pathways`: Number of top pathways for plots

## Visualization Gallery

### Available Plots:
1. **Volcano Plot**: Significance vs. fold change (DEG analysis)
2. **MA Plot**: Fold change vs. mean expression (DEG analysis)
3. **Correlation Heatmap**: Sample similarity matrix
4. **Correlation Clustermap**: Hierarchical clustering of samples
5. **Enrichment Dot Plot**: Pathway enrichment results
6. **Enrichment Heatmap**: Pathway enrichment across comparisons

### Plot Customization:
- Figure sizes adjustable in scripts
- Color schemes optimized for publication
- High-resolution output (300 DPI)
- Transparent backgrounds available

## Best Practices

### 1. Preprocessing Order:
1. Quality filtering (remove proteins with many missing values)
2. Zero-filling (impute missing values)
3. Log2 transformation (normalize distribution)
4. Additional normalization if needed (median, quantile)

### 2. Statistical Analysis:
- Use DEG analysis for simple 2-group comparisons
- Use comprehensive testing for 3+ groups or complex designs
- Always apply multiple testing correction
- Consider both statistical and biological significance

### 3. Interpretation:
- Validate findings with independent methods if possible
- Consider biological context and literature
- Check for consistency across replicates
- Use pathway enrichment for biological interpretation

### 4. Reporting:
- Document all parameters used
- Include quality control metrics
- Report both raw and adjusted p-values
- Provide effect sizes (fold changes)

## Troubleshooting

### Common Issues:

#### 1. Missing Values Error:
```
Error: Data contains X missing values
```
**Solution**: Run zero-filling first or filter proteins with many missing values.

#### 2. Gene Symbols Not Found:
```
Warning: Some ID columns not found
```
**Solution**: Check column names or use `--id_columns` to specify correct columns.

#### 3. Small Sample Size:
```
Warning: Only X significant genes
```
**Solution**: Consider less stringent thresholds or validate with additional replicates.

#### 4. Memory Issues:
```
Error: Memory allocation failed
```
**Solution**: Process data in chunks or use subset of proteins.

### Error Messages:
- **File not found**: Check file path and permissions
- **Invalid format**: Ensure correct file format (CSV, TSV, Excel)
- **Missing columns**: Verify required columns exist
- **Numerical errors**: Check for non-numeric values in sample columns

## Dependencies

### Required Packages:
- `pandas` (data manipulation)
- `numpy` (numerical operations)
- `scipy` (statistical tests)
- `statsmodels` (multiple testing correction)
- `matplotlib` (visualization)
- `seaborn` (advanced visualization)

### Optional Packages:
- `gseapy` (pathway enrichment) - required for pathway analysis
- `openpyxl` or `xlrd` (Excel file support)

### Installation:
```bash
# Core dependencies
pip install pandas numpy scipy statsmodels matplotlib seaborn

# For pathway enrichment
pip install gseapy

# For Excel support
pip install openpyxl xlrd
```

## Examples

### Example 1: Complete Analysis Pipeline
```bash
# Preprocess
python scripts/zero_filling.py --input proteomics_data.csv --output imputed.csv
python scripts/log2_transform.py --input imputed.csv --output normalized.csv

# Quality control
python scripts/correlation_analysis.py --input normalized.csv --output_dir qc --create_heatmap

# Differential expression
python scripts/deg_analysis.py --input normalized.csv --output_dir deg \
  --group1_samples Ctrl1 Ctrl2 Ctrl3 --group2_samples Treat1 Treat2 Treat3 \
  --create_volcano --fc_threshold 0.585

# Pathway analysis
python scripts/pathway_enrichment.py --deg_results deg/deg_results.csv \
  --output_dir pathways --gene_sets "KEGG_2021_Human,GO_Biological_Process_2021" \
  --create_dot_plot
```

### Example 2: Multi-group Analysis
```bash
# Statistical testing for 3 groups
python scripts/statistical_testing.py --input normalized.csv --output_dir stats \
  --group_dict '{"WT": ["WT1", "WT2", "WT3"], "KO": ["KO1", "KO2", "KO3"], "OE": ["OE1", "OE2", "OE3"]}' \
  --calculate_group_stats
```

### Example 3: Custom Analysis
```bash
# Just correlation analysis
python scripts/correlation_analysis.py --input data.csv --output_dir corr \
  --correlation_method spearman --create_clustermap --heatmap_annot

# Just log2 transformation with custom parameters
python scripts/log2_transform.py --input data.csv --output log2_data.csv \
  --id_columns Protein Accession --add_small_value 0.5
```

## Notes

- All scripts maintain original identifier columns
- Output files are designed for easy integration with other tools
- Visualizations are publication-ready
- Parameters are documented in individual script help (`--help`)
- Reference files provide detailed methodology explanations

## Support

For issues or questions:
1. Check script help: `python script_name.py --help`
2. Consult reference documentation in `references/` directory
3. Verify input data format matches requirements
4. Ensure all dependencies are installed

## Version Information

- **Current version**: 1.0.0
- **Last updated**: 2026-03-08
- **Compatibility**: Python 3.6+, standard proteomics data formats

## Citation

If using this analysis pipeline in publications, please cite:
- Individual statistical methods as appropriate
- Reference the specific tools and libraries used
- Acknowledge the analysis workflow methodology