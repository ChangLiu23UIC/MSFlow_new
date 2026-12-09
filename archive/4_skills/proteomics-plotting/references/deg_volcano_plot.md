# DEG Volcano Plot Reference

## Overview

This tool creates publication-quality volcano plots for visualizing differential expression analysis results. Volcano plots display statistical significance (-log10 p-value) versus fold change (log2FC), highlighting significantly up- and down-regulated proteins with scientific journal-level styling.

## Algorithm

### Function: `plot_volcano()`

```python
def plot_volcano(deg_df, fc_threshold=1.0, padj_threshold=0.05,
                output_file='volcano_plot.png',
                title='Differential Expression Volcano Plot',
                color_palette='Set2',
                figsize=(10, 8),
                highlight_top_n=10):
```

### Steps:
1. **Data Preparation**: Load DEG results, calculate -log10(p-value)
2. **Significance Classification**: Identify significant proteins based on thresholds
3. **Color Coding**: Assign colors to up/down/not significant proteins
4. **Plot Creation**: Generate scatter plot with scientific styling
5. **Threshold Lines**: Add fold change and significance cutoff lines
6. **Labeling**: Annotate top significant proteins
7. **Legend**: Add explanatory legend

## Statistical Foundations

### Fold Change Calculation:
\[
\text{log2FC} = \log_2\left(\frac{\text{Mean Treatment} + \epsilon}{\text{Mean Control} + \epsilon}\right)
\]

Where \(\epsilon\) is a small pseudocount to avoid division by zero.

### Significance Transformation:
\[
\text{-log10(p-value)} = -\log_{10}(p)
\]

### Significance Criteria:
1. **Up-regulated**: \(\text{log2FC} > \text{fc_threshold}\) AND \(\text{p-value} < \text{padj_threshold}\)
2. **Down-regulated**: \(\text{log2FC} < -\text{fc_threshold}\) AND \(\text{p-value} < \text{padj_threshold}\)
3. **Not significant**: All other proteins

## Volcano Plot Design Principles

### 1. Color Scheme
- **Up-regulated**: Red/orange shades
- **Down-regulated**: Blue/cyan shades
- **Not significant**: Light gray
- **Highlighted**: Distinct colors with labels

### 2. Threshold Visualization
- **Vertical lines**: ± fold change thresholds
- **Horizontal line**: Significance threshold
- **Shaded regions**: Significance quadrants
- **Text annotations**: Threshold values

### 3. Point Styling
- **Size scaling**: By significance or fold change
- **Transparency**: Alpha blending for dense regions
- **Edge colors**: Black outlines for highlighted points
- **Marker shapes**: Optional differentiation

## Scientific Visualization Standards

### Publication-Quality Features:
- **Clear thresholds**: Visible cutoff lines
- **Color coding**: Intuitive up/down regulation
- **Labeling**: Top significant proteins annotated
- **Legend**: Comprehensive explanation
- **Axis labels**: Proper scientific notation

### Default Parameters:
- **Figure size**: 10×8 inches
- **Color palette**: Set2 (colorblind-friendly)
- **FC threshold**: 1.0 (2-fold change)
- **P-value threshold**: 0.05
- **Top N labels**: 10 most significant proteins

## Usage Example

### Input DEG Results Format:
```
Protein    Gene    log2FC   pvalue   padj     significant direction
P12345     TP53    2.5      0.001    0.005    True        Up
P67890     MYC     1.8      0.005    0.025    True        Up
P13579     CDKN1A  -1.2     0.010    0.045    True        Down
```

### Command:
```bash
python scripts/volcano_plot.py --input deg_results.csv --output volcano_plot.png
```

### Output Features:
1. **Scatter points**: Color-coded by significance
2. **Threshold lines**: Fold change and significance cutoffs
3. **Labels**: Top significant protein names
4. **Legend**: Color/significance explanation
5. **Statistics**: Counts of significant proteins

## Biological Interpretation

### Quadrant Analysis:
1. **Top-right**: Significantly up-regulated
   - Potential biomarkers
   - Activated pathways
   - Treatment responders

2. **Top-left**: Significantly down-regulated
   - Suppressed functions
   - Inhibited pathways
   - Treatment targets

3. **Bottom-center**: Not significant
   - Stable proteins
   - Housekeeping functions
   - Technical variation

### Fold Change Interpretation:
- **|log2FC| > 2**: Strong effect (4-fold change)
- **1 < |log2FC| ≤ 2**: Moderate effect (2-4 fold)
- **0.5 < |log2FC| ≤ 1**: Weak effect (1.4-2 fold)
- **|log2FC| ≤ 0.5**: Minimal biological effect

## Command Line Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--fc_threshold` | Log2 fold change cutoff | `1.0` |
| `--padj_threshold` | Adjusted p-value cutoff | `0.05` |
| `--color_palette` | Color scheme for groups | `Set2` |
| `--highlight_top_n` | Number of top proteins to label | `10` |
| `--point_size` | Base point size | `30` |
| `--point_alpha` | Point transparency | `0.7` |
| `--label_fontsize` | Label font size | `9` |

## Quality Control Applications

### 1. DEG Validation:
- Verify expected numbers of significant proteins
- Check distribution of fold changes
- Identify potential batch effects

### 2. Threshold Optimization:
- Evaluate different significance cutoffs
- Assess fold change stringency
- Balance discovery vs false positives

### 3. Biological Consistency:
- Check known markers appear as expected
- Verify direction of changes matches hypothesis
- Identify contradictory findings

## Best Practices

### 1. Data Preparation:
- **Multiple testing**: Use adjusted p-values (FDR)
- **Imputation**: Handle missing values appropriately
- **Normalization**: Ensure comparable intensity scales
- **Filtering**: Remove low-confidence identifications

### 2. Plot Customization:
- **Thresholds**: Set based on biological relevance
- **Colors**: Use colorblind-friendly palettes
- **Labels**: Avoid overcrowding with too many annotations
- **Size**: Adjust for number of data points

### 3. Interpretation:
- **Context**: Consider experimental design
- **Magnitude**: Both statistical and biological significance
- **Patterns**: Look for coordinated changes
- **Validation**: Cross-check with other evidence

## Statistical Considerations

### 1. Multiple Testing:
- **FDR control**: Benjamini-Hochberg recommended
- **Stringency**: Adjust thresholds for study goals
- **Exploratory vs confirmatory**: Different error rate controls

### 2. Effect Size:
- **Fold change**: Biological relevance threshold
- **Combined metrics**: Consider both p-value and FC
- **Ranking**: Sort by statistical significance or effect size

### 3. Distribution Checks:
- **P-value distribution**: Should be uniform under null
- **Fold change symmetry**: Check for technical biases
- **Volcano shape**: Characteristic "volcano" expected

## Advanced Applications

### 1. Multi-group Comparisons:
- Overlay multiple comparisons
- Use different colors for each contrast
- Compare effect sizes across conditions

### 2. Time Course Analysis:
- Animate volcano plots over time
- Track significance dynamics
- Identify early vs late responders

### 3. Integration with Other Data:
- Color points by additional annotations
- Size points by protein abundance
- Shape points by functional categories

## References

1. Cui, X., & Churchill, G. A. (2003). "Statistical tests for differential expression in cDNA microarray experiments." Genome Biology.
2. Storey, J. D., & Tibshirani, R. (2003). "Statistical significance for genomewide studies." PNAS.
3. Li, W. (2012). "Volcano plots in analyzing differential expressions with mRNA microarrays." Journal of Bioinformatics and Computational Biology.
4. Ritchie, M. E., et al. (2015). "limma powers differential expression analyses for RNA-sequencing and microarray studies." Nucleic Acids Research.

## Installation Requirements

```bash
# Core dependencies
pip install pandas matplotlib seaborn numpy

# For statistical calculations
pip install scipy statsmodels
```

## Version Information

- **Current version**: 1.0.0
- **Last updated**: 2026-03-08
- **Compatibility**: Python 3.6+, standard DEG results formats