# DEG Heatmap Reference

## Overview

This tool creates publication-quality heatmaps for visualizing differential expression patterns across samples and proteins. The heatmap displays expression values of significant differentially expressed proteins with hierarchical clustering, scientific journal-level styling, and proper normalization for intuitive interpretation.

## Algorithm

### Function: `plot_deg_heatmap()`

```python
def plot_deg_heatmap(deg_df, expression_df, fc_threshold=1.0, padj_threshold=0.05,
                    output_file='deg_heatmap.png',
                    title='Differential Expression Heatmap',
                    color_palette='RdBu_r',
                    figsize=(12, 10),
                    cluster_both=True,
                    z_score=0,
                    top_n=50):
```

### Steps:
1. **DEG Filtering**: Identify significant proteins based on thresholds
2. **Expression Extraction**: Get expression values for significant proteins
3. **Normalization**: Apply z-score or other normalization (optional)
4. **Clustering**: Hierarchical clustering of proteins and samples
5. **Heatmap Creation**: Generate color-coded heatmap with scientific styling
6. **Dendrograms**: Display clustering trees for rows and columns
7. **Annotation**: Add sample group labels and protein categories
8. **Colorbar**: Show expression value scale

## Heatmap Design Principles

### 1. Color Mapping
- **Default palette**: `RdBu_r` (diverging, red-blue)
- **Center point**: Zero (after z-score normalization)
- **Color range**: Symmetric around center
- **Perceptual uniformity**: Equal visual steps

### 2. Normalization Options
- **Z-score by row**: Standardize each protein across samples
- **Z-score by column**: Standardize each sample across proteins
- **Min-max scaling**: Scale to [0,1] range
- **Log2 fold change**: Direct visualization of differences

### 3. Clustering Strategy
- **Distance metric**: Euclidean or correlation distance
- **Linkage method**: Average linkage (UPGMA)
- **Optimal ordering**: Minimize crossing distances
- **Dendrogram display**: Show relationships clearly

## Scientific Visualization Standards

### Publication-Quality Features:
- **Color scheme**: Diverging palette with clear midpoint
- **Clustering**: Hierarchical with dendrograms
- **Annotations**: Sample groups and protein categories
- **Layout**: Balanced with proper spacing
- **Typography**: Consistent and readable

### Default Parameters:
- **Figure size**: 12×10 inches
- **Color palette**: RdBu_r (red-white-blue)
- **Clustering**: Both rows and columns
- **Z-score**: By row (protein-wise)
- **Top N proteins**: 50 most significant

## Usage Example

### Input Data Format:
#### DEG Results:
```
Protein    Gene    log2FC   padj     significant
P12345     TP53    2.5      0.005    True
P67890     MYC     1.8      0.025    True
P13579     CDKN1A  -1.2     0.045    True
```

#### Expression Data:
```
Protein    Gene    Control1 Control2 Treatment1 Treatment2
P12345     TP53    10.5     11.2     25.1       24.8
P67890     MYC     15.7     14.9     8.2        7.9
P13579     CDKN1A  5.2      7.8      12.1       11.8
```

### Command:
```bash
python scripts/deg_heatmap.py --deg_results deg.csv --expression_data expression.csv --output deg_heatmap.png
```

### Output Features:
1. **Heatmap cells**: Color-coded expression values
2. **Dendrograms**: Hierarchical clustering trees
3. **Colorbar**: Expression value scale
4. **Row labels**: Protein/gene names
5. **Column labels**: Sample names with group annotations
6. **Side annotations**: Protein categories or pathways

## Biological Interpretation

### Pattern Analysis:
1. **Co-regulated clusters**: Proteins with similar expression patterns
   - Potential functional modules
   - Coordinated regulatory programs
   - Pathway members

2. **Sample groupings**: Clusters of similar samples
   - Technical replicates should cluster
   - Treatment groups may separate
   - Batch effects visible as clusters

3. **Expression gradients**: Continuous patterns
   - Dose-response relationships
   - Time course progression
   - Severity gradients

### Color Interpretation:
- **Red**: High expression (up-regulated)
- **Blue**: Low expression (down-regulated)
- **White**: Average expression
- **Intensity**: Magnitude of deviation

## Command Line Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--fc_threshold` | Log2 fold change cutoff | `1.0` |
| `--padj_threshold` | Adjusted p-value cutoff | `0.05` |
| `--color_palette` | Heatmap color palette | `RdBu_r` |
| `--z_score` | Normalization direction (0=row, 1=col, None) | `0` |
| `--top_n` | Number of top proteins to include | `50` |
| `--cluster_both` | Cluster both rows and columns | `True` |
| `--dendrogram_ratio` | Space for dendrograms | `0.15` |
| `--linewidths` | Width of lines between cells | `0.5` |

## Quality Control Applications

### 1. DEG Validation:
- Verify expression patterns match significance
- Check consistency within treatment groups
- Identify potential false positives/negatives

### 2. Sample Quality:
- Assess technical replicate consistency
- Detect outlier samples
- Evaluate batch effects

### 3. Biological Consistency:
- Check known markers show expected patterns
- Verify treatment responses are coherent
- Identify contradictory expression

## Best Practices

### 1. Data Preparation:
- **Normalization**: Ensure comparable expression scales
- **Filtering**: Include only high-confidence identifications
- **Imputation**: Handle missing values appropriately
- **Transformation**: Log2 transform if needed

### 2. Parameter Selection:
- **Top N proteins**: Balance detail and clarity
- **Color palette**: Choose based on data characteristics
- **Clustering**: Enable for pattern discovery
- **Normalization**: Z-score by row for protein patterns

### 3. Interpretation:
- **Context**: Consider experimental design
- **Patterns**: Look for coherent clusters
- **Outliers**: Investigate unexpected groupings
- **Validation**: Cross-check with other analyses

## Statistical Considerations

### 1. Multiple Testing:
- Use adjusted p-values for significance filtering
- Consider effect size alongside significance
- Balance discovery with false positive control

### 2. Clustering Stability:
- Hierarchical clustering can be sensitive to parameters
- Consider ensemble clustering for robustness
- Validate clusters with biological knowledge

### 3. Normalization Impact:
- Z-score emphasizes pattern over magnitude
- Different normalizations highlight different aspects
- Choose normalization based on biological question

## Advanced Applications

### 1. Time Course Heatmaps:
- Display temporal expression patterns
- Identify early vs late responders
- Track dynamic regulation

### 2. Multi-group Comparisons:
- Include multiple conditions in one heatmap
- Use side annotations for condition labels
- Compare response patterns across treatments

### 3. Integration with Annotations:
- Color rows by functional categories
- Add pathway membership annotations
- Include protein complex information

### 4. Interactive Exploration:
- Zoomable heatmaps for large datasets
- Tooltips with detailed protein information
- Dynamic filtering and re-clustering

## References

1. Eisen, M. B., et al. (1998). "Cluster analysis and display of genome-wide expression patterns." PNAS.
2. Wilkinson, L., & Friendly, M. (2009). "The History of the Cluster Heat Map." The American Statistician.
3. Gu, Z., et al. (2016). "Complex heatmaps reveal patterns and correlations in multidimensional genomic data." Bioinformatics.
4. Kolde, R. (2019). "pheatmap: Pretty Heatmaps." R package version 1.0.12.

## Installation Requirements

```bash
# Core dependencies
pip install pandas matplotlib seaborn numpy scipy

# For hierarchical clustering
pip install scikit-learn

# For advanced heatmap features
pip install heatmapz
```

## Version Information

- **Current version**: 1.0.0
- **Last updated**: 2026-03-08
- **Compatibility**: Python 3.6+, standard proteomics data formats