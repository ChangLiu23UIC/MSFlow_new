# Correlation Heatmap Reference

## Overview

This tool creates publication-quality correlation heatmaps to visualize relationships between samples in proteomics experiments. The heatmap displays pairwise correlation coefficients with hierarchical clustering and scientific journal-level styling.

## Algorithm

### Function: `plot_correlation_heatmap()`

```python
def plot_correlation_heatmap(df, id_columns=['Protein', 'Gene'],
                            method='pearson',
                            output_file='correlation_heatmap.png',
                            title='Sample Correlation Heatmap',
                            color_palette='coolwarm',
                            figsize=(10, 8),
                            cluster_samples=True,
                            annotate_values=True):
```

### Steps:
1. **Data Preparation**: Extract sample columns, handle missing values
2. **Correlation Calculation**: Compute pairwise correlation matrix
3. **Clustering**: Apply hierarchical clustering (if requested)
4. **Heatmap Creation**: Generate color-coded heatmap with scientific styling
5. **Annotation**: Add correlation values (if requested)
6. **Dendrogram**: Display clustering tree (if clustering enabled)

## Correlation Methods

### 1. Pearson Correlation
- **Formula**:
\[
r = \frac{\sum (x_i - \bar{x})(y_i - \bar{y})}{\sqrt{\sum (x_i - \bar{x})^2 \sum (y_i - \bar{y})^2}}
\]
- **Assumptions**: Linear relationship, normally distributed data
- **Range**: -1 to +1
- **Interpretation**: Measures linear relationship strength

### 2. Spearman Correlation
- **Principle**: Rank-based correlation
- **Formula**: Pearson correlation on rank-transformed data
- **Assumptions**: Monotonic relationship (not necessarily linear)
- **Robustness**: Less sensitive to outliers

### 3. Kendall Correlation
- **Principle**: Concordance/discordance of pairs
- **Formula**:
\[
\tau = \frac{C - D}{\sqrt{(C + D + T_x)(C + D + T_y)}}
\]
- **Assumptions**: Ordinal data, small sample sizes
- **Interpretation**: Probability of concordance minus discordance

## Heatmap Design Principles

### 1. Color Mapping
- **Default palette**: `coolwarm` (diverging, center at 0)
- **Color range**: -1 (blue) to +1 (red) with white at 0
- **Perceptual uniformity**: Ensures equal visual steps
- **Colorblind-friendly**: Tested for common color vision deficiencies

### 2. Hierarchical Clustering
- **Distance metric**: Euclidean distance on correlation values
- **Linkage method**: Average linkage (UPGMA)
- **Dendrogram**: Shows sample relationships
- **Optimal leaf ordering**: Minimizes crossing distances

### 3. Annotation and Labels
- **Correlation values**: Displayed in cells (optional)
- **Formatting**: 2 decimal places, color contrast
- **Sample labels**: Rotated for readability
- **Colorbar**: Shows correlation scale

## Scientific Visualization Standards

### Publication-Quality Features:
- **Color scheme**: Diverging palette with clear midpoint
- **Clustering**: Hierarchical with dendrogram
- **Annotation**: Values with appropriate contrast
- **Layout**: Balanced figure dimensions
- **Typography**: Consistent font sizes and styles

### Default Parameters:
- **Figure size**: 10×8 inches
- **Color palette**: Coolwarm (blue-white-red)
- **Clustering**: Enabled with average linkage
- **Annotation**: Values displayed
- **Dendrogram**: Displayed on both axes

## Usage Example

### Input Data Format:
```
Protein    Gene    Sample1   Sample2   Sample3   Sample4
P12345     TP53    10.5      11.2      25.1      12.3
P67890     MYC     15.7      14.9      8.2       7.9
P13579     CDKN1A  5.2       7.8       12.1      9.1
```

### Command:
```bash
python scripts/correlation_heatmap.py --input proteomics_data.csv --output correlation_plot.png
```

### Output Features:
1. **Heatmap cells**: Color-coded correlation values
2. **Dendrograms**: Hierarchical clustering trees
3. **Colorbar**: Correlation value scale
4. **Annotations**: Numerical values in cells
5. **Sample labels**: Clear identification

## Quality Control Applications

### 1. Sample Similarity Assessment:
- Identify technical replicates with high correlation
- Detect outlier samples with low correlation
- Assess batch effects across experimental groups

### 2. Experimental Design Validation:
- Verify expected relationships between conditions
- Check consistency within treatment groups
- Identify unexpected sample groupings

### 3. Method Optimization:
- Compare correlation patterns across protocols
- Evaluate instrument performance consistency
- Assess sample preparation reproducibility

## Statistical Interpretation

### Correlation Coefficient Guidelines:
- **|r| > 0.9**: Very strong relationship
- **0.7 < |r| ≤ 0.9**: Strong relationship
- **0.5 < |r| ≤ 0.7**: Moderate relationship
- **0.3 < |r| ≤ 0.5**: Weak relationship
- **|r| ≤ 0.3**: Very weak or no relationship

### Clustering Interpretation:
- **Tight clusters**: Highly similar samples
- **Long branches**: Dissimilar samples
- **Mixed clusters**: Unexpected relationships
- **Outlier position**: Isolated from main groups

## Command Line Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--method` | Correlation method (pearson, spearman, kendall) | `pearson` |
| `--color_palette` | Heatmap color palette | `coolwarm` |
| `--cluster_samples` | Apply hierarchical clustering | `True` |
| `--annotate_values` | Display correlation values in cells | `True` |
| `--dendrogram_ratio` | Space allocated to dendrogram | `0.2` |
| `--linewidths` | Width of lines between cells | `0.5` |

## Best Practices

### 1. Data Preparation:
- **Imputation**: Handle missing values appropriately
- **Normalization**: Apply consistent normalization
- **Filtering**: Remove low-quality proteins if needed
- **Log transformation**: Consider for intensity data

### 2. Parameter Selection:
- **Correlation method**: Choose based on data distribution
- **Color palette**: Use diverging for correlation matrices
- **Clustering**: Enable for pattern discovery
- **Annotation**: Disable for large sample sets (>20)

### 3. Interpretation:
- **Context**: Consider experimental design
- **Expectations**: Compare to known relationships
- **Outliers**: Investigate technical issues
- **Patterns**: Look for systematic effects

## Limitations

### 1. Correlation vs Causation:
- Correlation does not imply causation
- Shared technical factors can inflate correlation
- Biological interpretation requires additional evidence

### 2. Sample Size Effects:
- Small sample sizes reduce reliability
- Correlation estimates have wide confidence intervals
- Clustering may be unstable with few samples

### 3. Missing Data Impact:
- Pairwise deletion can bias correlations
- Imputation methods affect correlation structure
- Sparse data may produce unreliable estimates

## Advanced Applications

### 1. Time Series Correlation:
- Track correlation changes over time
- Identify dynamic relationships
- Monitor experimental progression

### 2. Multi-omics Integration:
- Correlate proteomics with transcriptomics
- Compare correlation patterns across data types
- Identify conserved relationships

### 3. Network Analysis:
- Use correlation as edge weights
- Construct protein co-expression networks
- Identify functional modules

## References

1. Eisen, M. B., et al. (1998). "Cluster analysis and display of genome-wide expression patterns." PNAS.
2. Wilkinson, L., & Friendly, M. (2009). "The History of the Cluster Heat Map." The American Statistician.
3. Seabold, S., & Perktold, J. (2010). "Statsmodels: Econometric and statistical modeling with Python." Proceedings of the 9th Python in Science Conference.
4. Waskom, M. L. (2021). "Seaborn: statistical data visualization." Journal of Open Source Software.

## Installation Requirements

```bash
# Core dependencies
pip install pandas matplotlib seaborn numpy scipy

# For hierarchical clustering
pip install scikit-learn
```

## Version Information

- **Current version**: 1.0.0
- **Last updated**: 2026-03-08
- **Compatibility**: Python 3.6+, standard proteomics data formats