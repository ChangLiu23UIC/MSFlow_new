# Correlation Analysis Reference

## Overview

Correlation analysis measures the linear relationship between samples in proteomics data. It is essential for quality control, identifying batch effects, and understanding sample relationships.

## Algorithm

### Function: `calculate_sample_correlation()`

```python
def calculate_sample_correlation(df, id_columns=['Protein', 'Gene'], method='pearson'):
    sample_cols = df.columns.drop(id_columns)
    corr_matrix = df[sample_cols].corr(method=method)
    return corr_matrix
```

### Steps:
1. **Identify sample columns**: All columns except ID columns (Protein, Gene)
2. **Calculate correlation matrix**: Use pandas `.corr()` method
3. **Return matrix**: N×N matrix where N = number of samples

## Correlation Methods

### 1. Pearson Correlation (Default)
- Measures linear relationship between variables
- Range: -1 (perfect negative) to +1 (perfect positive)
- Assumes normally distributed data
- Sensitive to outliers

**Formula:**
\[
r = \frac{\sum (x_i - \bar{x})(y_i - \bar{y})}{\sqrt{\sum (x_i - \bar{x})^2 \sum (y_i - \bar{y})^2}}
\]

### 2. Spearman Correlation
- Measures monotonic relationship (linear or non-linear)
- Based on rank order of values
- Less sensitive to outliers
- No assumption of normality

### 3. Kendall Correlation
- Measures ordinal association
- Based on concordant/discordant pairs
- Good for small sample sizes
- Computationally intensive for large datasets

## Interpretation

### Correlation Values:
- **1.0**: Perfect positive correlation
- **0.8-0.99**: Strong positive correlation
- **0.5-0.79**: Moderate positive correlation
- **0.3-0.49**: Weak positive correlation
- **0.0-0.29**: No or negligible correlation
- **Negative values**: Inverse relationships

### In Proteomics Context:
- **High correlation (>0.8)**: Technical replicates, same condition
- **Moderate correlation (0.5-0.8)**: Biological replicates, similar conditions
- **Low correlation (<0.5)**: Different conditions, poor quality samples
- **Negative correlation**: Inverse expression patterns

## Usage Example

### Input Data:
```
Protein    Gene    Sample1    Sample2    Sample3    Sample4
P12345     GENE1   10.5       11.2       8.7        20.1
P67890     GENE2   5.1        5.3        4.8        9.9
```

### Correlation Matrix:
```
          Sample1   Sample2   Sample3   Sample4
Sample1   1.000     0.985     0.923     0.876
Sample2   0.985     1.000     0.912     0.862
Sample3   0.923     0.912     1.000     0.945
Sample4   0.876     0.862     0.945     1.000
```

### Interpretation:
- Samples 1-3 are highly correlated (same condition)
- Sample 4 shows moderate correlation (different condition)

## Command Line Usage

```bash
# Basic correlation analysis
python scripts/correlation_analysis.py --input data.csv --output_dir correlation_results

# Spearman correlation
python scripts/correlation_analysis.py --input data.csv --output_dir results --correlation_method spearman

# With heatmaps
python scripts/correlation_analysis.py --input data.csv --output_dir results --create_heatmap --create_clustermap

# Custom ID columns
python scripts/correlation_analysis.py --input data.tsv --output_dir results --id_columns Protein Accession
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input file path (CSV, TSV, Excel) | Required |
| `--output_dir` | Output directory for results | Required |
| `--id_columns` | Identifier column names | `['Protein', 'Gene']` |
| `--correlation_method` | Correlation method | `pearson` |
| `--create_heatmap` | Create correlation heatmap | `False` |
| `--create_clustermap` | Create clustered heatmap | `False` |
| `--heatmap_annot` | Annotate heatmap with values | `False` |

## Output Files

### Generated Files:
1. **`correlation_matrix.csv`**: N×N correlation matrix
2. **`correlation_statistics.txt`**: Summary statistics
3. **`correlation_heatmap.png`**: Heatmap visualization (if requested)
4. **`correlation_clustermap.png`**: Clustered heatmap (if requested)
5. **`correlation_distribution.png`**: Distribution of correlation values

### Statistics Include:
- Number of samples and correlations
- Mean, median, standard deviation
- Minimum, maximum, quartiles

## Quality Control Applications

### 1. **Technical Replicates**
- Should show high correlation (>0.9)
- Low correlation indicates technical issues

### 2. **Biological Replicates**
- Moderate to high correlation expected
- Depends on biological variability

### 3. **Batch Effects**
- Samples processed together may cluster
- Can identify unwanted technical variation

### 4. **Outlier Detection**
- Samples with consistently low correlation
- May indicate poor quality or mislabeling

## Best Practices

### Before Correlation Analysis:
1. **Normalize data**: Apply appropriate normalization
2. **Handle missing values**: Impute or filter
3. **Log transform**: For intensity data (if not already done)
4. **Filter low-quality proteins**: Remove proteins with many missing values

### Interpreting Results:
1. **Check expected patterns**: Replicates should correlate highly
2. **Look for clusters**: Samples from same condition should group
3. **Identify outliers**: Samples with unusually low correlations
4. **Consider biological meaning**: Expected vs. observed correlations

### Visualization:
1. **Heatmaps**: Show all pairwise correlations
2. **Clustermaps**: Hierarchical clustering of samples
3. **Distribution plots**: Overall correlation pattern
4. **PCA plots**: Alternative visualization (not in this script)

## Common Patterns

### Good Quality Data:
- Technical replicates: r > 0.95
- Biological replicates: r > 0.8
- Clear clustering by experimental condition
- No obvious outliers

### Problematic Data:
- Low correlation between replicates (<0.7)
- No clear clustering pattern
- Isolated outliers
- Batch effects visible as separate clusters

## Limitations

### 1. **Linear Assumption**
- Pearson assumes linear relationships
- Non-linear relationships may be missed
- Use Spearman for monotonic non-linear relationships

### 2. **Sensitivity to Outliers**
- Pearson correlation sensitive to extreme values
- Consider robust alternatives if outliers present

### 3. **Missing Data**
- Pairwise deletion may bias results
- Consider imputation before correlation

### 4. **Sample Size**
- Small sample sizes give unreliable estimates
- At least 5-10 samples recommended for stable correlations

## Advanced Applications

### 1. **Time Series Analysis**
- Correlation over time points
- Identify coordinated expression changes

### 2. **Network Analysis**
- Protein-protein correlation networks
- Identify functional modules

### 3. **Multi-omics Integration**
- Correlate proteomics with transcriptomics
- Identify post-transcriptional regulation

### 4. **Clinical Correlation**
- Correlate protein expression with clinical outcomes
- Biomarker discovery

## References

1. Pearson, K. (1895). "Notes on regression and inheritance in the case of two parents." Proceedings of the Royal Society of London.
2. Spearman, C. (1904). "The proof and measurement of association between two things." American Journal of Psychology.
3. Kendall, M. G. (1938). "A new measure of rank correlation." Biometrika.
4. Altman, N. S. (1992). "An introduction to kernel and nearest-neighbor nonparametric regression." The American Statistician.
5. Krijthe, J. H. (2015). "Rtsne: T-Distributed Stochastic Neighbor Embedding using Barnes-Hut Implementation." R package.