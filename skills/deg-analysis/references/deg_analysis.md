# Differential Expression (DEG) Analysis Reference

## Overview

Differential Expression (DEG) analysis identifies proteins that show statistically significant changes in expression between two experimental conditions (e.g., control vs. treatment, disease vs. healthy).

## Algorithm

### Function: `deg_analysis()`

```python
def deg_analysis(df, group1_samples, group2_samples, fc_threshold=1.0, padj_threshold=0.05):
    # Extract expression data
    group1_expr = df[group1_samples]
    group2_expr = df[group2_samples]

    # Calculate means
    mean1 = group1_expr.mean(axis=1)
    mean2 = group2_expr.mean(axis=1)

    # Calculate log2 fold change
    pseudocount = 1e-9
    log2fc = np.log2((mean2 + pseudocount) / (mean1 + pseudocount))

    # Welch's t-test (unequal variance)
    _, p_values = stats.ttest_ind(group2_expr.values, group1_expr.values,
                                  axis=1, equal_var=False)

    # FDR correction (Benjamini-Hochberg)
    _, padj, _, _ = multipletests(np.nan_to_num(p_values, nan=1.0), method="fdr_bh")

    # Create results dataframe
    results = pd.DataFrame({
        "Protein": df["Protein"],
        "Gene": df["Gene"],
        "log2FC": log2fc,
        "pvalue": p_values,
        "padj": padj,
        "significant": (padj < padj_threshold) & (np.abs(log2fc) > fc_threshold),
        "direction": np.where(log2fc > 0, "Up", "Down"),
    })

    return results.sort_values("padj")
```

### Steps:
1. **Extract group data**: Separate expression values for each condition
2. **Calculate group means**: Average expression per protein per group
3. **Compute log2 fold change**: Ratio of means with pseudocount to avoid division by zero
4. **Statistical testing**: Welch's t-test (accounts for unequal variances)
5. **Multiple testing correction**: Benjamini-Hochberg FDR adjustment
6. **Significance calling**: Combine fold change and adjusted p-value thresholds

## Statistical Methods

### 1. Welch's t-test
- **Purpose**: Compare means between two groups
- **Advantage**: Does not assume equal variances
- **Formula**:
\[
t = \frac{\bar{X}_1 - \bar{X}_2}{\sqrt{\frac{s_1^2}{n_1} + \frac{s_2^2}{n_2}}}
\]
- **Degrees of freedom**: Approximated using Welch-Satterthwaite equation

### 2. Multiple Testing Correction
- **Problem**: Testing thousands of proteins increases false positives
- **Solution**: Benjamini-Hochberg False Discovery Rate (FDR)
- **Interpretation**: padj < 0.05 means 5% false discoveries expected

### 3. Fold Change Threshold
- **Purpose**: Filter biologically meaningful changes
- **Default**: |log2FC| > 1.0 (2-fold change)
- **Adjustment**: Can be modified based on biological context

## Interpretation

### Key Columns in Results:
- **`log2FC`**: Log2 fold change (positive = up in group2, negative = down)
- **`pvalue`**: Raw p-value from t-test
- **`padj`**: Adjusted p-value (FDR corrected)
- **`significant`**: Boolean indicating significance
- **`direction`**: "Up" or "Down" regulated

### Significance Criteria:
A protein is considered differentially expressed if:
1. **Statistical significance**: `padj < threshold` (default: 0.05)
2. **Biological relevance**: `|log2FC| > threshold` (default: 1.0)

### Fold Change Interpretation:
- **log2FC = 1.0**: 2-fold increase (2¹ = 2)
- **log2FC = 2.0**: 4-fold increase (2² = 4)
- **log2FC = -1.0**: 2-fold decrease (2⁻¹ = 0.5)
- **log2FC = -2.0**: 4-fold decrease (2⁻² = 0.25)

## Usage Example

### Input Data:
```
Protein    Gene    Control1 Control2 Control3 Treatment1 Treatment2 Treatment3
P12345     GENE1   10.5     11.2     10.8     25.1       24.8       26.3
P67890     GENE2   15.3     14.9     15.7     8.2        7.9        8.5
```

### Command:
```bash
python scripts/deg_analysis.py --input data.csv --output_dir deg_results \
  --group1_samples Control1 Control2 Control3 \
  --group2_samples Treatment1 Treatment2 Treatment3
```

### Output Results:
```
Protein    Gene    log2FC   pvalue    padj     significant direction
P12345     GENE1   1.25     0.0001    0.001    True        Up
P67890     GENE2   -0.92    0.003     0.025    True        Down
```

## Command Line Usage

```bash
# Basic DEG analysis
python scripts/deg_analysis.py --input data.csv --output_dir deg_results \
  --group1_samples Ctrl1 Ctrl2 Ctrl3 \
  --group2_samples Treat1 Treat2 Treat3

# Custom thresholds
python scripts/deg_analysis.py --input data.csv --output_dir deg_results \
  --group1_samples Control1 Control2 \
  --group2_samples Treatment1 Treatment2 \
  --fc_threshold 0.585 --padj_threshold 0.01

# With visualizations
python scripts/deg_analysis.py --input data.csv --output_dir deg_results \
  --group1_samples Ctrl1 Ctrl2 --group2_samples Treat1 Treat2 \
  --create_volcano --create_ma_plot

# Custom ID columns
python scripts/deg_analysis.py --input data.tsv --output_dir deg_results \
  --group1_samples Sample1 Sample2 --group2_samples Sample3 Sample4 \
  --id_columns Protein Accession
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input file path (CSV, TSV, Excel) | Required |
| `--output_dir` | Output directory for results | Required |
| `--group1_samples` | Column names for group 1 | Required |
| `--group2_samples` | Column names for group 2 | Required |
| `--id_columns` | Identifier column names | `['Protein', 'Gene']` |
| `--fc_threshold` | Log2 fold change threshold | `1.0` |
| `--padj_threshold` | Adjusted p-value threshold | `0.05` |
| `--create_volcano` | Create volcano plot | `False` |
| `--create_ma_plot` | Create MA plot | `False` |

## Output Files

### Generated Files:
1. **`deg_results.csv`**: Complete DEG analysis results
2. **`significant_proteins.csv`**: Only significant proteins
3. **`deg_summary.txt`**: Summary statistics
4. **`volcano_plot.png`**: Volcano plot visualization (if requested)
5. **`ma_plot.png`**: MA plot visualization (if requested)

### Results Columns:
- `Protein`, `Gene`: Identifiers
- `log2FC`: Log2 fold change (group2/group1)
- `pvalue`: Raw p-value
- `padj`: Adjusted p-value (FDR)
- `significant`: Boolean significance
- `direction`: "Up" or "Down"
- `mean_group1`, `mean_group2`: Group means

## Visualization

### 1. Volcano Plot
- **X-axis**: Log2 fold change
- **Y-axis**: -log10(adjusted p-value)
- **Purpose**: Visualize significance vs. magnitude of change
- **Interpretation**: Points in upper left/right corners are significant

### 2. MA Plot
- **X-axis**: Mean expression (average of both groups)
- **Y-axis**: Log2 fold change
- **Purpose**: Check for intensity-dependent bias
- **Interpretation**: Horizontal band around y=0, no trend with expression

## Best Practices

### Before DEG Analysis:
1. **Quality control**: Check sample correlations and distributions
2. **Normalization**: Apply appropriate normalization methods
3. **Missing value imputation**: Handle missing values appropriately
4. **Log transformation**: Ensure data is on log2 scale

### Parameter Selection:
1. **Fold change threshold**: Based on biological relevance
   - `1.0` = 2-fold change (common default)
   - `0.585` = 1.5-fold change (more sensitive)
   - `2.0` = 4-fold change (more stringent)
2. **FDR threshold**: Balance discovery vs. false positives
   - `0.05` = 5% FDR (common default)
   - `0.01` = 1% FDR (more stringent)
   - `0.10` = 10% FDR (more sensitive)

### Interpretation:
1. **Consider both criteria**: Statistical AND biological significance
2. **Check effect sizes**: Large padj with large FC may be interesting
3. **Validate findings**: Use independent methods if possible
4. **Consider context**: Biological knowledge of proteins

## Limitations

### 1. **Sample Size**
- Small n reduces statistical power
- Minimum 3 replicates per group recommended
- Consider power analysis for study design

### 2. **Variance Estimation**
- Low replicates → unreliable variance estimates
- Can lead to false positives/negatives
- Consider variance stabilization methods

### 3. **Multiple Testing**
- FDR control reduces false positives but increases false negatives
- Consider less stringent thresholds for exploratory analysis

### 4. **Fold Change Interpretation**
- Large fold changes at low expression may be noisy
- Consider expression-level filtering

## Advanced Considerations

### 1. **Alternative Tests**
- **Limma**: Empirical Bayes moderation (better for small n)
- **DESeq2**: Negative binomial model (for count data)
- **EdgeR**: Similar to DESeq2, different dispersion estimation

### 2. **Batch Effects**
- Include batch as covariate if present
- Use combat or other batch correction methods

### 3. **Paired Designs**
- Use paired t-test for paired samples (e.g., before/after)
- Account for within-subject correlation

### 4. **Time Series**
- More complex than two-group comparison
- Consider ANOVA or linear mixed models

## References

1. Welch, B. L. (1947). "The generalization of 'Student's' problem when several different population variances are involved." Biometrika.
2. Benjamini, Y., & Hochberg, Y. (1995). "Controlling the false discovery rate: a practical and powerful approach to multiple testing." Journal of the Royal Statistical Society.
3. Storey, J. D., & Tibshirani, R. (2003). "Statistical significance for genomewide studies." Proceedings of the National Academy of Sciences.
4. Ritchie, M. E. (2015). "limma powers differential expression analyses for RNA-sequencing and microarray studies." Nucleic Acids Research.
5. Love, M. I. (2014). "Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2." Genome Biology.