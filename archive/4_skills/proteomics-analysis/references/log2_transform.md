# Log2 Transformation Reference

## Overview

Log2 transformation is a mathematical operation that converts proteomics intensity values to a logarithmic scale (base 2). This is essential for normalizing the distribution of proteomics data and making it suitable for statistical analysis.

## Algorithm

### Function: `log2_normalize()`

```python
def log2_normalize(df, id_columns=['Protein', 'Gene']):
    df_log2 = df.copy()
    sample_cols = df_log2.columns.drop(id_columns)
    df_log2[sample_cols] = np.log2(df_log2[sample_cols])
    return df_log2
```

### Steps:
1. **Identify sample columns**: All columns except ID columns (Protein, Gene)
2. **Apply log2 transformation**: Use `np.log2()` on each sample column
3. **Return transformed dataframe**: Original ID columns preserved, sample columns log2-transformed

## Mathematical Definition

For a given intensity value \( x \):
\[
\text{log2}(x) = \frac{\log(x)}{\log(2)}
\]

Where:
- \( x \) is the original intensity value
- \( \log \) is the natural logarithm
- Result is the power to which 2 must be raised to obtain \( x \)

## Why Log2 Transformation?

### 1. **Normalizes Distribution**
- Proteomics data often has right-skewed distribution
- Log2 transformation makes data more normally distributed
- Enables use of parametric statistical tests

### 2. **Compresses Dynamic Range**
- Intensity values can span several orders of magnitude (e.g., 10³ to 10⁹)
- Log2 compresses this range for better visualization and analysis
- Reduces influence of extreme values

### 3. **Makes Data Additive**
- On log scale, fold changes become differences:
  \[
  \log_2\left(\frac{A}{B}\right) = \log_2(A) - \log_2(B)
  \]
- Easier to interpret and calculate fold changes

### 4. **Variance Stabilization**
- Variance often increases with mean in proteomics data
- Log2 transformation stabilizes variance across intensity range
- Improves performance of statistical tests

## Handling Zeros and Negative Values

### Problem:
- Log2(0) = -∞ (negative infinity)
- Log2(negative) = undefined (NaN)

### Solutions:

#### 1. **Add Small Constant**
```python
df[sample_cols] = df[sample_cols] + epsilon
df_log2 = np.log2(df[sample_cols])
```
Where \( \epsilon \) is a small positive value (e.g., 1, 0.5, or half of minimum)

#### 2. **Filter or Impute First**
- Remove proteins with zeros/missing values
- Use zero-filling/imputation before log2

#### 3. **Pseudo-count Method**
```python
df_log2 = np.log2(df[sample_cols] + 1)  # Common in RNA-seq
```

## Usage Example

### Input Data:
```
Protein    Gene    Sample1    Sample2    Sample3
P12345     GENE1   1000       2000       500
P67890     GENE2   5000       2500       10000
```

### Log2 Transformation:
```
Protein    Gene    Sample1    Sample2    Sample3
P12345     GENE1   9.97       10.97      8.97
P67890     GENE2   12.29      11.29      13.29
```

### Fold Change Calculation:
- Sample2 vs Sample1 for GENE1: 10.97 - 9.97 = 1.0
- This means 2¹ = 2-fold increase

## Command Line Usage

```bash
# Basic log2 transformation
python scripts/log2_transform.py --input data.csv --output log2_data.csv

# With custom ID columns
python scripts/log2_transform.py --input data.tsv --output log2.tsv --id_columns Protein Accession

# Add small value to avoid log2(0)
python scripts/log2_transform.py --input data.csv --output log2_data.csv --add_small_value 0.5
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input file path (CSV, TSV, Excel) | Required |
| `--output` | Output file path | Required |
| `--id_columns` | Identifier column names | `['Protein', 'Gene']` |
| `--add_small_value` | Small value added to each intensity before log2 (`log2(x + c)`) | `1.0` (pseudo-count, pairs with zero-imputation upstream) |

## Best Practices

### Before Log2 Transformation:
1. **Check for zeros/negatives**: Use descriptive statistics
2. **Consider imputation**: Apply zero-filling if needed
3. **Filter low-quality data**: Remove proteins with many missing values

### After Log2 Transformation:
1. **Validate transformation**: Check distribution (histogram, Q-Q plot)
2. **Check for NaN/inf**: Handle any resulting infinite values
3. **Proceed with analysis**: Normalization, statistical testing, etc.

## Common Workflow

1. **Raw data** → Quality control
2. **Zero-filling** → Impute missing values
3. **Log2 transformation** → Normalize distribution
4. **Normalization** → Remove technical biases
5. **Statistical analysis** → Find differentially expressed proteins

## Interpretation

### On Log2 Scale:
- **Difference of 1** = 2-fold change (2¹ = 2)
- **Difference of 2** = 4-fold change (2² = 4)
- **Difference of -1** = 0.5-fold change (2⁻¹ = 0.5)

### Example:
- Protein A: log2 = 10 in control, 12 in treatment
- Difference = 2 → 4-fold increase in treatment

## Limitations

1. **Zero handling**: Requires special treatment for zeros
2. **Non-linear**: Changes interpretation of absolute differences
3. **Sensitivity to small values**: Small changes at low intensities amplified
4. **Assumes multiplicative errors**: May not be appropriate for all error structures

## Alternatives

### Other Transformations:
1. **Log10**: Base 10 logarithm
2. **Natural log (ln)**: Base e logarithm
3. **Arcsinh**: Handles zeros better, preserves linearity at high values
4. **VST**: Variance stabilizing transformation

### When to Use Alternatives:
- **Log10**: When fold changes in powers of 10 are more intuitive
- **Arcsinh**: For data with many zeros (single-cell proteomics)
- **No transformation**: When data is already normally distributed

## References

1. Cui, X. (2003). "Statistical tests for differential expression in cDNA microarray experiments." Bioinformatics.
2. Durbin, B. P. (2002). "A variance-stabilizing transformation for gene-expression microarray data." Bioinformatics.
3. Rocke, D. M. (2001). "A model for measurement error for gene expression arrays." Journal of Computational Biology.
4. Phipson, B. (2016). "Robust hyperparameter estimation protects against hypervariable genes and improves power to detect differential expression." The Annals of Applied Statistics.