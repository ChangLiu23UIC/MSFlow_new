# Zero-Filling (Imputation) Reference

## Overview

Zero-filling fills missing values (NaN) in proteomics intensity columns with **literal 0**. This is the simplest imputation strategy and pairs with the downstream `log2(x+1)` transformation, which keeps zeros finite (log2(0+1) = 0) rather than producing -inf.

## Algorithm

### Function: `impute_zero()`

```python
def impute_zero(df, id_columns=['Protein', 'Gene']):
    df_imputed = df.copy()
    sample_cols = df_imputed.columns.drop(id_columns)

    for col in sample_cols:
        df_imputed[col] = pd.to_numeric(df_imputed[col], errors="coerce").fillna(0)

    return df_imputed
```

### Steps:
1. **Identify sample columns**: All columns except ID columns (Protein, Gene)
2. **Coerce to numeric**: Convert each sample column; non-numeric strings become NaN
3. **Fill with 0**: Replace NaN with literal `0`
4. **Return imputed dataframe**: Original ID columns preserved, sample columns filled

## Why Zero?

### Rationale:
1. **Simplicity & reproducibility**: No dependence on sample-specific minima — same input always produces the same output.
2. **Pairs with log2(x+1)**: The downstream `log2_transform` step adds 1 before log2, so 0 → log2(1) = 0 (no -inf, no NaN).
3. **Explicit "below detection"**: Treats missingness as a literal absence rather than an estimated low-abundance value.
4. **Stat-test friendly**: Statistical tests (t-test, ANOVA) see 0 in one group and real intensity in another → clear differential signal.

### Trade-offs (vs. half-min imputation):
- Half-min preserves slight biological relativity between samples; zero does not. If your design has very different intensity scales between samples, half-min may be more conservative.
- For most LFQ workflows where log2(x+1) is applied immediately after, zero-imputation is equivalent in practice (small constants get washed out by the +1 pseudo-count).

## Usage Example

### Input Data:
```
Protein    Gene    Sample1    Sample2    Sample3
P12345     GENE1   10.5       NaN        8.2
P67890     GENE2   NaN        5.1        7.3
```

### Output Data:
```
Protein    Gene    Sample1    Sample2    Sample3
P12345     GENE1   10.5       0          8.2
P67890     GENE2   0          5.1        7.3
```

## Command Line Usage

```bash
# Basic usage
python scripts/zero_filling.py --input data.csv --output imputed_data.csv

# Custom ID columns
python scripts/zero_filling.py --input data.tsv --output imputed.tsv --id_columns Protein Accession

# Excel files
python scripts/zero_filling.py --input data.xlsx --output imputed.xlsx
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input file path (CSV, TSV, Excel) | Required |
| `--output` | Output file path | Required |
| `--id_columns` | Identifier column names | `['Protein', 'Gene']` |

## File Formats Supported

1. **CSV** (.csv): Comma-separated values
2. **TSV** (.tsv, .txt): Tab-separated values
3. **Excel** (.xlsx, .xls): Microsoft Excel format

## Best Practices

### Before Zero-Filling:
1. **Filter low-quality data**: Remove proteins with too many missing values
2. **Log-transform**: Consider log-transforming data first if using on intensity values
3. **Validate ID columns**: Ensure Protein and Gene columns exist

### After Zero-Filling:
1. **Quality check**: Verify no NaN values remain in sample columns
2. **Documentation**: Record imputation method and parameters used
3. **Downstream analysis**: Proceed with normalization and statistical testing

## Limitations

1. **Assumes missing = low abundance**: May not be valid for all experimental designs
2. **Sample-specific**: Doesn't consider global patterns
3. **Minimum sensitivity**: Depends on detection limit of each sample
4. **Not for categorical data**: Only for continuous intensity/abundance values

## Alternatives

Other imputation methods include:
1. **Minimum value**: Replace with sample minimum (more conservative)
2. **Mean/median**: Replace with sample mean or median
3. **KNN imputation**: Use k-nearest neighbors to estimate values
4. **Machine learning**: More sophisticated algorithms (MissForest, etc.)

## References

1. Lazar, C. (2016). "Accounting for the Multiple Natures of Missing Values in Label-Free Quantitative Proteomics Data Sets to Compare Imputation Strategies." Journal of Proteome Research.
2. Webb-Robertson, B. J. M. (2015). "Review, evaluation, and discussion of the challenges of missing value imputation for mass spectrometry-based label-free global proteomics." Journal of Proteome Research.
3. Tyanova, S. (2016). "The Perseus computational platform for comprehensive analysis of (prote)omics data." Nature Methods.