# Zero-Filling (Imputation) Reference

## Overview

Zero-filling (also called imputation) is the process of replacing missing values in proteomics data with estimated values. The specific method implemented here fills missing values with **half of the sample's minimum value**.

## Algorithm

### Function: `impute_half_sample_min()`

```python
def impute_half_sample_min(df, id_columns=['Protein', 'Gene']):
    df_imputed = df.copy()
    sample_cols = df_imputed.columns.drop(id_columns)

    df_imputed[sample_cols] = df_imputed[sample_cols].apply(
        lambda col: col.fillna(col.min() / 2)
    )

    return df_imputed
```

### Steps:
1. **Identify sample columns**: All columns except ID columns (Protein, Gene)
2. **Calculate sample minimum**: For each sample column, find the minimum non-missing value
3. **Impute missing values**: Replace NaN with `min_value / 2` for each sample
4. **Return imputed dataframe**: Original ID columns preserved, sample columns imputed

## Why Half of Minimum?

### Rationale:
1. **Biological relevance**: Missing values often represent low-abundance proteins below detection limit
2. **Conservative estimate**: Half of minimum is a conservative estimate that doesn't inflate values
3. **Sample-specific**: Each sample gets its own imputation value based on its detection range
4. **Preserves distribution**: Maintains the relative differences between samples

### Mathematical Properties:
- Missing value = `min(sample_values) / 2`
- Always less than the smallest detected value
- Different for each sample based on its own detection range

## Usage Example

### Input Data:
```
Protein    Gene    Sample1    Sample2    Sample3
P12345     GENE1   10.5       NaN        8.2
P67890     GENE2   NaN        5.1        7.3
```

### Processing:
- Sample1 minimum = 10.5 → impute value = 5.25
- Sample2 minimum = 5.1 → impute value = 2.55
- Sample3 minimum = 7.3 → impute value = 3.65

### Output Data:
```
Protein    Gene    Sample1    Sample2    Sample3
P12345     GENE1   10.5       2.55       8.2
P67890     GENE2   5.25       5.1        7.3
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