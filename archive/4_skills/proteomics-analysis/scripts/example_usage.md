# Flexible Column Detection for Proteomics Analysis

## Overview

The proteomics analysis scripts now feature flexible column detection that automatically identifies identifier columns (gene/protein names) and sample columns based on common naming patterns, instead of hardcoding specific column names.

## Key Features

1. **Automatic Column Detection**: Detects identifier columns based on common patterns like "Gene", "Protein", "Accession", "GN", "Prot", etc.
2. **Case-Insensitive Matching**: Works with "Gene", "gene", "GENE", "Gene Name", "gene_name", etc.
3. **Flexible Pattern Matching**: Handles various naming conventions across different proteomics tools and databases.
4. **Fallback Support**: If auto-detection fails, users can manually specify columns or use defaults.
5. **Detailed Reporting**: Option to show column detection reports for verification.

## Supported Column Name Patterns

### Gene/Protein Identifier Patterns:
- `Gene`, `gene`, `GENES`, `Gene Name`, `gene_name`, `GeneSymbol`, `GN`, `gn`
- `Protein`, `protein`, `PROTEINS`, `Protein ID`, `protein_id`, `Prot`, `prot`
- `Accession`, `accession`, `UniProt`, `uniprot_id`
- `ID`, `Id`, `id`, `Identifier`

### Sample Column Patterns:
Any columns that are:
1. Not matched as identifier columns
2. Contain numeric data (intensity values)
3. Typically named as sample names, replicates, or conditions

## Usage Examples

### 1. Zero-Filling with Auto-Detection

```bash
# Auto-detect identifier columns
python scripts/zero_filling.py --input data.csv --output imputed.csv

# Show column detection report
python scripts/zero_filling.py --input data.csv --output imputed.csv --show_column_report

# Manually specify identifier columns (overrides auto-detection)
python scripts/zero_filling.py --input data.csv --output imputed.csv --id_columns "Protein Accession" "Gene Symbol"
```

### 2. Log2 Transformation with Auto-Detection

```bash
# Auto-detect columns
python scripts/log2_transform.py --input imputed.csv --output log2_data.csv

# With column report
python scripts/log2_transform.py --input imputed.csv --output log2_data.csv --show_column_report

# Custom identifier columns
python scripts/log2_transform.py --input imputed.csv --output log2_data.csv --id_columns "UniProt" "GeneName"
```

### 3. DEG Analysis with Auto-Detection

```bash
# Auto-detect identifier columns
python scripts/deg_analysis.py --input log2_data.csv --output_dir deg_results \
  --group1_samples Control1 Control2 Control3 \
  --group2_samples Treatment1 Treatment2 Treatment3 \
  --show_column_report

# Manual specification
python scripts/deg_analysis.py --input log2_data.csv --output_dir deg_results \
  --group1_samples Ctrl_Rep1 Ctrl_Rep2 Ctrl_Rep3 \
  --group2_samples Treat_Rep1 Treat_Rep2 Treat_Rep3 \
  --id_columns "Accession" "Gene"
```

## Example Input Files

### Standard Format:
```
Protein, Gene, Control1, Control2, Treatment1, Treatment2
P12345, TP53, 10.5, 11.2, 25.1, 24.8
P67890, MYC, 15.3, 14.9, 8.2, 7.9
```

### Alternative Format 1:
```
Accession, Gene Symbol, Sample_A, Sample_B, Sample_C, Sample_D
P12345, TP53, 10.5, 11.2, 25.1, 24.8
P67890, MYC, 15.3, 14.9, 8.2, 7.9
```

### Alternative Format 2:
```
PROTEIN_ID, GN, ctrl_1, ctrl_2, treat_1, treat_2
P12345, TP53, 10.5, 11.2, 25.1, 24.8
P67890, MYC, 15.3, 14.9, 8.2, 7.9
```

### Alternative Format 3:
```
UniProt Accession, Gene Name, Control Replicate 1, Control Replicate 2, Treatment Replicate 1, Treatment Replicate 2
P12345, TP53, 10.5, 11.2, 25.1, 24.8
P67890, MYC, 15.3, 14.9, 8.2, 7.9
```

## Column Detection Report Example

When using `--show_column_report`, you'll see output like:

```
============================================================
COLUMN DETECTION REPORT
============================================================
Total columns: 8
Identifier columns: 2
Sample columns: 6
Other columns: 0

Identifier columns:
  - UniProt Accession (dtype: object, unique values: 1500)
  - Gene Name (dtype: object, unique values: 1450)

Sample columns:
  - Control Replicate 1 (dtype: float64, missing values: 15)
  - Control Replicate 2 (dtype: float64, missing values: 12)
  - Control Replicate 3 (dtype: float64, missing values: 18)
  - Treatment Replicate 1 (dtype: float64, missing values: 10)
  - Treatment Replicate 2 (dtype: float64, missing values: 8)
  - Treatment Replicate 3 (dtype: float64, missing values: 11)
============================================================
```

## Testing the Column Detection

Run the test script to see how column detection works:

```bash
python scripts/test_column_detection.py
```

This will show how different column naming conventions are handled.

## Benefits

1. **Robustness**: Handles data from different proteomics platforms and tools
2. **User-Friendly**: No need to manually specify column names for standard formats
3. **Transparent**: Column detection reports show what was detected
4. **Flexible**: Manual override available when needed
5. **Backward Compatible**: Still supports manual column specification

## Troubleshooting

If column detection doesn't work as expected:

1. **Use `--show_column_report`** to see what columns were detected
2. **Manually specify columns** using `--id_columns` parameter
3. **Check column names** for typos or unusual formatting
4. **Ensure sample columns contain numeric data** (identifier columns should be strings)

## Customizing Detection Patterns

Advanced users can modify the `column_detection.py` file to add custom patterns:

```python
# Add custom patterns for identifier columns
custom_gene_patterns = [
    r'^my_gene_column$',
    r'^gene.*identifier$',
    # Add your patterns here
]

custom_protein_patterns = [
    r'^my_protein_column$',
    r'^protein.*accession.*number$',
    # Add your patterns here
]
```

## Integration with Existing Workflows

The new column detection is backward compatible:
- Existing scripts continue to work with default `['Protein', 'Gene']`
- New auto-detection is opt-in (default behavior)
- Manual specification overrides auto-detection