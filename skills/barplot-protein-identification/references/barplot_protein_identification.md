# Protein Identification Bar Plot Reference

## Overview

This tool creates publication-quality bar plots showing the number of proteins identified in each sample from proteomics experiments. The plot is designed with scientific journal-level styling and follows best practices for data visualization in proteomics research.

## Algorithm

### Function: `plot_protein_identification_bar()`

```python
def plot_protein_identification_bar(df, id_columns=['Protein', 'Gene'],
                                   output_file='protein_identification_barplot.png',
                                   title='Protein Identification Across Samples',
                                   color_palette='viridis',
                                   figsize=(10, 6)):
```

### Steps:
1. **Data Loading**: Load proteomics data from CSV, TSV, or Excel files
2. **Sample Identification**: Identify sample columns by excluding ID columns
3. **Count Calculation**: For each sample, count proteins with non-zero, non-NaN values
4. **Plot Creation**: Generate bar plot with scientific journal styling
5. **Statistics Calculation**: Compute identification statistics for each sample
6. **Output Generation**: Save high-resolution plot and print summary statistics

## Protein Identification Logic

### Definition of "Identified Protein":
A protein is considered "identified" in a sample if:
- The intensity value is **not NaN** (not missing)
- The intensity value is **not zero** (0)

### Mathematical Representation:
For sample \( s \) with \( N \) total proteins:

\[
\text{Identified}_s = \sum_{i=1}^{N} \mathbb{I}(x_{i,s} \neq \text{NaN} \land x_{i,s} \neq 0)
\]

Where:
- \( x_{i,s} \) is the intensity of protein \( i \) in sample \( s \)
- \( \mathbb{I} \) is the indicator function (1 if condition true, 0 otherwise)

### Percentage Calculation:
\[
\text{Percentage}_s = \frac{\text{Identified}_s}{N} \times 100\%
\]

## Scientific Visualization Principles

### 1. Color Selection
- **Default palette**: `viridis` (perceptually uniform, colorblind-friendly)
- **Alternative palettes**: `plasma`, `summer`, `cool`, `wistia`
- **Color mapping**: Linear sampling from colormap (0.2 to 0.8) to avoid extreme colors

### 2. Typography and Layout
- **Font family**: Sans-serif (Arial/Helvetica preferred for publications)
- **Font sizes**: Hierarchical (title > axis labels > tick labels > annotations)
- **Figure dimensions**: Optimized for journal requirements (default: 10×6 inches)
- **Resolution**: 300 DPI for publication quality

### 3. Bar Plot Design
- **Bar edges**: Black outlines (0.5pt) for clear separation
- **Value labels**: Displayed above bars for immediate readability
- **Grid lines**: Horizontal dashed lines for value estimation
- **Y-axis**: Always starts at 0 for accurate visual comparison

### 4. Statistical Annotations
- **In-plot text box**: Summary statistics (total, average ± SD)
- **Detailed table**: Printed to console with per-sample statistics
- **Range display**: Minimum and maximum identification counts

## Usage Example

### Input Data Format:
```
Protein    Gene    Sample1   Sample2   Sample3   Sample4
P12345     TP53    10.5      0         25.1      12.3
P67890     MYC     0         15.7      8.2       0
P13579     CDKN1A  5.2       7.8       0         9.1
```

### Command:
```bash
python scripts/barplot_protein_identification.py --input proteomics_data.csv --output protein_id_barplot.png
```

### Output Plot Features:
1. **Bars**: Height represents number of identified proteins per sample
2. **Colors**: Scientific colormap with consistent ordering
3. **Labels**: Sample names on x-axis, count values above bars
4. **Statistics**: Summary box in upper-left corner
5. **Grid**: Horizontal lines for value reference

### Console Output:
```
Protein Identification Statistics:
------------------------------------------------------------
Sample               Identified        Total    Percentage
------------------------------------------------------------
Sample1                    2,345        5,000        46.9%
Sample2                    2,178        5,000        43.6%
Sample3                    2,512        5,000        50.2%
Sample4                    2,401        5,000        48.0%
------------------------------------------------------------

Overall Statistics:
  Total proteins in dataset: 5,000
  Average identified per sample: 2,359 ± 134
  Range: 2,178 - 2,512
```

## Command Line Usage

```bash
# Basic bar plot
python scripts/barplot_protein_identification.py --input data.csv --output plot.png

# Custom title and colors
python scripts/barplot_protein_identification.py --input data.tsv --output results/identification.png \
  --title "Protein Identification in Treatment Groups" --color_palette plasma

# Custom figure size
python scripts/barplot_protein_identification.py --input data.xlsx --output plot.pdf \
  --figwidth 12 --figheight 8

# Different ID columns
python scripts/barplot_protein_identification.py --input data.csv --output plot.svg \
  --id_columns Accession Symbol

# High-resolution PDF for publication
python scripts/barplot_protein_identification.py --input proteomics_data.csv \
  --output figure_1.pdf --figwidth 8.5 --figheight 5.5
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input data file (CSV, TSV, Excel) | Required |
| `--output` | Output plot file (PNG, PDF, SVG) | Required |
| `--id_columns` | Identifier column names | `['Protein', 'Gene']` |
| `--title` | Plot title | `'Protein Identification Across Samples'` |
| `--color_palette` | Color palette for bars | `'viridis'` |
| `--figwidth` | Figure width in inches | `10` |
| `--figheight` | Figure height in inches | `6` |

## Output Files

### Generated Files:
1. **Plot file**: High-resolution image (PNG, PDF, or SVG)
2. **Console output**: Detailed statistics table

### Plot Features:
- **File formats**: PNG (raster), PDF/SVG (vector)
- **Resolution**: 300 DPI (adjustable via matplotlib settings)
- **Color space**: RGB (suitable for both screen and print)
- **Transparency**: Optional (for overlay on other figures)

## Best Practices

### 1. Data Preparation
- **Missing values**: Ensure consistent representation (NaN vs 0)
- **Normalization**: Consider if needed before counting
- **Filtering**: Remove contaminants or decoys if appropriate

### 2. Plot Customization
- **Color choice**: Use colorblind-friendly palettes (viridis, plasma)
- **Figure size**: Adjust based on number of samples
- **Label rotation**: Auto-rotate if >8 samples for readability
- **Output format**: Use PDF for publications, PNG for presentations

### 3. Interpretation
- **Consistency**: Similar counts expected across replicates
- **Outliers**: Investigate samples with unusually low/high counts
- **Technical variation**: Consider batch effects in interpretation

### 4. Publication Standards
- **Font sizes**: Minimum 8pt for readability in print
- **Line weights**: ≥0.5pt for visibility when reduced
- **Color contrast**: Sufficient for grayscale conversion
- **Data labels**: Include exact values for precision

## Statistical Interpretation

### Key Metrics:
1. **Identification Rate**: Percentage of total proteins identified
   - **Good**: >40% for deep proteomics, >20% for targeted
   - **Concerning**: <10% may indicate technical issues

2. **Sample Consistency**: Coefficient of variation (CV) across samples
   - **Good**: CV < 20% for technical replicates
   - **Acceptable**: CV < 30% for biological replicates
   - **Concerning**: CV > 40% suggests technical variability

3. **Range Analysis**: Difference between min and max counts
   - **Expected**: <30% difference in well-controlled experiments
   - **Investigate**: >50% difference may indicate sample issues

## Quality Control Applications

### 1. Experiment Quality Assessment
- Monitor sample preparation consistency
- Identify failed samples or outliers
- Track technical performance over time

### 2. Method Optimization
- Compare identification rates across protocols
- Evaluate different sample preparation methods
- Optimize LC-MS/MS parameters

### 3. Batch Effect Detection
- Visualize identification patterns across batches
- Identify batch-specific technical issues
- Guide normalization strategy selection

## Limitations

### 1. Binary Classification
- Simplified "identified/not identified" dichotomy
- Does not consider intensity magnitude
- May miss low-abundance proteins near detection limit

### 2. Missing Value Interpretation
- Cannot distinguish between "truly absent" and "below detection"
- Zero and NaN treated equivalently as "not identified"
- May overestimate missingness in sparse datasets

### 3. Sample Size Considerations
- Small sample numbers (<3) limit statistical interpretation
- Large sample numbers (>20) may require plot adjustments
- Uneven group sizes can bias visual comparison

## Advanced Applications

### 1. Grouped Bar Plots
- Compare identification across experimental conditions
- Add error bars for technical/biological replicates
- Use color coding for different groups

### 2. Temporal Analysis
- Track identification over time courses
- Monitor instrument performance drift
- Evaluate long-term reproducibility

### 3. Multi-omics Integration
- Compare proteomics with transcriptomics identification
- Correlate protein identification with RNA-seq detection
- Integrate with metabolomics feature counts

## References

1. Wilkinson, L. (2005). "The Grammar of Graphics." Springer.
2. Tufte, E. R. (2001). "The Visual Display of Quantitative Information." Graphics Press.
3. Nature Methods. (2020). "Points of View: Color coding." Nature Methods.
4. Proteomics Standards Initiative. (2017). "Guidelines for reporting proteomics data." Molecular & Cellular Proteomics.
5. Cox, J., & Mann, M. (2008). "MaxQuant enables high peptide identification rates." Nature Biotechnology.

## Installation Requirements

```bash
# Core dependencies
pip install pandas matplotlib seaborn numpy

# For Excel support
pip install openpyxl xlrd
```

## Version Information

- **Current version**: 1.0.0
- **Last updated**: 2026-03-08
- **Compatibility**: Python 3.6+, standard proteomics data formats
- **Dependencies**: pandas, matplotlib, seaborn, numpy