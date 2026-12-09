---
name: proteomics-plotting
description: Create publication-quality plots for proteomics data visualization. Use when the user needs to generate scientific journal-level figures for proteomics results, including bar plots, correlation heatmaps, volcano plots, DEG heatmaps, Venn diagrams, UMAP visualizations, and quality control plots with proper scientific styling and color schemes.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*.png"
  - "*.pdf"
  - "*.svg"
  - "plot_statistics.txt"
parameters:
  - name: plot_type
    type: enum
    values: ["barplot_protein_identification", "correlation_heatmap", "correlation_scatter", "correlation_pairs", "deg_volcano_plot", "deg_heatmap", "venn_diagram", "umap_visualization"]
    description: Type of plot to generate
    default: "barplot_protein_identification"
  - name: input_file
    type: string
    description: Input data file (CSV, TSV, Excel)
  - name: output_file
    type: string
    description: Output plot file (PNG, PDF, SVG)
---

# Proteomics Plotting Toolkit

Scientific journal-quality plotting tools for proteomics data visualization. This skill creates publication-ready figures with proper scientific styling, color schemes, and statistical annotations.

## Available Plot Types

### 1. Protein Identification Bar Plot
Create bar plots showing the number of proteins identified in each sample with scientific journal-level styling.

**Script**: `scripts/barplot_protein_identification.py`
**Reference**: `references/barplot_protein_identification.md`

```bash
python scripts/barplot_protein_identification.py --input search_results.csv --output protein_id_barplot.png
```

### 2. Correlation Heatmap
Visualize sample relationships with hierarchical clustering and scientific color schemes.

**Script**: `scripts/correlation_heatmap.py`
**Reference**: `references/correlation_heatmap.md`

```bash
python scripts/correlation_heatmap.py --input proteomics_data.csv --output correlation_heatmap.png --method pearson
```

### 2a. Sample-vs-Sample Correlation Scatter (with linear fit + r/R²/p)
Classic QC scatter — one sample's intensities on each axis, linear regression line, Pearson r / R² / p-value annotated. Useful for technical-replicate consistency.

**Script**: `scripts/correlation_scatter.py`

```bash
python scripts/correlation_scatter.py --intensity_matrix log2_intensities.csv --sample_x Ctrl_1 --sample_y Ctrl_2 --output rep_check.png --method pearson
```

Use `--log_scale` if intensities are NOT yet log-transformed (the plot will go to log10 axes). Use `--method spearman` for rank correlation.

### 2b. Pairwise Correlation Matrix (all-pairs scatter grid)
Grid of pairwise sample scatters with linear fits in the lower triangle, R values in the upper triangle, KDE density on the diagonal. Caps at 8 samples by default to stay readable.

**Script**: `scripts/correlation_pairs.py`

```bash
python scripts/correlation_pairs.py --intensity_matrix log2_intensities.csv --output pairs.png --max_samples 6
```

### 3. DEG Volcano Plot
Display differential expression results with statistical significance vs fold change.

**Script**: `scripts/deg_volcano_plot.py`
**Reference**: `references/deg_volcano_plot.md`

```bash
python scripts/deg_volcano_plot.py --deg_results deg.csv --output volcano_plot.png --fc_threshold 1.0 --padj_threshold 0.05
```

### 4. DEG Heatmap
Heatmap of intensity values for the top-N most significant DEG proteins (z-scored per row).

**Script**: `scripts/deg_heatmap.py`

```bash
python scripts/deg_heatmap.py --deg_results deg.csv --intensity_matrix log2_intensities.csv --output deg_heatmap.png --top_n 50 --id_column Protein
```

Inputs: deg_results (must have `padj`, `significant`, and the id column) and a log-transformed intensity matrix (id column + numeric sample columns).

### 5. Venn Diagram
Venn of significantly differentially-expressed proteins across 2 or 3 comparisons.

**Script**: `scripts/venn_diagram.py`

```bash
python scripts/venn_diagram.py --deg_results compA.csv compB.csv compC.csv --labels A B C --output venn.png --direction up
```

Each input file must be a deg_results table with `significant` and `direction` columns. `--direction` is `up`, `down`, or `both` (default).

Optional dep: `matplotlib_venn`. If unavailable, falls back to a bar chart with overlap count in title.

### 6. UMAP Visualization
2D embedding of samples (UMAP if `umap-learn` is installed, otherwise PCA fallback).

**Script**: `scripts/umap_visualization.py`

```bash
python scripts/umap_visualization.py --intensity_matrix log2_intensities.csv --output umap.png --groups "Ctrl_1=control,Ctrl_2=control,Trt_1=treatment,Trt_2=treatment"
```

Optional dep: `umap-learn`. If unavailable, falls back to `sklearn.decomposition.PCA`. `--method` may be `auto` (default), `umap`, or `pca`.

## Scientific Visualization Standards

### Publication-Quality Features:
- **Typography**: Arial/Helvetica fonts, hierarchical sizing
- **Color schemes**: Perceptually uniform, colorblind-friendly palettes
- **Resolution**: 300 DPI minimum for publication
- **Layout**: Optimized dimensions for journal requirements
- **Annotations**: Statistical summaries and value labels
- **Grid lines**: Subtle reference lines for value estimation

### Default Styling:
- **Font family**: Sans-serif (Arial/Helvetica)
- **Figure size**: 10×6 inches (adjustable)
- **Color palette**: Viridis (perceptually uniform)
- **Bar edges**: Black outlines for clear separation
- **Value labels**: Displayed above bars
- **Grid**: Horizontal dashed lines
- **Statistics**: In-plot summary box

## Protein Identification Bar Plot

### Purpose:
Visualize the number of proteins identified across samples to assess data quality and experimental consistency.

### Input Data Format:
```
Protein    Gene    Sample1   Sample2   Sample3   Sample4
P12345     TP53    10.5      0         25.1      12.3
P67890     MYC     0         15.7      8.2       0
P13579     CDKN1A  5.2       7.8       0         9.1
```

### Definition of "Identified":
A protein is counted as "identified" in a sample if:
1. The intensity value is **not NaN** (not missing)
2. The intensity value is **not zero** (0)

### Output Features:
1. **Bar heights**: Number of identified proteins per sample
2. **Color coding**: Scientific colormap with consistent ordering
3. **Value labels**: Exact counts displayed above bars
4. **Statistics box**: Summary statistics in upper-left corner
5. **Grid lines**: Horizontal reference lines
6. **Console output**: Detailed per-sample statistics table

## Command Line Usage

### Basic Bar Plot:
```bash
python scripts/barplot_protein_identification.py --input proteomics_data.csv --output identification_plot.png
```

### Custom Styling:
```bash
python scripts/barplot_protein_identification.py --input data.tsv --output results/figure_1.pdf \
  --title "Protein Identification in Treatment Groups" \
  --color_palette plasma \
  --figwidth 12 --figheight 8
```

### Publication-Ready PDF:
```bash
python scripts/barplot_protein_identification.py --input proteomics_data.xlsx --output publication_figure.pdf \
  --figwidth 8.5 --figheight 5.5 \
  --title "Comparative Protein Identification Across Experimental Conditions"
```

### Different Identifier Columns:
```bash
python scripts/barplot_protein_identification.py --input data.csv --output plot.svg \
  --id_columns Accession Symbol Description
```

## Input Data Requirements

### Required Columns:
- **Identifier columns**: `Protein`, `Gene` (customizable via `--id_columns`)
- **Sample columns**: Any number of sample intensity columns

### Data Format Notes:
- **Missing values**: Represent as NaN or empty cells
- **Zero values**: Treated as "not identified"
- **Non-zero values**: Treated as "identified"
- **File formats**: CSV, TSV, Excel (.xlsx, .xls)

### Example Input:
```
Protein, Gene, Control1, Control2, Control3, Treatment1, Treatment2, Treatment3
P12345, TP53, 10.5, 11.2, 10.8, 25.1, 24.8, 26.3
P67890, MYC, 0, 14.9, 15.7, 8.2, 7.9, 0
P13579, CDKN1A, 5.2, 0, 0, 12.1, 11.8, 12.5
```

## Output Files

### Generated Files:
1. **Plot file**: High-resolution image (PNG, PDF, or SVG)
2. **Console output**: Detailed statistics table

### File Format Options:
- **PNG**: Raster format, 300 DPI, suitable for presentations
- **PDF**: Vector format, infinite resolution, ideal for publications
- **SVG**: Vector format, editable in illustration software

### Output Statistics:
```
Protein Identification Statistics:
------------------------------------------------------------
Sample               Identified        Total    Percentage
------------------------------------------------------------
Control1                  2,345        5,000        46.9%
Control2                  2,178        5,000        43.6%
Control3                  2,512        5,000        50.2%
Treatment1                2,401        5,000        48.0%
Treatment2                2,389        5,000        47.8%
Treatment3                2,425        5,000        48.5%
------------------------------------------------------------

Overall Statistics:
  Total proteins in dataset: 5,000
  Average identified per sample: 2,375 ± 108
  Range: 2,178 - 2,512
```

## Parameters

### Common Parameters:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input data file (CSV, TSV, Excel) | Required |
| `--output` | Output plot file (PNG, PDF, SVG) | Required |
| `--id_columns` | Identifier column names | `['Protein', 'Gene']` |
| `--title` | Plot title | `'Protein Identification Across Samples'` |

### Styling Parameters:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--color_palette` | Color palette for bars | `'viridis'` |
| `--figwidth` | Figure width in inches | `10` |
| `--figheight` | Figure height in inches | `6` |

### Available Color Palettes:
- `viridis`: Perceptually uniform, colorblind-friendly (default)
- `plasma`: Perceptually uniform, high contrast
- `summer`: Sequential, green-yellow
- `cool`: Sequential, cyan-magenta
- `wistia`: Sequential, yellow-orange
- `tab20c`: Qualitative, 20 colors

## Quality Control Applications

### 1. Sample Quality Assessment:
- Identify samples with unusually low identification counts
- Monitor technical reproducibility across replicates
- Detect sample preparation or instrument issues

### 2. Experimental Design Validation:
- Compare identification rates across experimental groups
- Assess balance in sample numbers per condition
- Identify potential batch effects

### 3. Method Optimization:
- Evaluate different sample preparation protocols
- Compare instrument performance over time
- Optimize LC-MS/MS acquisition parameters

## Best Practices

### 1. Data Preparation:
- **Consistent formatting**: Use same missing value representation
- **Filter contaminants**: Remove known contaminants if appropriate
- **Check decoys**: Exclude decoy proteins from identification counts
- **Normalize**: Consider if intensity normalization affects identification

### 2. Plot Interpretation:
- **Expected range**: 40-60% identification for deep proteomics
- **Consistency**: <20% CV across technical replicates
- **Outliers**: Investigate samples with >30% deviation from mean
- **Trends**: Look for systematic patterns across conditions

### 3. Publication Preparation:
- **File format**: Use PDF for publications, PNG for presentations
- **Figure size**: Adjust for journal column width requirements
- **Color scheme**: Ensure colorblind accessibility
- **Font sizes**: Minimum 8pt for readability in print
- **Resolution**: 300 DPI minimum, 600 DPI for high-quality prints

## Troubleshooting

### Common Issues:

#### 1. No Sample Columns Found:
```
Error: No sample columns found. ID columns: ['Protein', 'Gene']
```
**Solution**: Check column names or specify correct ID columns with `--id_columns`.

#### 2. Low Identification Counts:
```
Warning: Sample X has only Y identified proteins (Z%)
```
**Solution**: Check data quality, sample preparation, or instrument performance.

#### 3. Plot File Not Created:
```
Error: Could not save plot to file
```
**Solution**: Check write permissions and file path validity.

#### 4. Memory Issues with Large Datasets:
```
Error: Memory allocation failed
```
**Solution**: Process data in chunks or subset proteins.

### Error Messages:
- **File not found**: Verify input file path and permissions
- **Invalid format**: Ensure correct file format (CSV, TSV, Excel)
- **Missing columns**: Verify required columns exist in data
- **Numerical errors**: Check for non-numeric values in sample columns

## Dependencies

### Required Packages:
- `pandas` (data manipulation)
- `matplotlib` (plotting and visualization)
- `seaborn` (advanced styling and color palettes)
- `numpy` (numerical operations)

### Optional Packages:
- `openpyxl` or `xlrd` (Excel file support)
- `matplotlib_venn` (improved venn rendering for `venn_diagram.py`; falls back to bar chart if missing)
- `umap-learn` (for `umap_visualization.py`; falls back to `sklearn.PCA` if missing)
- `scikit-learn` (PCA fallback for UMAP; usually already present via statsmodels)

### Installation:
```bash
# Core dependencies
pip install pandas matplotlib seaborn numpy

# For Excel support
pip install openpyxl xlrd

# For richer venn / UMAP plots (both have safe fallbacks)
pip install matplotlib-venn umap-learn scikit-learn
```

## Examples

### Example 1: Basic Quality Control Plot
```bash
python scripts/barplot_protein_identification.py \
  --input proteomics_results.csv \
  --output qc_identification.png \
  --title "Protein Identification Quality Control"
```

### Example 2: Publication Figure
```bash
python scripts/barplot_protein_identification.py \
  --input experimental_data.xlsx \
  --output figure_2.pdf \
  --title "Comparative Protein Identification in Wild-type vs Mutant" \
  --color_palette plasma \
  --figwidth 8.5 --figheight 5.5
```

### Example 3: Custom Analysis
```bash
python scripts/barplot_protein_identification.py \
  --input data.tsv \
  --output treatment_comparison.svg \
  --id_columns Accession Gene_Name \
  --title "Treatment Effect on Protein Identification" \
  --figwidth 14 --figheight 7
```

## Notes

- All plots maintain scientific journal publication standards
- Color schemes are optimized for both color and grayscale presentation
- Statistical annotations provide immediate data interpretation
- Output files are designed for easy integration into manuscripts
- Parameters are documented in script help (`--help`)

## Support

For issues or questions:
1. Check script help: `python scripts/barplot_protein_identification.py --help`
2. Consult reference documentation in `references/` directory
3. Verify input data format matches requirements
4. Ensure all dependencies are installed

## Version Information

- **Current version**: 1.0.0
- **Last updated**: 2026-03-08
- **Compatibility**: Python 3.6+, standard proteomics data formats
- **Citation**: Please cite appropriate visualization guidelines when using these plots in publications