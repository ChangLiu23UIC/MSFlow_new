# UMAP Visualization Reference

## Overview

This tool creates publication-quality Uniform Manifold Approximation and Projection (UMAP) plots for visualizing high-dimensional proteomics data in 2D or 3D space. UMAP preserves both local and global data structure, revealing sample relationships, clusters, and outliers with scientific journal-level styling.

## Algorithm

### Function: `plot_umap()`

```python
def plot_umap(df, id_columns=['Protein', 'Gene'],
             n_components=2,
             output_file='umap_plot.png',
             title='UMAP Projection of Proteomics Data',
             color_palette='viridis',
             figsize=(10, 8),
             n_neighbors=15,
             min_dist=0.1,
             metric='euclidean',
             random_state=42):
```

### Steps:
1. **Data Preparation**: Extract sample columns, handle missing values
2. **Dimensionality Reduction**: Apply UMAP algorithm
3. **Coordinate Extraction**: Get 2D/3D embedding coordinates
4. **Plot Creation**: Generate scatter plot with scientific styling
5. **Color Coding**: Apply colors based on metadata or groups
6. **Labeling**: Add sample labels and group annotations
7. **Legend**: Include group-color mapping
8. **Statistics**: Calculate cluster metrics and quality measures

## UMAP Mathematical Foundations

### Core Algorithm:
UMAP constructs a fuzzy topological representation of the data and optimizes a low-dimensional embedding to be as similar as possible.

### Key Equations:

1. **Local fuzzy simplicial set**:
\[
\rho_i = \min\{d(x_i, x_j) | 1 \leq j \leq k, d(x_i, x_j) > 0\}
\]
\[
\sigma_i = \max\{\rho_i, \min\{d(x_i, x_j) | 1 \leq j \leq k\}\}
\]

2. **High-dimensional probabilities**:
\[
p_{j|i} = \exp\left(-\frac{d(x_i, x_j) - \rho_i}{\sigma_i}\right)
\]
\[
p_{ij} = p_{j|i} + p_{i|j} - p_{j|i}p_{i|j}
\]

3. **Low-dimensional probabilities**:
\[
q_{ij} = (1 + a\|y_i - y_j\|^{2b})^{-1}
\]

4. **Cross-entropy loss**:
\[
C = \sum_{i \neq j} \left[p_{ij}\log\left(\frac{p_{ij}}{q_{ij}}\right) + (1-p_{ij})\log\left(\frac{1-p_{ij}}{1-q_{ij}}\right)\right]
\]

## Parameter Optimization Guide

### Critical Parameters:

#### 1. `n_neighbors` (default: 15)
- **Effect**: Balances local vs global structure
- **Small values** (5-10): Focus on local structure, more clusters
- **Large values** (20-50): Focus on global structure, fewer clusters
- **Recommendation**: 10-30 for proteomics data

#### 2. `min_dist` (default: 0.1)
- **Effect**: Controls cluster compactness
- **Small values** (0.01-0.1): Tight clusters, may over-separate
- **Large values** (0.5-1.0): Loose clusters, may under-separate
- **Recommendation**: 0.1-0.5 for proteomics data

#### 3. `metric` (default: 'euclidean')
- **Options**:
  - `euclidean`: Standard distance (default)
  - `cosine`: Angle-based, for normalized data
  - `correlation`: 1 - Pearson correlation
  - `manhattan`: L1 distance, robust to outliers
- **Recommendation**: `correlation` for proteomics expression data

#### 4. `n_components` (default: 2)
- **2D**: Standard publication plots
- **3D**: Interactive exploration, static 3D plots
- **Higher**: For downstream analysis, not visualization

## Scientific Visualization Standards

### Publication-Quality Features:
- **Color scheme**: Perceptually uniform palettes
- **Point styling**: Size, shape, and transparency optimization
- **Labeling**: Clear sample identification
- **Legend**: Comprehensive group information
- **Layout**: Balanced with proper margins

### Default Parameters for Proteomics:
- **n_neighbors**: 15
- **min_dist**: 0.1
- **metric**: 'correlation'
- **n_components**: 2
- **random_state**: 42 (for reproducibility)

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
python scripts/umap_visualization.py --input proteomics_data.csv --output umap_plot.png --group_file sample_groups.csv
```

### Output Features:
1. **Scatter plot**: 2D UMAP embedding
2. **Color coding**: By experimental group
3. **Point labels**: Sample names (optional)
4. **Confidence ellipses**: Group distributions (optional)
5. **Statistics**: Cluster quality metrics
6. **Parameter summary**: UMAP settings used

## Biological Interpretation

### Cluster Analysis:
1. **Tight clusters**: Highly similar samples
   - Technical replicates should cluster tightly
   - Same treatment conditions
   - Similar biological states

2. **Separated clusters**: Distinct sample groups
   - Different treatments
   - Different time points
   - Different genotypes/conditions

3. **Gradients**: Continuous transitions
   - Dose-response relationships
   - Time course progression
   - Severity continua

4. **Outliers**: Isolated samples
   - Technical issues
   - Unique biological responses
   - Sample mix-ups

### Distance Interpretation:
- **Close points**: Similar expression profiles
- **Distant points**: Dissimilar expression profiles
- **Cluster separation**: Magnitude of biological difference

## Command Line Parameters

| Parameter | Description | Default | Range |
|-----------|-------------|---------|-------|
| `--n_neighbors` | Size of local neighborhood | `15` | 2-100 |
| `--min_dist` | Minimum distance between points | `0.1` | 0.001-0.99 |
| `--metric` | Distance metric | `correlation` | See options |
| `--n_components` | Output dimensions | `2` | 2-3 |
| `--random_state` | Random seed | `42` | Any integer |
| `--spread` | Effective scale of points | `1.0` | 0.1-10 |
| `--learning_rate` | Optimization rate | `1.0` | 0.001-1000 |
| `--n_epochs` | Optimization iterations | `None` | 10-1000 |

## Quality Assessment

### UMAP Quality Metrics:
1. **Trustworthiness**: Preserved local neighborhoods
2. **Continuity**: Preserved global structure
3. **Shepard diagram**: Distance preservation
4. **Cluster separation**: Silhouette score, Davies-Bouldin index

### Diagnostic Plots:
1. **Parameter sensitivity**: Effect of n_neighbors, min_dist
2. **Random seed stability**: Multiple runs comparison
3. **Distance preservation**: Original vs embedded distances
4. **Cluster validation**: Comparison with known groups

## Best Practices

### 1. Data Preparation:
- **Normalization**: Standardize across samples
- **Missing values**: Impute or filter appropriately
- **Feature selection**: Use highly variable proteins
- **Scaling**: Consider z-score normalization

### 2. Parameter Tuning:
- **Start with defaults**: n_neighbors=15, min_dist=0.1
- **Adjust n_neighbors**: Based on expected cluster size
- **Adjust min_dist**: Based on desired cluster tightness
- **Try multiple metrics**: Especially 'correlation' for expression data

### 3. Interpretation:
- **Context**: Consider experimental design
- **Reproducibility**: Check multiple random seeds
- **Validation**: Compare with other methods (PCA, t-SNE)
- **Biological plausibility**: Check against known biology

## Advanced Applications

### 1. Time Course Analysis:
- Connect points with trajectories
- Color by time point
- Animate progression through UMAP space

### 2. Multi-omics Integration:
- Joint UMAP of proteomics and transcriptomics
- Color points by data type
- Identify concordant/discordant patterns

### 3. 3D Visualization:
- Interactive 3D plots
- Rotation and zoom capabilities
- Enhanced depth perception

### 4. Supervised UMAP:
- Incorporate label information
- Enhance separation of known groups
- Guided dimensionality reduction

## Comparison with Other Methods

### vs PCA:
- **PCA**: Linear, preserves global variance
- **UMAP**: Non-linear, preserves local/global structure
- **Use PCA first** for variance overview, then UMAP for detailed structure

### vs t-SNE:
- **t-SNE**: Preserves local structure well
- **UMAP**: Better global structure preservation
- **UMAP**: Faster, more scalable
- **UMAP**: Better parameter interpretability

## References

1. McInnes, L., et al. (2018). "UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction." Journal of Open Source Software.
2. Becht, E., et al. (2019). "Dimensionality reduction for visualizing single-cell data using UMAP." Nature Biotechnology.
3. Kobak, D., & Berens, P. (2019). "The art of using t-SNE for single-cell transcriptomics." Nature Communications.
4. Pedregosa, F., et al. (2011). "Scikit-learn: Machine Learning in Python." Journal of Machine Learning Research.

## Installation Requirements

```bash
# Core dependencies
pip install pandas matplotlib seaborn numpy scipy

# UMAP implementation
pip install umap-learn

# For advanced visualization
pip install plotly  # for 3D interactive plots
```

## Version Information

- **Current version**: 1.0.0
- **Last updated**: 2026-03-08
- **Compatibility**: Python 3.6+, standard proteomics data formats
- **UMAP version**: Requires umap-learn ≥ 0.5.0