# Venn Diagram Reference

## Overview

This tool creates publication-quality Venn diagrams for visualizing overlaps between protein sets from different experimental groups or conditions. Venn diagrams display unique and shared proteins with scientific journal-level styling, proper scaling, and statistical annotations.

## Algorithm

### Function: `plot_venn_diagram()`

```python
def plot_venn_diagram(protein_sets, set_labels=None,
                     output_file='venn_diagram.png',
                     title='Protein Set Overlap',
                     color_palette='Set2',
                     figsize=(10, 8),
                     show_percentages=True,
                     show_counts=True):
```

### Steps:
1. **Set Preparation**: Convert protein lists to sets, handle identifiers
2. **Overlap Calculation**: Compute intersections between all sets
3. **Diagram Creation**: Generate proportional Venn/Euler diagram
4. **Color Assignment**: Apply scientific color palette
5. **Labeling**: Add set names and overlap counts
6. **Annotation**: Add statistical summaries
7. **Legend**: Include explanation of overlaps

## Mathematical Foundations

### Set Operations:
- **Union**: \( A \cup B \) - Proteins in A or B
- **Intersection**: \( A \cap B \) - Proteins in both A and B
- **Difference**: \( A \setminus B \) - Proteins in A but not B
- **Symmetric Difference**: \( A \triangle B \) - Proteins in exactly one set

### Overlap Statistics:
- **Jaccard Index**: \( J(A,B) = \frac{|A \cap B|}{|A \cup B|} \)
- **Overlap Coefficient**: \( OC(A,B) = \frac{|A \cap B|}{\min(|A|, |B|)} \)
- **Sørensen-Dice**: \( SD(A,B) = \frac{2|A \cap B|}{|A| + |B|} \)

## Diagram Design Principles

### 1. Proportional Scaling
- **Circle areas**: Proportional to set sizes
- **Overlap areas**: Proportional to intersection sizes
- **Euler diagrams**: Accurate area representation
- **Venn diagrams**: Fixed circle positions

### 2. Color Scheme
- **Default palette**: `Set2` (qualitative, colorblind-friendly)
- **Color assignment**: Distinct colors for each set
- **Overlap colors**: Blended or distinct coloring
- **Transparency**: Alpha blending for overlaps

### 3. Labeling Strategy
- **Set labels**: Clear group names
- **Count labels**: Number of proteins in each region
- **Percentage labels**: Relative sizes (optional)
- **Statistical annotations**: Overlap metrics

## Scientific Visualization Standards

### Publication-Quality Features:
- **Proportional areas**: Accurate size representation
- **Color coding**: Distinct, accessible colors
- **Clear labels**: Readable text with proper contrast
- **Statistical annotations**: Relevant overlap metrics
- **Clean layout**: Balanced, uncluttered design

### Default Parameters:
- **Figure size**: 10×8 inches
- **Color palette**: Set2 (qualitative)
- **Labeling**: Both counts and percentages
- **Maximum sets**: 5 for readability
- **Diagram type**: Proportional Euler diagram

## Usage Example

### Input Data Format:
#### Protein Lists:
```python
group1_proteins = ['P12345', 'P67890', 'P13579', 'P24680']
group2_proteins = ['P67890', 'P13579', 'P35791', 'P46802']
group3_proteins = ['P13579', 'P24680', 'P35791', 'P57913']
```

### Command:
```bash
python scripts/venn_diagram.py --set1 proteins_group1.txt --set2 proteins_group2.txt --set3 proteins_group3.txt --output venn_diagram.png
```

### Output Features:
1. **Circles/ellipses**: Proportional to set sizes
2. **Overlap regions**: Colored intersections
3. **Labels**: Set names and protein counts
4. **Statistics**: Overlap coefficients
5. **Legend**: Color-set mapping
6. **Title**: Descriptive diagram title

## Biological Interpretation

### Overlap Analysis:
1. **Unique proteins**: Specific to each condition
   - Potential condition-specific markers
   - Unique biological responses
   - Technical or biological specificity

2. **Shared proteins**: Common across conditions
   - Core proteome components
   - Common stress responses
   - Housekeeping functions

3. **Pairwise overlaps**: Between specific conditions
   - Similar treatment responses
   - Shared pathways or mechanisms
   - Technical consistency

### Statistical Metrics:
- **High Jaccard index**: Substantial overlap
- **Low Jaccard index**: Mostly unique proteins
- **Balanced overlaps**: Similar sharing patterns
- **Skewed overlaps**: One dominant shared set

## Command Line Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--set_files` | List of files containing protein sets | Required |
| `--set_labels` | Labels for each set | Derived from filenames |
| `--color_palette` | Color scheme for sets | `Set2` |
| `--show_percentages` | Display percentage values | `True` |
| `--show_counts` | Display absolute counts | `True` |
| `--diagram_type` | Venn or Euler diagram | `euler` |
| `--alpha` | Transparency for overlap regions | `0.5` |
| `--fontsize` | Label font size | `11` |

## Quality Control Applications

### 1. Experimental Consistency:
- Compare technical replicates
- Assess reproducibility across runs
- Identify consistent protein identifications

### 2. Method Comparison:
- Compare different sample preparation methods
- Evaluate different search engines
- Assess different quantification approaches

### 3. Biological Specificity:
- Identify condition-specific proteins
- Find common responses across treatments
- Discover unique biomarkers

## Best Practices

### 1. Data Preparation:
- **Identifier consistency**: Use same ID system
- **Filtering**: Remove contaminants/decoy if appropriate
- **Normalization**: Ensure comparable detection thresholds
- **Format**: One protein per line in input files

### 2. Parameter Selection:
- **Number of sets**: Limit to 3-4 for clarity
- **Color palette**: Use qualitative palettes for categorical data
- **Labeling**: Include both counts and percentages
- **Diagram type**: Euler for proportional areas

### 3. Interpretation:
- **Context**: Consider experimental design
- **Expectations**: Compare to known biology
- **Magnitude**: Consider total protein numbers
- **Patterns**: Look for systematic sharing

## Statistical Considerations

### 1. Set Size Effects:
- Larger sets have higher chance overlaps
- Normalize by set size for fair comparison
- Consider background proteome size

### 2. Multiple Testing:
- Many possible overlaps to consider
- Statistical significance of overlaps
- Enrichment analysis for shared proteins

### 3. Visualization Limits:
- Venn diagrams limited to 5-6 sets
- Complex overlaps become hard to interpret
- Alternative visualizations for many sets (UpSet plots)

## Advanced Applications

### 1. UpSet Plots Alternative:
- Handle more than 5 sets
- Show all intersection combinations
- Interactive exploration of overlaps

### 2. Time Course Overlaps:
- Track overlap changes over time
- Identify persistent vs transient proteins
- Visualize dynamic protein sets

### 3. Multi-omics Integration:
- Overlap proteomics with transcriptomics
- Compare different data type identifications
- Identify multi-omics consensus sets

### 4. Enrichment Analysis:
- Functional analysis of unique/shared proteins
- Pathway enrichment in overlap regions
- Biological interpretation of patterns

## Alternative: UpSet Plots

For more than 4 sets, UpSet plots are recommended:

### UpSet Plot Features:
- **Matrix view**: Binary membership matrix
- **Bar plots**: Set sizes and intersection sizes
- **Connectivity**: Lines showing set combinations
- **Scalability**: Handle 10+ sets effectively

### When to Use UpSet:
- More than 4 sets to compare
- Complex overlap patterns
- Need to see all intersection combinations
- Quantitative comparison of overlaps

## References

1. Wilkinson, L. (2012). "Exact and Approximate Area-Proportional Circular Venn and Euler Diagrams." IEEE Transactions on Visualization and Computer Graphics.
2. Lex, A., et al. (2014). "UpSet: Visualization of Intersecting Sets." IEEE Transactions on Visualization and Computer Graphics.
3. Chen, H., & Boutros, P. C. (2011). "VennDiagram: a package for the generation of highly-customizable Venn and Euler diagrams in R." BMC Bioinformatics.
4. Conway, J. R., et al. (2017). "UpSetR: an R package for the visualization of intersecting sets and their properties." Bioinformatics.

## Installation Requirements

```bash
# Core dependencies
pip install pandas matplotlib numpy

# For Venn diagrams
pip install matplotlib-venn

# For UpSet plots (alternative)
pip install upsetplot
```

## Version Information

- **Current version**: 1.0.0
- **Last updated**: 2026-03-08
- **Compatibility**: Python 3.6+, standard protein ID formats