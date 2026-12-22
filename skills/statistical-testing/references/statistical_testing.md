# Statistical Testing Reference

> This page describes the automatic test selection (`--test auto`, the default).
> A named test (`--test student`, `welch`, `paired_t`, `mann_whitney`,
> `wilcoxon_signed_rank`, `anova`, `kruskal`, `rm_anova`, `friedman`), `--paired`,
> `--alternative`, post hoc comparisons and the full list of output columns and
> file names are described in `../SKILL.md`, which is the current reference.

## Overview

Comprehensive statistical testing for proteomics data with automatic test selection based on data assumptions. The system checks for normality and equal variance, then chooses the appropriate parametric or non-parametric test.

## Algorithm

### Function: `calculate_statistics()`

```python
def calculate_statistics(df, group_dict, id_columns=['Protein', 'Gene']):
    # For each protein (row):
    # 1. Extract data for each group
    # 2. Check assumptions:
    #    - Normality (Shapiro-Wilk test, n≥3)
    #    - Equal variance (Levene's test)
    # 3. Select appropriate test:
    #    - 2 groups, normal, equal var: Student t-test
    #    - 2 groups, normal, unequal var: Welch t-test
    #    - 2 groups, non-normal: Mann-Whitney U
    #    - >2 groups, normal, equal var: One-way ANOVA
    #    - >2 groups, non-normal: Kruskal-Wallis
    # 4. Return p-value and test used
```

### Test Selection Logic:

```
Number of Groups = 2:
  ┌─ Normal? ──┬─ Equal Variance? ──┬─ Test
  │            │ Yes                │ Student t-test
  │            │ No                 │ Welch t-test
  │            │
  └─ Non-normal                    │ Mann-Whitney U

Number of Groups > 2:
  ┌─ Normal? ──┬─ Equal Variance? ──┬─ Test
  │            │ Yes                │ One-way ANOVA
  │            │ No                 │ Kruskal-Wallis
  │            │
  └─ Non-normal                    │ Kruskal-Wallis
```

## Statistical Tests

### Parametric Tests (Assume Normality)

#### 1. Student t-test
- **When**: 2 groups, normal distribution, equal variances
- **Assumptions**: Independence, normality, equal variance
- **Formula**:
\[
t = \frac{\bar{X}_1 - \bar{X}_2}{s_p \sqrt{\frac{1}{n_1} + \frac{1}{n_2}}}
\]
where \( s_p \) is pooled standard deviation

#### 2. Welch t-test
- **When**: 2 groups, normal distribution, unequal variances
- **Assumptions**: Independence, normality
- **Advantage**: More robust to unequal variances
- **Formula**: Uses separate variance estimates

#### 3. One-way ANOVA
- **When**: 3+ groups, normal distribution, equal variances
- **Purpose**: Test if any group means are different
- **Follow-up**: Post-hoc tests needed to identify which groups differ

### Non-parametric Tests (No Normality Assumption)

#### 1. Mann-Whitney U Test
- **When**: 2 groups, non-normal distribution
- **Principle**: Compare rank sums instead of means
- **Assumptions**: Independent observations, ordinal data

#### 2. Kruskal-Wallis Test
- **When**: 3+ groups, non-normal distribution
- **Extension**: Multi-group version of Mann-Whitney
- **Follow-up**: Dunn's test for post-hoc comparisons

## Assumption Checking

### 1. Normality Test (Shapiro-Wilk)
- **Purpose**: Test if data follows normal distribution
- **Sample size**: Requires n ≥ 3 (more reliable with n ≥ 20)
- **Interpretation**: p < 0.05 → reject normality
- **Limitation**: Sensitive to sample size, conservative

### 2. Equal Variance Test (Levene's Test)
- **Purpose**: Test if groups have equal variances
- **Robustness**: Less sensitive to non-normality than Bartlett's
- **Interpretation**: p < 0.05 → reject equal variance
- **Applied only**: After confirming normality

## Multiple Testing Correction

### Methods Available:
1. **`fdr_bh`**: Benjamini-Hochberg FDR (default)
   - Controls false discovery rate
   - Less conservative than family-wise methods

2. **`bonferroni`**: Bonferroni correction
   - Controls family-wise error rate
   - Very conservative, may miss true positives

3. **`holm`**: Holm-Bonferroni method
   - Step-down procedure, less conservative than Bonferroni

4. **`fdr_by`**: Benjamini-Yekutieli FDR
   - More conservative than BH, works under dependency

5. **`none`**: No correction
   - For exploratory analysis only

## Usage Example

### Input Data:
```
Protein    Gene    WT1   WT2   WT3   KO1   KO2   KO3   Mut1  Mut2  Mut3
P12345     GENE1   10.5  11.2  10.8  25.1  24.8  26.3  15.2  14.9  16.1
P67890     GENE2   15.3  14.9  15.7  8.2   7.9   8.5   12.1  11.8  12.5
```

### Group Dictionary (JSON):
```json
{
  "WT": ["WT1", "WT2", "WT3"],
  "KO": ["KO1", "KO2", "KO3"],
  "Mut": ["Mut1", "Mut2", "Mut3"]
}
```

### Command:
```bash
python scripts/statistical_testing.py --input data.csv --output_dir stats_results \
  --group_dict '{"WT": ["WT1", "WT2", "WT3"], "KO": ["KO1", "KO2", "KO3"], "Mut": ["Mut1", "Mut2", "Mut3"]}'
```

### Output Results:
```
Protein    Gene    p_value    test_used          p_adjusted
P12345     GENE1   0.0001     One-way ANOVA     0.001
P67890     GENE2   0.003      Kruskal-Wallis    0.025
```

## Command Line Usage

```bash
# Basic statistical testing
python scripts/statistical_testing.py --input data.csv --output_dir results \
  --group_dict '{"Control": ["C1", "C2", "C3"], "Treatment": ["T1", "T2", "T3"]}'

# From JSON file
python scripts/statistical_testing.py --input data.csv --output_dir results \
  --group_dict groups.json

# With group statistics
python scripts/statistical_testing.py --input data.csv --output_dir results \
  --group_dict '{"A": ["A1", "A2"], "B": ["B1", "B2", "B3"]}' \
  --calculate_group_stats

# Different correction method
python scripts/statistical_testing.py --input data.csv --output_dir results \
  --group_dict '{"Group1": ["S1", "S2"], "Group2": ["S3", "S4"]}' \
  --correction_method bonferroni

# Custom ID columns
python scripts/statistical_testing.py --input data.tsv --output_dir results \
  --group_dict '{"Exp1": ["E1", "E2"], "Exp2": ["F1", "F2"]}' \
  --id_columns Protein Accession
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input file path (CSV, TSV, Excel) | Required |
| `--output_dir` | Output directory for results | Required |
| `--group_dict` | Group dictionary (JSON string or file) | Required |
| `--id_columns` | Identifier column names | `['Protein', 'Gene']` |
| `--correction_method` | Multiple testing correction | `fdr_bh` |
| `--calculate_group_stats` | Calculate group statistics | `False` |

## Output Files

### Generated Files:
1. **`statistical_test_results.csv`**: Test results for each protein
2. **`testing_summary.json`**: Summary statistics and test distribution
3. **`group_dictionary.json`**: Copy of input group dictionary
4. **`group_statistics.csv`**: Descriptive stats per group (if requested)

### Results Columns:
- `Protein`, `Gene`: Identifiers
- `p_value`: Raw p-value from selected test
- `test_used`: Name of statistical test applied
- `p_adjusted`: Multiple testing corrected p-value

### Group Statistics (if requested):
- `{group}_mean`: Group mean expression
- `{group}_median`: Group median expression
- `{group}_std`: Group standard deviation
- `{group}_cv`: Coefficient of variation (std/mean)
- `{group}_n`: Number of non-missing values

## Best Practices

### Before Statistical Testing:
1. **Check data quality**: Remove proteins with too many missing values
2. **Normalize data**: Apply appropriate normalization
3. **Log transform**: For intensity data (if not already done)
4. **Consider imputation**: Handle missing values appropriately

### Group Design:
1. **Balanced design**: Equal sample sizes per group ideal
2. **Minimum replicates**: At least 3 per group recommended
3. **Clear grouping**: Well-defined experimental conditions
4. **Avoid confounding**: Control for batch effects if present

### Interpretation:
1. **Consider test used**: Different tests have different assumptions
2. **Check p-values**: Both raw and adjusted
3. **Look at effect sizes**: Statistical vs. biological significance
4. **Validate findings**: Independent validation if possible

## Limitations

### 1. Sample Size
- Small n reduces power of normality tests
- Minimum 3 samples per group for reliable testing
- Consider power analysis for study design

### 2. Multiple Testing
- Thousands of tests increase false positives
- FDR control helps but may miss true positives
- Consider less stringent thresholds for exploratory analysis

### 3. Assumption Testing
- Normality tests underpowered with small n
- May default to non-parametric unnecessarily
- Consider visual checks (QQ plots, histograms)

### 4. Post-hoc Testing
- ANOVA/Kruskal-Wallis only tell if differences exist
- `--posthoc tukey`, `--posthoc dunnett --control_group <name>` or `--posthoc dunn`
  give the pairwise comparisons (see SKILL.md)

## Advanced Applications

### 1. Time Series Analysis
- Repeated measures ANOVA for longitudinal data
- Mixed effects models for complex designs
- Consider temporal correlation structure

### 2. Multi-factor Designs
- Two-way or multi-way ANOVA
- Interaction effects between factors
- Requires balanced design and sufficient replication

### 3. Covariate Adjustment
- ANCOVA for adjusting for continuous covariates
- Linear models with multiple predictors
- Requires careful model specification

### 4. Non-linear Relationships
- Consider non-parametric regression
- Smoothing splines or generalized additive models
- For complex dose-response relationships

## References

1. Shapiro, S. S., & Wilk, M. B. (1965). "An analysis of variance test for normality (complete samples)." Biometrika.
2. Levene, H. (1960). "Robust tests for equality of variances." Contributions to Probability and Statistics.
3. Welch, B. L. (1947). "The generalization of 'Student's' problem when several different population variances are involved." Biometrika.
4. Kruskal, W. H., & Wallis, W. A. (1952). "Use of ranks in one-criterion variance analysis." Journal of the American Statistical Association.
5. Benjamini, Y., & Hochberg, Y. (1995). "Controlling the false discovery rate: a practical and powerful approach to multiple testing." Journal of the Royal Statistical Society.