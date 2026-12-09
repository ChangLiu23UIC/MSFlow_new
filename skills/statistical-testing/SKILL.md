---
name: statistical-testing
description: >
  Run comprehensive statistical testing across two or more sample groups with
  automatic test selection (t-test, one-way ANOVA, or non-parametric
  equivalents) and multiple-testing correction. Use for multi-group designs or
  when you want assumption-aware test selection rather than a simple two-group
  comparison. Groups are supplied as a JSON dictionary mapping group name to its
  sample columns.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "statistical_test_results.csv"
  - "*.json"
parameters:
  - name: input
    type: string
    description: Input log2 intensity matrix (CSV, TSV, Excel)
    required: true
  - name: output_dir
    type: string
    description: Output directory for results
    required: true
  - name: group_dict
    type: string
    description: JSON mapping of group name to its sample columns
    required: true
  - name: correction_method
    type: enum
    values: ["fdr_bh", "bonferroni", "holm", "fdr_by", "none"]
    description: Multiple-testing correction method
    default: "fdr_bh"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: calculate_group_stats
    type: boolean
    description: Also write per-group descriptive statistics
    default: "false"
  - name: show_column_report
    type: boolean
    description: Print a detected-columns report
    default: "false"
---

# Comprehensive Statistical Testing

Automatic test selection with assumption checking and multiple-testing
correction across any number of groups.

**Script**: `scripts/statistical_testing.py`
**Reference**: `references/statistical_testing.md`

## Usage

```bash
python scripts/statistical_testing.py --input log2_data.csv --output_dir stats \
  --group_dict '{"WT": ["WT1", "WT2"], "KO": ["KO1", "KO2"], "Mut": ["M1", "M2"]}' \
  --calculate_group_stats
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Log2 intensity matrix | required |
| `--output_dir` | Output directory | required |
| `--group_dict` | JSON group → sample-columns map | required |
| `--correction_method` | Multiple-testing correction | `fdr_bh` |
| `--id_columns` | Identifier columns | `Protein Gene` |
| `--calculate_group_stats` | Write descriptive stats | off |

## Process

1. Parse the group dictionary and detect identifier columns.
2. Check assumptions (normality, variance) per protein.
3. Select an appropriate test: t-test (2 groups), one-way ANOVA (3+), or a
   non-parametric equivalent when assumptions fail.
4. Apply multiple-testing correction.
5. Write `statistical_test_results.csv` (and optional group stats / JSON).

## Output Files

- `statistical_test_results.csv` — test statistic, p-value, adjusted p-value.
- `*.json` — run summary / descriptive statistics.

## Notes

- For a simple two-group comparison, `deg-analysis` is more direct.
- Depends on shared helpers in `proteomics-common`.
