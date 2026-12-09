---
name: deg-analysis
description: >
  Identify differentially expressed proteins between two sample groups, with
  a selectable Welch two-sample t-test or limma-style empirical-Bayes moderated
  test, fold-change and adjusted p-value thresholds, and optional volcano / MA
  plots. Use for a straightforward two-group comparison (e.g. control vs.
  treatment) on a log2-transformed intensity matrix. Produces a results table of
  per-protein log2 fold change, p-value, and adjusted p-value.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "deg_results.csv"
  - "*.png"
parameters:
  - name: input
    type: string
    description: Input log2 intensity matrix (CSV, TSV, Excel)
    required: true
  - name: output_dir
    type: string
    description: Output directory for results and plots
    required: true
  - name: group1_samples
    type: string
    description: Sample columns for group 1, space-separated
    required: true
  - name: group2_samples
    type: string
    description: Sample columns for group 2, space-separated
    required: true
  - name: method
    type: enum
    description: Statistical test to use
    values: ["welch", "limma"]
    default: "welch"
  - name: fc_threshold
    type: number
    description: Log2 fold-change significance threshold
    default: "1.0"
  - name: padj_threshold
    type: number
    description: Adjusted p-value significance threshold
    default: "0.05"
  - name: id_columns
    type: string
    description: Identifier (non-sample) columns, space-separated
    default: "Protein Gene"
  - name: create_volcano
    type: boolean
    description: Render a volcano plot
    default: "false"
  - name: create_ma_plot
    type: boolean
    description: Render an MA plot
    default: "false"
  - name: show_column_report
    type: boolean
    description: Print a detected-columns report
    default: "false"
---

# Differential Expression (DEG) Analysis

Compare two groups and identify differentially expressed proteins.

**Script**: `scripts/deg_analysis.py`
**Reference**: `references/deg_analysis.md`, `references/limma_method.md`

## Usage

```bash
python scripts/deg_analysis.py --input log2_data.csv --output_dir deg_results \
  --group1_samples Control1 Control2 Control3 \
  --group2_samples Treatment1 Treatment2 Treatment3 \
  --create_volcano
```

Use the limma-style empirical-Bayes moderated test instead of the default Welch
t-test:

```bash
python scripts/deg_analysis.py --input log2_data.csv --output_dir deg_results \
  --group1_samples Control1 Control2 Control3 \
  --group2_samples Treatment1 Treatment2 Treatment3 \
  --method limma --create_volcano
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Log2 intensity matrix | required |
| `--output_dir` | Output directory | required |
| `--group1_samples` | Group 1 sample columns | required |
| `--group2_samples` | Group 2 sample columns | required |
| `--method` | Test: `welch` t-test or `limma` moderated t-test | `welch` |
| `--fc_threshold` | Log2 fold-change cutoff | `1.0` |
| `--padj_threshold` | Adjusted p-value cutoff | `0.05` |
| `--id_columns` | Identifier columns | `Protein Gene` |
| `--create_volcano` | Render volcano plot | off |
| `--create_ma_plot` | Render MA plot | off |

## Process

1. Detect identifier columns and the two groups of sample columns.
2. Compute per-protein log2 fold change between groups.
3. Test for significance with the selected `--method` (Welch two-sample t-test,
   or limma-style empirical-Bayes moderated t-test that shrinks per-protein
   variances toward a pooled prior), then correct for multiple testing.
4. Flag hits by the fold-change and adjusted p-value thresholds.
5. Write `deg_results.csv` and optional plots.

## Output Files

- `deg_results.csv` — per-protein log2FC, p-value, adjusted p-value, significance.
- `*.png` — volcano / MA plots when requested.

## Notes

- `--method limma` reimplements limma's empirical-Bayes moderation (Smyth 2004)
  for a two-group comparison without requiring R; see
  `references/limma_method.md`. For the full limma pipeline (design matrices,
  contrasts, blocking) use the `limma-differential-expression` skill.
- For 3+ groups or complex designs use `statistical-testing`.
- To re-plot a results table, see `deg-volcano-plot` and `deg-heatmap`.
- Depends on shared helpers in `proteomics-common`.
