---
name: targeted-protein-quant
description: >
  Compare the abundance of one named protein or peptide across sample groups
  from an ion-intensity matrix. Extracts the target's intensity in each sample,
  groups the samples, runs an appropriate significance test (independent
  two-sample t-test for two groups, one-way ANOVA for three or more), and draws
  an annotated box plot with jittered points and the p-value. Use when the user
  wants to know whether a specific protein/peptide changes between conditions
  (e.g. "is TP53 higher in treated vs control?") rather than a genome-wide DEG
  scan.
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
  - "*.json"
parameters:
  - name: input
    type: string
    description: Input intensity matrix (CSV/TSV/Excel)
    required: true
  - name: target
    type: string
    description: Target identifier to compare (matched exactly against id_column)
    required: true
  - name: id_column
    type: string
    description: Column holding identifiers
    default: "Protein"
  - name: group_dict
    type: string
    description: 'JSON map of group name -> list of sample columns, e.g. {"A":["S1","S2"],"B":["S3","S4"]}'
    required: true
  - name: output
    type: string
    description: Output box plot image (PNG/PDF/SVG)
    required: false
  - name: stats_output
    type: string
    description: Output JSON file with the test results (test, statistic, p-value, group means)
    required: false
---

# Targeted Protein/Peptide Abundance Comparison

Compare the abundance of a single named protein or peptide across sample groups
based on ion intensity, with a box plot and a significance test.

**Script**: `scripts/abundance_comparison.py` (`extract_target`, `compare_groups`, `plot_box`)

## Usage

```bash
python scripts/abundance_comparison.py \
  --input intensities.csv --target TP53 \
  --group_dict '{"Ctrl":["C1","C2","C3"],"Trt":["T1","T2","T3"]}' \
  --output tp53_box.png --stats_output tp53_stats.json
```

Three-group comparison (uses one-way ANOVA automatically):

```bash
python scripts/abundance_comparison.py --input intensities.csv \
  --target "sp|P04637|P53_HUMAN" --id_column Protein \
  --group_dict '{"A":["a1","a2"],"B":["b1","b2"],"C":["c1","c2"]}' \
  --output target_box.png
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input intensity matrix | required |
| `--target` | Identifier to compare (exact match) | required |
| `--id_column` | Identifier column | `Protein` |
| `--group_dict` | JSON map of group -> sample columns | required |
| `--output` | Output box plot image | none |
| `--stats_output` | Output JSON of test results | none |

## Process

1. Load the matrix by file extension.
2. Parse `--group_dict` JSON to learn the group -> sample-column mapping.
3. Extract the target row by exact match on `id_column` and read its intensity in
   each listed sample (first matching row is used).
4. Group the per-sample intensities and choose a test: independent two-sample
   t-test (Welch, `equal_var=False`) for two groups, one-way ANOVA for three or
   more. NaN/missing values are dropped before testing.
5. Print the test name, statistic, p-value, and per-group means.
6. Draw a box plot (outliers hidden) with jittered scatter points and the p-value
   annotated; save to `--output` if given.
7. Write the result dict to `--stats_output` JSON if requested.

## Examples

### Two groups with a saved stats file

```bash
python scripts/abundance_comparison.py --input data.csv --target ALB \
  --group_dict '{"WT":["w1","w2","w3"],"KO":["k1","k2","k3"]}' \
  --output alb_box.png --stats_output alb.json
```

## Output Files

- `*.png` / `*.pdf` / `*.svg` (`--output`) — box plot of the target across groups.
- `*.json` (`--stats_output`) — `{test, n_groups, statistic, p_value, group_means}`.

## Notes

- The target must match exactly (string equality) against `id_column`; for
  substring/regex lookups across many ids use the `variant-peptide-search` skill.
- At least two groups are required; the test is chosen automatically by group
  count (t-test for 2, one-way ANOVA for 3+).
- Sample columns are taken only from those listed in `--group_dict`.
