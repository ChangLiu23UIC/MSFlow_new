---
name: id-count-summary
description: Count and visualize the number of identified proteins, peptides, and PSMs per sample, then plot a grouped bar chart of those counts. Use when the user wants an identification summary or QC overview of a proteomics run, asks "how many proteins/peptides/PSMs per sample", wants ID numbers tabulated per sample, or wants a bar chart of identification counts with replicates grouped under one sample and shown as a mean with SD error bars. Works with FragPipe combined_protein.tsv / combined_peptide.tsv wide matrices and psm.tsv long tables.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*.csv"
  - "*.png"
  - "*.pdf"
  - "*.svg"
parameters:
  - name: input
    type: string
    description: Input data file (wide intensity matrix, long PSM table, or tidy counts CSV)
  - name: output
    type: string
    description: Output file (tidy counts CSV for counting, image for plotting)
  - name: level
    type: enum
    values: ["protein", "peptide", "psm"]
    description: Identification level to count (count_identifications.py)
  - name: mode
    type: enum
    values: ["matrix", "long"]
    description: Input shape - wide intensity matrix or long PSM table
    default: "matrix"
  - name: id_columns
    type: string
    description: Metadata (non-sample) columns in matrix mode
    default: "Protein Gene"
  - name: run_column
    type: string
    description: Run / spectrum-file column in long mode
    default: "Spectrum File"
  - name: group_regex
    type: string
    description: Optional regex with one capture group to group replicate samples (plot_id_counts.py)
    optional: true
  - name: title
    type: string
    description: Plot title
    default: "Identification Counts per Sample"
---

# Identification Count Summary

Report the number of identified **proteins**, **peptides**, and **PSMs** per
sample, and plot those numbers as a grouped bar chart. When replicates of a
sample are run, they can be grouped under the same sample and shown as a mean
with standard-deviation (SD) error bars.

The skill has two steps:

1. **`scripts/count_identifications.py`** — count identifications per sample and
   write a tidy CSV (`Sample, Level, Count`).
2. **`scripts/plot_id_counts.py`** — read the tidy CSV, optionally group
   replicates, and draw a grouped bar chart (ID # on the y-axis, sample/group on
   the x-axis).

See `references/counting_methods.md` for the exact counting and SD logic.

## Usage

### Step 1 — Count identifications

Count proteins from a wide matrix (FragPipe `combined_protein.tsv`):

```bash
python scripts/count_identifications.py \
  --input combined_protein.tsv --level protein --mode matrix \
  --id_columns Protein Gene --output protein_counts.csv
```

Count peptides from a wide matrix (FragPipe `combined_peptide.tsv`):

```bash
python scripts/count_identifications.py \
  --input combined_peptide.tsv --level peptide --mode matrix \
  --id_columns "Peptide Sequence" "Protein ID" --output peptide_counts.csv
```

Count PSMs from a long PSM table (FragPipe `psm.tsv`):

```bash
python scripts/count_identifications.py \
  --input psm.tsv --level psm --mode long \
  --run_column "Spectrum File" --output psm_counts.csv
```

To plot all three levels on one chart, run the count step once per level and
concatenate the resulting tidy CSVs (they share the `Sample, Level, Count`
schema) before plotting.

### Step 2 — Plot the counts

```bash
python scripts/plot_id_counts.py \
  --input protein_counts.csv --output id_counts_barplot.png \
  --title "Protein Identifications"
```

Group replicates (strip a `_rep<N>` suffix) and show SD error bars:

```bash
python scripts/plot_id_counts.py \
  --input all_counts.csv --output id_counts_grouped.png \
  --group_regex "^(.*?)_rep\d+$" --title "Identifications by Condition"
```

## Parameters

### `count_identifications.py`

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input data file (CSV/TSV/Excel) | Required |
| `--level` | `protein`, `peptide`, or `psm` | Required |
| `--mode` | `matrix` (wide) or `long` | `matrix` |
| `--id_columns` | Metadata (non-sample) columns for matrix mode | `Protein Gene` |
| `--run_column` | Run / spectrum-file column for long mode | `Spectrum File` |
| `--output` | Output tidy counts CSV | Required |

### `plot_id_counts.py`

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Tidy counts CSV (`Sample, Level, Count`) | Required |
| `--output` | Output plot file (PNG, PDF, SVG) | Required |
| `--group_regex` | Regex with one capture group to group replicates | None |
| `--title` | Plot title | `Identification Counts per Sample` |

## Process

1. **Load** the input table (CSV, TSV/TXT, or Excel).
2. **Count** identifications per sample:
   - *matrix mode*: a row counts toward a sample if its value is non-NaN and
     non-zero (`count_from_matrix`).
   - *long mode*: PSMs are the number of rows per run column (`count_psms_long`).
3. **Write** a tidy counts CSV with columns `Sample, Level, Count`.
4. **Group** replicate samples via `--group_regex` (first capture group becomes
   the group; unmatched samples stay as their own group).
5. **Summarize** each (Group, Level) into Mean, SD, and N (`summarize_counts`).
6. **Plot** a grouped bar chart: x = group, bars colored by level, y = mean
   count, with SD error bars where N > 1, saved at 300 DPI.

## Examples

### Example 1: Single-level QC bar chart

```bash
python scripts/count_identifications.py \
  --input combined_protein.tsv --level protein --output protein_counts.csv
python scripts/plot_id_counts.py \
  --input protein_counts.csv --output protein_id_qc.png
```

### Example 2: Replicates grouped with SD error bars

```bash
python scripts/count_identifications.py \
  --input combined_protein.tsv --level protein --output protein_counts.csv
python scripts/plot_id_counts.py \
  --input protein_counts.csv --output protein_id_grouped.png \
  --group_regex "^(.*?)_rep\d+$" --title "Protein IDs by Condition"
```

### Example 3: Proteins, peptides, and PSMs together

```bash
python scripts/count_identifications.py --input combined_protein.tsv \
  --level protein --output prot.csv
python scripts/count_identifications.py --input combined_peptide.tsv \
  --level peptide --id_columns "Peptide Sequence" "Protein ID" --output pept.csv
python scripts/count_identifications.py --input psm.tsv \
  --level psm --mode long --run_column "Spectrum File" --output psm.csv
# concatenate prot.csv + pept.csv + psm.csv (same header) into all_counts.csv
python scripts/plot_id_counts.py --input all_counts.csv \
  --output id_summary.png --group_regex "^(.*?)_rep\d+$"
```

## Output Files

- **Tidy counts CSV** (`count_identifications.py`): columns `Sample, Level,
  Count`, one row per sample/level. This is the input for the plot step.
- **Bar chart image** (`plot_id_counts.py`): grouped bar chart at 300 DPI in
  PNG, PDF, or SVG depending on the output extension.

## Input Format

### Wide intensity matrix (matrix mode)

Used for **proteins** and **peptides**, e.g. FragPipe `combined_protein.tsv` or
`combined_peptide.tsv`. Metadata columns plus one numeric column per sample:

```
Protein   Gene    Ctrl_rep1   Ctrl_rep2   Treat_rep1   Treat_rep2
P12345    TP53    10.5        11.2        0            12.3
P67890    MYC     0           15.7        8.2          0
```

A cell counts as identified when it is non-NaN and non-zero. Use `--id_columns`
to name the metadata columns; everything else is treated as a sample.

### Long PSM table (long mode)

Used for **PSMs**, e.g. FragPipe `psm.tsv`. One row per matched spectrum:

```
Spectrum                       Peptide         Spectrum File
sample1.00123.00123.2          ELVISLIVES      Ctrl_rep1.mzML
sample1.00456.00456.3          PEPTIDEK        Ctrl_rep1.mzML
```

PSM counts are the number of rows grouped by `--run_column` (default
`Spectrum File`).

## Notes

- Zeros and NaNs are treated equally as "not identified" in matrix mode; this
  cannot distinguish a true absence from a value below the detection limit.
- Remove decoys and contaminants before counting for target-only numbers.
- SD error bars are only drawn for groups with more than one replicate (N > 1);
  single-replicate groups report SD as 0 and omit the error bar.
- All counting/plotting logic is exposed as importable pure functions:
  `count_from_matrix`, `count_psms_long`, `assign_groups`, `summarize_counts`,
  and `plot_counts`.
