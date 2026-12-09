---
name: shared-unique-proteins
description: Identify shared and unique proteins across samples or experimental groups from a proteomics results matrix and visualize them with a Venn diagram. Use when the user wants to know which proteins are common to all conditions, which are specific to one condition, and to export membership lists plus a Venn (2-3 groups) or category bar chart (1 or >3 groups).
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "membership_table.csv"
  - "summary_counts.csv"
  - "venn.png"
parameters:
  - name: input
    type: string
    description: Input proteomics results matrix (CSV/TSV/Excel) with identifier and sample columns.
    required: true
  - name: id_columns
    type: string
    description: Identifier (non-sample) column names. All other columns are treated as samples.
    default: "Protein Gene"
  - name: group_regex
    type: string
    description: Optional regex whose first capture group maps sample column names to groups; samples sharing a group are unioned. Omit to treat each sample column as its own group.
    required: false
  - name: output_dir
    type: string
    description: Directory where membership_table.csv, summary_counts.csv, and venn.png are written.
    required: true
---

# Shared and Unique Proteins

Identify shared and unique proteins identified in each sample (or experimental
group) and visualize them with a Venn diagram. This skill derives the protein
sets directly from a quantitative results matrix, classifies every protein as
unique or shared, exports membership and summary tables, and renders the figure.

## Usage

```bash
python scripts/protein_sets.py \
  --input search_results.csv \
  --id_columns Protein Gene \
  --output_dir results/shared_unique
```

Group replicates into conditions with a regex (first capture group is the group):

```bash
python scripts/protein_sets.py \
  --input search_results.csv \
  --id_columns Protein Gene \
  --group_regex '^(\w+?)_' \
  --output_dir results/shared_unique
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Input results matrix (CSV/TSV/Excel) | Required |
| `--id_columns` | Identifier (non-sample) columns | `Protein Gene` |
| `--group_regex` | Regex; first capture group maps samples to groups | None (per-column) |
| `--output_dir` | Output directory | Required |

## Process

1. **Load** the results matrix (`load_data` handles CSV/TSV/TXT/Excel).
2. **Build sets** (`build_sets`): every non-identifier column is a sample; a
   protein joins a sample's set when its value is non-NaN and non-zero. With
   `--group_regex`, samples sharing a first capture group are unioned.
3. **Classify** (`membership_table`): one row per protein with a 1/0 column per
   group, `n_groups`, and `category` (`unique:<group>`, `shared:all`, or
   `shared:partial`).
4. **Summarize** (`summary_counts`): per-group total, unique count, and the
   count shared by all groups.
5. **Visualize** (`draw_venn`): a 2-/3-circle Venn with region counts for 2 or 3
   groups, otherwise a category-count bar chart. Saved at 300 DPI.

## Definition of "Identified"

A protein is identified in a sample when its value is both **non-NaN** and
**non-zero**. See `references/set_analysis.md` for full details on set
construction and category definitions.

## Examples

### Per-sample overlap (3 samples → Venn)

```bash
python scripts/protein_sets.py --input three_samples.csv --output_dir out/
```

### Condition-level overlap by grouping replicates

```bash
python scripts/protein_sets.py --input replicates.tsv \
  --group_regex '^([A-Za-z]+)' --output_dir out/
```

### Many groups (falls back to bar chart)

```bash
python scripts/protein_sets.py --input eight_samples.xlsx --output_dir out/
```

## Output Files

| File | Description |
|------|-------------|
| `membership_table.csv` | One row per protein; 1/0 per group, `n_groups`, `category` |
| `summary_counts.csv` | Per-group `total`, `unique`, and `shared_all` counts |
| `venn.png` | 2-/3-circle Venn with region counts, or category bar chart fallback |

## Notes

- Sample columns are inferred as every column not listed in `--id_columns`.
- Protein labels are built by joining the available identifier columns with `|`
  (e.g. `P12345|TP53`) so they stay unique.
- Venn diagrams are drawn with plain matplotlib `Circle` patches (no extra
  dependencies). For more than 3 groups a Venn is unreadable, so a bar chart of
  category counts is produced instead; consider an UpSet plot for many groups.
- Relationship to `proteomics-plotting`: that skill's generic `venn_diagram`
  script takes already-prepared protein **lists** (one file per set). This skill
  is upstream — it **derives the sets from a results matrix**, exports the
  membership lists, and then renders the Venn. Use this when starting from a
  quantitative matrix; use the generic venn when you already have plain lists.
