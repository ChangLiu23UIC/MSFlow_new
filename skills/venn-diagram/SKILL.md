---
name: venn-diagram
description: Render a generic set-based Venn diagram from pre-made identifier sets (one identifier list file per group). Use when the user already has plain lists of identifiers (e.g. one .txt file of protein/gene IDs per condition) and wants a 2- or 3-circle Venn with region counts, optionally exporting a per-identifier membership CSV. For more than 3 sets it falls back to a bar chart of set sizes and pairwise intersections.
inputs:
  - "*.txt"
  - "*.csv"
outputs:
  - "venn_diagram.png"
  - "membership.csv"
parameters:
  - name: set1
    type: string
    description: First identifier list file (one identifier per line; blanks and '#' comments ignored).
    required: true
  - name: set2
    type: string
    description: Second identifier list file.
    required: true
  - name: set3
    type: string
    description: Optional third identifier list file.
    required: false
  - name: labels
    type: string
    description: Optional names for the sets (space separated). Defaults to file basenames.
    required: false
  - name: output
    type: string
    description: Output PNG path for the diagram.
    required: true
  - name: membership_output
    type: string
    description: Optional output CSV path for the per-identifier membership table.
    required: false
  - name: title
    type: string
    description: Diagram title.
    default: "Venn Diagram"
---

# Venn Diagram

Render a Venn diagram from pre-made identifier sets. Each set is supplied as a
text file with one identifier per line. The skill computes every intersection
region, draws a 2- or 3-circle Venn with the region counts annotated, and can
export a per-identifier membership table. For more than three sets a true Venn
cannot be drawn, so a bar chart of set sizes and pairwise intersections is
produced instead.

## Usage

```bash
python scripts/venn_diagram.py \
  --set1 group1.txt \
  --set2 group2.txt \
  --set3 group3.txt \
  --labels Control Treated Recovered \
  --output venn_diagram.png \
  --membership_output membership.csv \
  --title "Protein Set Overlap"
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--set1` | First identifier list file (one id/line) | Required |
| `--set2` | Second identifier list file | Required |
| `--set3` | Optional third identifier list file | None |
| `--labels` | Names for the sets (space separated) | Derived from filenames |
| `--output` | Output PNG path | Required |
| `--membership_output` | Optional membership CSV path | None |
| `--title` | Diagram title | `Venn Diagram` |

## Process

1. **Read sets** (`read_set`): one identifier per line; whitespace stripped and
   blank lines or `#` comment lines ignored. Returns a Python `set`.
2. **Compute regions** (`compute_regions`): for n sets, counts every one of the
   `2^n - 1` membership combinations (e.g. `A`, `B`, `A & B`).
3. **Draw** (`draw_venn`): overlapping `Circle` patches with each region's count
   for 2 or 3 sets; a bar-chart fallback for more than 3 sets. Saved at 300 DPI.
4. **Export membership** (`export_membership`, optional): one row per unique
   identifier with a 0/1 column per set plus a `category` column.

## Examples

### Two sets

```bash
python scripts/venn_diagram.py --set1 a.txt --set2 b.txt --output venn.png
```

### Three sets with custom labels and membership export

```bash
python scripts/venn_diagram.py \
  --set1 a.txt --set2 b.txt --set3 c.txt \
  --labels Control Treated Recovered \
  --output venn.png --membership_output membership.csv
```

### More than three sets (bar-chart fallback)

When a fourth (or further) set is supplied via additional inputs, a true Venn is
not drawn; instead a bar chart of set sizes and pairwise intersections is saved.

## Output Files

| File | Description |
|------|-------------|
| `venn_diagram.png` | 2-/3-circle Venn with region counts, or bar-chart fallback for >3 sets |
| `membership.csv` | One row per identifier; 0/1 per set plus a `category` column (optional) |

## Notes

- Venn diagrams are drawn with plain matplotlib `Circle` patches; no extra
  dependencies (no `matplotlib_venn`). For more than 3 sets a Venn is unreadable,
  so a bar chart is produced instead; consider an UpSet plot for many groups.
- This is the **generic** set-based Venn: it renders sets you already have as
  plain identifier lists (one file per set). It does **not** derive sets from a
  data matrix.
- Relationship to `shared-unique-proteins`: that skill is upstream — it
  **derives** the protein sets from a quantitative results matrix, classifies
  each protein, exports membership lists, and then renders the Venn. Use this
  `venn-diagram` skill when you already have plain identifier lists; use
  `shared-unique-proteins` when you are starting from a results matrix.
