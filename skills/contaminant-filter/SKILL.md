---
name: contaminant-filter
description: >
  Remove cRAP / contaminant and decoy protein sequences (CON__, Keratin,
  REV_/DECOY_, and "cRAP"/"contam" matches) from a results/expression matrix
  before differential expression. This is the SOP's first DEG action: a
  preprocessing step that should be run ahead of both the deg-analysis and
  limma-differential-expression skills so contaminants do not distort
  normalization, fold-change estimates, or volcano plots. Use whenever a
  protein/peptide matrix needs cleaning of common lab contaminants (keratins,
  trypsin, BSA) or leftover decoy rows before statistical comparison.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*.csv"
parameters:
  - name: input
    type: string
    description: Expression/results matrix (CSV/TSV/Excel)
    required: true
  - name: output
    type: string
    description: Output CSV for the cleaned (contaminant-free) matrix
    required: true
  - name: id_columns
    type: string
    description: Identifier columns to scan for contaminant patterns (space-separated)
    default: "Protein Gene"
  - name: description_column
    type: string
    description: Optional description/header column to scan in addition to id_columns (ignored if absent)
    default: "Description"
  - name: patterns
    type: string
    description: Override the default contaminant patterns (space-separated). Defaults to cRAP/contam/CON__/Keratin/REV_/DECOY_
    required: false
  - name: removed_output
    type: string
    description: Optional CSV to write the removed contaminant rows for auditing
    required: false
---

# Contaminant (cRAP) Filter

Remove cRAP / contaminant and decoy proteins from a proteomics results matrix
before differential expression. This is the first action in the DEG SOP: it drops
rows whose identifier or description columns match a set of contaminant/decoy
patterns and reports how many rows were removed.

**Script**: `scripts/filter_contaminants.py` (`filter_crap`)
**Reference**: `references/crap_filtering.md`

## Usage

```bash
python scripts/filter_contaminants.py \
  --input expr.csv --output expr_clean.csv
```

Scan extra columns and keep an audit trail of removed rows:

```bash
python scripts/filter_contaminants.py --input expr.csv \
  --id_columns Protein Gene --description_column Description \
  --output expr_clean.csv --removed_output expr_removed.csv
```

Override the contaminant patterns:

```bash
python scripts/filter_contaminants.py --input expr.csv --output clean.csv \
  --patterns cRAP contam CON__ Keratin REV_ DECOY_ sp_HUMAN_TRYP
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Expression/results matrix (CSV/TSV/Excel) | required |
| `--output` | Output CSV for cleaned data | required |
| `--id_columns` | Identifier columns to scan | `Protein Gene` |
| `--description_column` | Optional header/description column to scan | `Description` |
| `--patterns` | Override default contaminant patterns | cRAP/contam/CON__/Keratin/REV_/DECOY_ |
| `--removed_output` | CSV of removed contaminant rows | none |

## Process

1. Load the matrix (CSV/TSV/Excel) by file extension.
2. Build the set of columns to scan: the supplied `id_columns` plus the
   `description_column` if present in the data.
3. Flag any row whose scanned columns contain one of the patterns
   (case-insensitive substring match, not regex).
4. Split into `clean_df` (kept) and `removed_df` (dropped); the counts always
   satisfy `len(clean) + len(removed) == len(input)`.
5. Write the cleaned matrix to `--output`, and the removed rows to
   `--removed_output` if requested.

## Examples

### Standard preprocessing before limma

```bash
python scripts/filter_contaminants.py --input raw.csv --output clean.csv \
  --removed_output removed.csv
```

Then feed `clean.csv` to the `limma-differential-expression` or `deg-analysis`
skill.

## Output Files

- `*.csv` (`--output`) — matrix with contaminant/decoy rows removed.
- `*.csv` (`--removed_output`) — the dropped contaminant rows, for auditing.

## Notes

- Default patterns are `cRAP`, `contam`, `CON__`, `Keratin`, `REV_`, `DECOY_`,
  matched as case-insensitive substrings. See `references/crap_filtering.md`.
- This is a standalone preprocessing step usable ahead of both the `deg-analysis`
  and `limma-differential-expression` skills.
- Decoy rows (`REV_`, `DECOY_`) are usually removed during FDR control; filtering
  them again here is harmless and guards against leftovers.
- If contaminants were already removed upstream this step is a no-op (zero rows
  removed) and acts as a safety check.
- Always review `--removed_output` to confirm no genuine protein of interest
  shares a substring with a contaminant pattern.
