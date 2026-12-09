---
name: variant-peptide-search
description: >
  Search an identification/intensity matrix for specific proteins or peptides
  (exact, substring, or regex matching) and report, per sample, whether each
  match was identified (non-NaN, non-zero intensity). With --peptide_search it
  instead scans a peptide-sequence column for a specific mutation/variant motif
  or sequence pattern. Use to answer "was protein/peptide X detected, and in
  which samples?" or to locate peptides carrying a particular variant/mutation
  sequence.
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
    description: Input identification/intensity matrix (CSV/TSV/Excel)
    required: true
  - name: query
    type: string
    description: Comma-separated list of ids/motifs to search for
    required: false
  - name: query_file
    type: string
    description: File with one query per line (combined with --query)
    required: false
  - name: id_column
    type: string
    description: Identifier column to search in id mode
    default: "Protein"
  - name: mode
    type: enum
    description: Matching mode for queries (also controls regex vs literal in peptide search)
    default: "exact"
    values: ["exact", "substring", "regex"]
  - name: sequence_column
    type: string
    description: Peptide sequence column searched in --peptide_search mode
    default: "Peptide"
  - name: peptide_search
    type: boolean
    description: Search the sequence_column for the query motif instead of matching ids
    default: "false"
  - name: output
    type: string
    description: Output CSV of matching rows (with per-sample presence in id mode)
    required: false
---

# Variant / Identification Search

Search an identification matrix for specific proteins or peptides and report
their per-sample presence, or scan peptide sequences for a variant/mutation motif.

**Script**: `scripts/query_identifications.py` (`query_matrix`, `search_peptide_motif`)

## Usage

Check whether proteins were identified and in which samples:

```bash
python scripts/query_identifications.py \
  --input matrix.csv --query TP53,EGFR --id_column Protein --mode exact \
  --output matches.csv
```

Substring search across ids:

```bash
python scripts/query_identifications.py --input matrix.csv \
  --query KRT --mode substring
```

Search peptide sequences for a variant/mutation motif:

```bash
python scripts/query_identifications.py --input peptides.csv \
  --peptide_search --query "VVVGAVGVGK" --sequence_column Peptide
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--input` | Identification/intensity matrix | required |
| `--query` | Comma-separated ids/motifs | one of query/query_file required |
| `--query_file` | File with one query per line | one of query/query_file required |
| `--id_column` | Identifier column (id mode) | `Protein` |
| `--mode` | `exact`, `substring`, or `regex` | `exact` |
| `--sequence_column` | Peptide sequence column (peptide search) | `Peptide` |
| `--peptide_search` | Scan sequences for a motif instead of ids | off |
| `--output` | Output CSV of matches | none |

## Process

**Id mode (default):**

1. Load the matrix and collect queries from `--query` and/or `--query_file`.
2. Match rows in `id_column` using the chosen `--mode` (exact equality,
   escaped-substring `contains`, or regex `contains`).
3. For each matched id, mark it "present" in a sample when that numeric sample
   column is non-NaN and non-zero; non-numeric columns are ignored for presence.
4. Print, per query, the matched id(s) and the samples each is present in
   (`present in k/N samples`), or `NOT FOUND`.
5. Write the matched rows to `--output` if given.

**Peptide search mode (`--peptide_search`):**

1. For each query, scan `sequence_column` for the motif (regex when `--mode regex`,
   otherwise literal escaped substring).
2. Report `FOUND`/`NOT FOUND` and the peptide count per query, de-duplicating the
   combined hits.
3. Write the matching peptide rows to `--output` if given.

## Examples

### Regex search for a family of accessions

```bash
python scripts/query_identifications.py --input matrix.csv \
  --query "^sp\|P0" --mode regex --id_column Protein
```

### Find peptides carrying a specific variant residue stretch

```bash
python scripts/query_identifications.py --input peptides.tsv \
  --peptide_search --mode regex --query "G12[DVC]" --sequence_column Peptide \
  --output variant_peptides.csv
```

## Output Files

- `*.csv` (`--output`) — matched rows. In id mode these are the matching matrix
  rows; in peptide-search mode they are the matching peptide rows.

## Notes

- Presence in id mode requires a numeric sample value that is non-NaN and non-zero;
  matches with no numeric sample columns are reported as matched without presence.
- `--query` and `--query_file` are combined when both are supplied.
- In peptide-search mode, `--mode regex` makes the motif a regular expression;
  any other mode treats it as a literal substring.
