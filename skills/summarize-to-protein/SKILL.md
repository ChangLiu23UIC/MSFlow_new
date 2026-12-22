---
name: summarize-to-protein
description: >
  Summarise a peptide, precursor, transition or PSM intensity table to one row per protein (or per
  site): sum of peptide intensities, mean, median, maximum, Top3 / TopN (Hi3, mean of the N most
  intense peptides), Tukey median polish, iBAQ (summed intensity divided by the number of
  theoretical tryptic peptides, counted from a FASTA or read from a column), riBAQ and iBAQ mass
  fraction. Use when a paper says protein abundance was calculated from its peptides, from unique
  or unmodified peptides only, from at least N peptides, when charge states or transitions were
  summed to a peptide, when precursors were collapsed to phosphosites, or when homologous proteins
  were added into one row.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.fasta"
  - "*.fa"
outputs:
  - "protein_summary.csv"
parameters:
  - name: input
    type: string
    description: Peptide, precursor or PSM table. Wide (one numeric column per sample) or long (one row per peptide and sample, see sample_column and value_column)
    required: true
  - name: output
    type: string
    description: Output table, one row per protein or site (CSV)
    required: true
  - name: input_fasta
    type: string
    description: FASTA with the protein sequences. Needed for method ibaq (unless theoretical_peptides_column is given) and for ibaq_fraction mass
  - name: method
    type: enum
    values: ["sum", "mean", "median", "max", "topn", "median_polish", "ibaq", "best_row"]
    description: How the peptides of a protein become one value per sample. topn is Top3/Hi3, best_row keeps the row with the fewest missing values and then the highest intensity
    default: "sum"
  - name: by
    type: string
    description: Column or columns that define one output row, space-separated. "Protein" for proteins, "Protein Site" for sites, "Protein Peptide" to sum charge states or transitions to peptides
    default: "Protein"
  - name: peptide_column
    type: string
    description: Column with the peptide sequence (used to merge rows of the same peptide, to count peptides and to find shared or modified peptides)
    default: "Peptide"
  - name: sample_columns
    type: string
    description: Sample columns, space- or comma-separated. Default is every numeric column that is not an identifier
  - name: keep_columns
    type: string
    description: Other columns to carry into the output, space-separated (first value of each row group)
    default: "Gene"
  - name: sample_column
    type: string
    description: For a long table, the column with the sample or run name
  - name: value_column
    type: string
    description: For a long table, the column with the intensity
  - name: peptide_collapse
    type: enum
    values: ["sum", "max", "none"]
    description: What to do first with several rows of the same peptide in a protein (charge states, transitions, repeated PSMs). none treats every row as a peptide of its own
    default: "sum"
  - name: top_n
    type: integer
    description: N for method topn
    default: "3"
  - name: topn_same_peptides
    type: boolean
    description: For topn, pick the N peptides that are highest on average and use the same ones in every sample (default picks the N highest in each sample)
    default: "false"
  - name: topn_strict
    type: boolean
    description: For topn, leave a sample empty when it has fewer than N peptides with a value (default averages the ones there are)
    default: "false"
  - name: unique_only
    type: boolean
    description: Use only peptides that belong to one protein (drops peptides listed under several proteins or with a protein cell that names several)
    default: "false"
  - name: unmodified_only
    type: boolean
    description: Use only unmodified peptides (sequence of plain capital letters, and an empty modification_column if one is named)
    default: "false"
  - name: modification_column
    type: string
    description: Column that is empty for unmodified peptides, for unmodified_only
  - name: min_peptides
    type: integer
    description: Leave out proteins with fewer peptides than this
    default: "1"
  - name: enzyme
    type: enum
    values: ["trypsin_p", "trypsin", "lysc"]
    description: Cleavage rule for counting theoretical peptides for iBAQ. trypsin_p cuts after K and R (MaxQuant Trypsin/P), trypsin does not cut before P, lysc cuts after K
    default: "trypsin_p"
  - name: ibaq_min_length
    type: integer
    description: Shortest theoretical peptide counted for iBAQ
    default: "6"
  - name: ibaq_max_length
    type: integer
    description: Longest theoretical peptide counted for iBAQ
    default: "30"
  - name: theoretical_peptides_column
    type: string
    description: Column of the input that already holds the number of theoretical peptides of each protein, used for iBAQ instead of a FASTA
  - name: ibaq_fraction
    type: enum
    values: ["none", "molar", "mass"]
    description: Divide each sample by its total. molar gives relative iBAQ (riBAQ, share of molecules), mass multiplies by the molecular weight first (share of protein mass, needs input_fasta)
    default: "none"
  - name: combine
    type: string
    description: 'JSON of rows to add up after summarising, new name to protein identifiers, e.g. {"HSP70": ["P0DMV8", "P0DMV9"]}'
  - name: log2_input
    type: boolean
    description: The intensities in the input are log2 values (the output is then log2 too)
    default: "false"
  - name: log2_output
    type: boolean
    description: Write log2 values although the input is on the raw scale
    default: "false"
---

# Summarise peptides to proteins or sites

Takes a table with several rows per protein (peptides, precursors, transitions, PSMs) and writes
one row per protein, or per whatever the `by` columns define.

```bash
python scripts/summarize_to_protein.py --input peptides.csv --output protein_summary.csv --method topn --top_n 3
python scripts/summarize_to_protein.py --input peptides.csv --output ibaq.csv --method ibaq --input_fasta human.fasta
python scripts/summarize_to_protein.py --input precursors.tsv --output sites.csv --by Protein Site --method best_row
```

## Methods

| method | protein value in a sample |
|--------|---------------------------|
| `sum` | sum of the peptide intensities (raw scale) |
| `mean`, `median`, `max` | that statistic of the peptides, taken on the scale of the input (log2 if `log2_input`). Also right for a table of peptide ratios |
| `topn` | mean of the `top_n` most intense peptides (Top3 / Hi3, Silva 2006), raw scale. Proteins with fewer peptides use the ones they have unless `topn_strict` or `min_peptides` says otherwise |
| `median_polish` | Tukey median polish of the log2 peptide-by-sample block; overall + sample effect |
| `ibaq` | sum divided by the number of theoretical peptides: digest of the FASTA sequence without missed cleavages, peptides of 6 to 30 residues, every such peptide counted |
| `best_row` | the one row with the fewest missing values, then the highest total intensity |

Before any of these, rows of the same peptide within a row group are merged (`peptide_collapse`),
so three charge states count as one peptide. Peptide filters (`unique_only`, `unmodified_only`)
come before that. On the raw scale a zero is read as "not measured".

The FASTA is matched on the whole first word of the header or any of its `|` parts
(`sp|P12345|NAME_HUMAN` matches `P12345`). For a protein group (`P1;P2`) the first member found
in the FASTA gives the count.

## Output

`protein_summary.csv`: the `by` columns, the `keep_columns` that exist, `n_peptides` (peptides
with a value in at least one sample; for combined rows the sum), `n_theoretical_peptides` for
iBAQ, then one column per sample. Values are on the scale of the input unless `log2_output`.

## What it does not do

- No MaxLFQ (pairwise peptide ratios with delayed normalisation); use the search engine's LFQ
  columns for that.
- No reporter-ion extraction from spectra: `tmt-reporter-quant` does that. This step starts
  from a table.
- No protein inference: a shared peptide is counted for every protein it is listed under,
  unless `unique_only`.
- No normalisation between samples (`normalize-matrix`) and no group means (`group-fold-change`).
- iBAQ counts are close to but not identical with MaxQuant's when MaxQuant used a different
  protein of a group as the leading one; the median polish stops after 10 rounds like R's
  `medpolish`.
