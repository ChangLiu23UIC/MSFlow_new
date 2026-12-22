---
name: annotate-proteins
description: >
  Annotate a results table or protein list against one or more reference
  lists given as files, and count the categories. Use to mark which proteins
  are in MitoCarta (mitochondrial), the matrisome (extracellular matrix),
  ExoCarta / Vesiclepedia (exosome cargo), a secretome or surfaceome list, a
  subcellular localisation or organelle marker table, cell-type markers, a
  protein family list, SwissPalm, or a published hit list; adds the
  annotation columns, counts each category overall and among the regulated
  proteins (with Fisher's exact test), reports how much of each reference was
  found (marker presence check), and compares the log2 fold changes of each
  category with the rest.
inputs:
  - "deg_results.csv"
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "annotated_table.csv"
  - "category_counts.csv"
  - "category_log2fc.csv"
  - "reference_coverage.csv"
  - "*.png"
  - "*.csv"
parameters:
  - name: input
    type: string
    description: Results table (identifier column, optionally log2FC and significance columns) or a plain protein list
    required: true
  - name: input_references
    type: string
    description: Reference table(s) to annotate from, each with an identifier column and optional annotation columns (several files comma-separated on the command line)
    required: true
  - name: output_dir
    type: string
    description: Folder for the annotated table, the counts and the plots
    required: true
  - name: id_column
    type: string
    description: Column of the input to match on (gene symbol or accession, the same kind as in the reference)
    default: "Gene"
  - name: reference_id_column
    type: string
    description: Column of the reference to match on. Default is a column named like id_column if the reference has one, otherwise its first column
  - name: annotation_columns
    type: string
    description: Reference columns to add, comma-separated (default all columns of the reference besides the identifier)
  - name: category_columns
    type: string
    description: Added columns to count categories by, comma-separated (default text columns with at most max_categories distinct values). Membership of each reference is always counted
  - name: reference_names
    type: string
    description: A short name for each reference, comma-separated, used in the in_<name> column (default the file name)
  - name: reference_sheet
    type: string
    description: Sheet of an Excel reference, by name or by number from 0 (default the first sheet)
  - name: id_separator
    type: string
    description: Separator between several identifiers in one cell (protein groups); a row matches if any of them is in the reference
    default: ";"
  - name: ignore_case
    type: boolean
    description: Match identifiers without regard to letter case (mouse Actb against human ACTB)
    default: "false"
  - name: max_categories
    type: integer
    description: Most distinct values an annotation column may have to be counted by default
    default: "25"
  - name: significant_column
    type: string
    description: True/False column of the input that marks regulated proteins
    default: "significant"
  - name: logfc_column
    type: string
    description: Column of log2 fold changes, for up/down counts and the distribution per category
    default: "log2FC"
  - name: padj_column
    type: string
    description: Adjusted p-value column, used with the thresholds when the input has no significant column
    default: "adj_p_value"
  - name: padj_threshold
    type: number
    description: Adjusted p-value cutoff for regulated, when there is no significant column
    default: "0.05"
  - name: fc_threshold
    type: number
    description: Absolute log2 fold change cutoff for regulated, when there is no significant column
    default: "1.0"
---

# Annotate proteins against reference lists

Joins a results table (or a bare list of proteins) to reference tables you
supply and summarises what the annotation says about the data.

## Usage

Mark mitochondrial proteins and count MitoCarta sub-compartments among the hits:

```bash
python scripts/annotate_proteins.py --input deg_results.csv \
  --input_references Human.MitoCarta3.0.csv --reference_names MitoCarta \
  --reference_id_column Symbol --annotation_columns MitoCarta3.0_SubMitoLocalization \
  --output_dir annotated
```

Several references at once (matrisome divisions, an exosome list, a marker list):

```bash
python scripts/annotate_proteins.py --input deg_results.csv \
  --input_references matrisome.xlsx exocarta_top100.txt markers.csv \
  --reference_names matrisome,ExoCarta,markers --ignore_case --output_dir annotated
```

## The reference tables

Any CSV, TSV/TXT or XLSX table with one column of identifiers; every other
column can be added as annotation. A file with a single column, or a TXT with
one name per line, is a plain membership list. The files are not shipped with
the skill; download them from their sources (MitoCarta, MatrisomeDB, ExoCarta,
Human Protein Atlas, a paper's supplementary table) and pass them in. The
identifiers must be of the same kind as in the input (gene symbols with gene
symbols, accessions with accessions).

## Options

| Parameter | Meaning | Default |
|-----------|---------|---------|
| `--id_column` | input column to match on | `Gene` |
| `--reference_id_column` | reference column to match on | same name, else first column |
| `--annotation_columns` | reference columns to add | all others |
| `--category_columns` | columns to count by | text columns with few values |
| `--reference_names` | short names, one per reference | file names |
| `--reference_sheet` | Excel sheet | first |
| `--id_separator` | several identifiers in one cell | `;` |
| `--ignore_case` | case-insensitive matching | off |
| `--significant_column`, `--logfc_column` | what marks regulated; fold change | `significant`, `log2FC` |
| `--padj_column`, `--padj_threshold`, `--fc_threshold` | used when there is no significant column | `adj_p_value`, 0.05, 1.0 |

Regulated means: the `significant` column if the input has one; otherwise
adjusted p <= `padj_threshold` and |log2FC| >= `fc_threshold` (the columns
`padj`, `adj.P.Val`, `FDR`, `q_value` are recognised too); otherwise only
overall counts are written. A protein group `P1;P2` matches if any member is
in the reference and takes each distinct annotation value, joined by `;`; it
is then counted in each of those categories.

## Output files

- `annotated_table.csv`: the input with, per reference, a True/False column
  `in_<name>` and the annotation columns (named `<column>_<name>` if the input
  already has that column). Readable by `filter-table`, `deg-volcano-plot`
  and `deg-heatmap`.
- `category_counts.csv`: per reference and category `n_total`,
  `percent_of_total`, `n_regulated`, `percent_of_regulated`, `n_up`, `n_down`,
  `odds_ratio`, `p_value` (Fisher's exact, two-sided: the category among
  regulated rows against the other rows of this table), `adj_p_value` (BH).
- `category_counts.png`: bar chart of those counts.
- `category_log2fc.csv` and `.png` (when the input has log2FC): per category
  n, mean, median, SD, quartiles, min, max of log2FC, the median of all other
  rows, and a Mann-Whitney U `p_value` against them with BH `adj_p_value`;
  box plot per category.
- `reference_coverage.csv`: per reference how many of its identifiers were
  found in the input and how many input rows matched.
- `reference_not_found.csv`: the reference identifiers absent from the input
  (expected markers that were not detected).

## What it does not do

- It downloads nothing and predicts nothing: no SignalP, TMHMM, WoLF PSORT,
  SecretomeP, InterPro, BLAST, dbCAN or Human Protein Atlas queries. If a
  paper used such a tool, export its result as a table and pass it as a
  reference.
- No identifier mapping (UniProt accession to gene symbol, mouse to human
  orthologues beyond `--ignore_case`).
- The enrichment test uses the rows of the input table as the background. For
  GO/KEGG over-representation use `pathway-enrichment`; for ranked-list
  enrichment of a reference list, give it to `gsea` as a GMT.
- When run inside a workflow one node gets one reference file; chain nodes
  to annotate against several (on the command line give several files).
- It does not filter: to keep only the proteins of a category, run
  `filter-table` on `annotated_table.csv`.
