---
name: sequence-coverage
description: >
  Compute and visualize the percent sequence coverage (SCV) of a protein from its
  identified peptides. Maps each identified peptide back onto the protein
  sequence (from a FASTA file or supplied directly), marks the spanned residues,
  reports the fraction of residues covered, and draws a coverage track. Use when
  the user wants to know how much of a protein was observed in an experiment, to
  QC identification confidence, or to render a coverage map for a figure.
inputs:
  - "*.fasta"
  - "*.fa"
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.xls"
outputs:
  - "*.png"
  - "*.pdf"
  - "*.svg"
  - "*.csv"
parameters:
  - name: fasta
    type: string
    description: FASTA file containing the protein (use with protein_id to select)
    required: false
  - name: sequence
    type: string
    description: Protein sequence supplied directly (alternative to fasta)
    required: false
  - name: protein_id
    type: string
    description: Header id to select from the FASTA file (and to filter the peptides_file)
    required: false
  - name: peptides_file
    type: string
    description: Peptide table file (CSV/TSV/Excel)
    required: false
  - name: peptides
    type: string
    description: Comma-separated list of peptide sequences (alternative to peptides_file)
    required: false
  - name: peptide_column
    type: string
    description: Peptide sequence column in peptides_file
    default: "Peptide"
  - name: protein_column
    type: string
    description: Protein column used to filter peptides_file by protein_id
    default: "Protein"
  - name: output
    type: string
    description: Output coverage map image (PNG/PDF/SVG)
    required: false
  - name: coverage_output
    type: string
    description: Output CSV with the overall coverage summary
    required: false
---

# Protein Sequence Coverage

Compute the percentage of a protein's residues covered by its identified
peptides and draw a coverage track.

**Script**: `scripts/sequence_coverage.py` (`parse_fasta`, `compute_coverage`, `plot_coverage_map`)
**Reference**: `references/sequence_coverage.md`

## Usage

From a FASTA protein plus a peptide table:

```bash
python scripts/sequence_coverage.py \
  --fasta proteins.fasta --protein_id sp|P12345|NAME \
  --peptides_file peptides.csv --peptide_column Peptide \
  --output coverage.png --coverage_output coverage.csv
```

From an inline sequence and an inline peptide list:

```bash
python scripts/sequence_coverage.py \
  --sequence MKTAYIAKQR... \
  --peptides MKTAYIAK,QRLENG --output coverage.png
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--fasta` | FASTA file with the protein | one of fasta/sequence required |
| `--sequence` | Protein sequence given directly | one of fasta/sequence required |
| `--protein_id` | Header id to select from the FASTA (and filter peptides) | none (first sequence) |
| `--peptides_file` | Peptide table file | one of peptides/peptides_file required |
| `--peptides` | Comma-separated peptide sequences | one of peptides/peptides_file required |
| `--peptide_column` | Peptide column in peptides_file | `Peptide` |
| `--protein_column` | Protein column used to filter peptides_file | `Protein` |
| `--output` | Output coverage map image | none |
| `--coverage_output` | Output CSV coverage summary | none |

## Process

1. Resolve the protein sequence: `--sequence` if given, else the matching entry
   from `--fasta` selected by `--protein_id` (exact header id, then substring
   fallback; first sequence if no id given).
2. Resolve peptides: `--peptides` if given, else the `peptide_column` of
   `--peptides_file` (filtered to rows whose `protein_column` contains
   `protein_id`, when both are supplied).
3. Locate every occurrence of each peptide in the protein sequence
   (case-insensitive) and mark the spanned residues as covered.
4. Compute percent coverage = covered residues / length x 100.
5. Print protein length, peptides mapped, and percent coverage.
6. Draw the coverage track (covered residues highlighted, percent in the title)
   to `--output` if given.
7. Write a one-row summary CSV (protein_id, length, n_peptides, percent_coverage)
   to `--coverage_output` if requested.

## Examples

### Coverage map for one UniProt protein

```bash
python scripts/sequence_coverage.py --fasta human.fasta \
  --protein_id P04637 --peptides_file peptides.tsv \
  --protein_column Protein --output p53_coverage.png
```

## Output Files

- `*.png` / `*.pdf` / `*.svg` (`--output`) — the coverage track.
- `*.csv` (`--coverage_output`) — summary row: `protein_id, length, n_peptides, percent_coverage`.

## Notes

- Peptide matching is exact substring matching against the sequence (all
  occurrences), case-insensitive; peptides not found in the sequence contribute
  no coverage.
- Provide exactly one source for the protein (`--sequence` or `--fasta`) and one
  for the peptides (`--peptides` or `--peptides_file`).
- See `references/sequence_coverage.md` for the coverage definition and rationale.
