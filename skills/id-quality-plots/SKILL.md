---
name: id-quality-plots
description: >
  Identification quality control plots from a peptide or PSM table and/or a protein table:
  peptide length distribution, missed cleavages (percent per sample), precursor mass error,
  charge states, peptides per protein with cumulative curve, sequence coverage distribution,
  molecular weight distribution, coefficient of variation (CV, relative standard deviation) per
  group of replicates, and peptide hydrophobicity (GRAVY) and isoelectric point (pI) computed
  from the sequences. Use for the QC figures of a search result (FragPipe, MaxQuant, Proteome
  Discoverer, DIA-NN tables; PTXQC-style overview). Each panel is drawn only when its columns
  exist, and the skipped ones are listed with the reason.
inputs:
  - "*.tsv"
  - "*.txt"
  - "*.csv"
  - "*.xlsx"
outputs:
  - "panels_report.csv"
  - "*.png"
  - "*.csv"
parameters:
  - name: input
    type: string
    description: Peptide or PSM table (psm.tsv, peptide.tsv, evidence.txt, ...); or the protein table when that is the only one
    required: true
  - name: input_protein
    type: string
    description: Protein table (protein.tsv, proteinGroups.txt, an intensity matrix), when a peptide table is given as input
  - name: output_dir
    type: string
    description: Folder for the panels and their tables
    required: true
  - name: panels
    type: string
    description: Comma-separated panels to draw, of peptide_length, missed_cleavages, mass_error, charge, peptides_per_protein, coverage, molecular_weight, cv, gravy, pi; default is all that the columns allow
  - name: sequence_column
    type: string
    description: Column with the peptide sequence, when it is not found by name
  - name: protein_column
    type: string
    description: Column of the peptide table naming the protein of each peptide
  - name: sample_column
    type: string
    description: Column of the peptide table naming the run or sample of each row
  - name: missed_cleavage_column
    type: string
    description: Column with the number of missed cleavages; when there is none they are counted from the sequences
  - name: mass_error_column
    type: string
    description: Column with the precursor mass error (ppm or Da, plotted as given)
  - name: charge_column
    type: string
    description: Column with the precursor charge
  - name: peptide_count_column
    type: string
    description: Column of the protein table with the number of peptides per protein
  - name: coverage_column
    type: string
    description: Column of the protein table with the sequence coverage
  - name: mw_column
    type: string
    description: Column of the protein table with the molecular weight (kDa, or Da)
  - name: cleavage_rule
    type: enum
    values: ["trypsin", "trypsin_p", "lysc", "argc"]
    description: Enzyme rule used to count missed cleavages from sequences; trypsin cuts after K or R but not before P, trypsin_p also before P
    default: "trypsin"
  - name: group_dict
    type: string
    description: 'Groups of replicate sample columns as JSON, e.g. {"control": ["s1","s2","s3"], "treated": ["s4","s5","s6"]}; needed for the cv panel'
  - name: cv_log2_input
    type: boolean
    description: The sample columns hold log2 intensities; the log is undone before the CV is taken
    default: "false"
  - name: cv_min_values
    type: integer
    description: Replicates of a group that must have a value for a protein to get a CV in that group
    default: "2"
  - name: id_columns
    type: string
    description: Identifier columns kept in the CV table, space-separated; those that exist are used
    default: "Protein Gene"
---

# Identification quality plots

Draws the usual quality figures of a database search from whatever the tables hold. Give a
peptide or PSM table as `input`, a protein table as `input_protein`, or only one of them as
`input`. Every panel looks for its column in both tables by the names the common programs use
(FragPipe, MaxQuant, Proteome Discoverer, DIA-NN, Spectronaut; case is ignored); a
`..._column` parameter names it when it is called something else.

```bash
python scripts/id_quality_plots.py --input psm.tsv --input_protein protein.tsv --output_dir qc

python scripts/id_quality_plots.py --input protein_matrix.csv --panels cv \
  --group_dict '{"control": ["c1","c2","c3"], "treated": ["t1","t2","t3"]}' --output_dir qc
```

## Panels

| Panel | Needs | What is drawn |
|-------|-------|---------------|
| `peptide_length` | sequence | number of different peptides of each length |
| `missed_cleavages` | missed cleavage column, or sequence | percent of peptides with 0, 1, 2, 3+ missed cleavages, one stacked bar per sample (one bar when there is no sample column) |
| `mass_error` | mass error column | histogram of the middle 99% of the values, median marked |
| `charge` | charge column | rows per charge state |
| `peptides_per_protein` | peptide count column, or sequence + protein | proteins with 1, 2, ..., 20, >20 peptides, and the cumulative percent below it |
| `coverage` | coverage column | histogram in 5% steps (fractions are turned into percent) |
| `molecular_weight` | molecular weight column | proteins per 10 kDa range up to 200 kDa (values in Da are turned into kDa) |
| `cv` | `group_dict` and its sample columns | box plot of the per-protein CV in each group, median written on it |
| `gravy` | sequence | histogram of GRAVY of the different peptides |
| `pi` | sequence | histogram of the isoelectric point of the different peptides |

- Sequences are reduced to their amino acid letters first: `n[42]PEPT[80]IDE`, `_PEPM(ox)TIDE_`
  and `[K].PEPTIDER.[S]` all work. Modified residues written in lower case are not understood.
- Length, GRAVY and pI count each different sequence once. Missed cleavages count each sequence
  once per sample. Mass error and charge count every row.
- Missed cleavages from sequences: the number of cleavage sites inside the peptide under
  `cleavage_rule` (for trypsin, K or R not followed by P and not at the end).
- CV = 100 x standard deviation (n - 1) / mean of the replicate intensities, on the linear
  scale. Zeros and empty cells are missing values. For log2 data set `cv_log2_input`. A protein
  gets a CV in a group when `cv_min_values` or more of its replicates have a value.
- GRAVY: mean Kyte-Doolittle hydropathy of the residues (Kyte and Doolittle 1982).
- pI: the pH at which the net charge is zero, with the pK values of Bjellqvist et al. 1993
  (N-terminus 7.5, C-terminus 3.55, K 10.0, R 12.0, H 5.98, D 4.05, E 4.45, C 9.0, Y 10.0).
  Unlike ExPASy Compute pI, the pK of the termini does not change with the terminal residue,
  so values can differ from ExPASy by a few tenths of a pH unit; modifications are ignored.
  Sequences with letters other than the 20 amino acids get no GRAVY or pI.
- If the sequence column holds protein sequences, length, GRAVY and pI are those of the proteins.

## What it writes

- `<panel>.png` (200 dpi) and `<panel>.csv` (the plotted numbers) for each panel drawn.
- `panels_report.csv`: `panel`, `status` (`drawn` or `skipped`), `detail` (the column used and
  the median, or why it was skipped). The same lines are printed.
- `peptide_properties.csv` when there is a sequence column: `sequence`, `length`,
  `missed_cleavages`, `gravy`, `pi` for each different peptide.
- `cv.csv`: the identifier columns and `CV_<group>` per protein; `cv_summary.csv`: per group
  `n_with_cv`, `median_cv_percent`, `mean_cv_percent`, `percent_below_20`.

It stops with an error only when no panel at all can be drawn.

## What it does not do

- It does not count identified proteins, peptides or PSMs per sample: that is
  `id-count-summary` and `barplot-protein-identification`.
- It does not compute sequence coverage from peptides and a FASTA (`sequence-coverage`), nor
  molecular weight from sequences: those columns must be in the protein table.
- No per-sample missed cleavages from a wide peptide matrix (one column per sample): the
  per-sample split needs a long table with a run column.
- No retention time, MS/MS scan rate, or score distribution panels, and no full PTXQC report.
- CV before and after normalisation: run it on each table and compare the two `cv_summary.csv`.
