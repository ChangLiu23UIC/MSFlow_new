---
name: ptm-site-summary
description: >
  Count and describe the PTM sites already identified in a site table or a
  modified-peptide table: number of sites, modified peptides and proteins per
  sample and overall, distribution by residue (pS/pT/pY, K and so on), sites per
  protein, multiplicity (singly, doubly, multiply modified peptides),
  localisation-probability classes (class I > 0.75, class II, class III),
  enrichment efficiency (share of modified peptides by count and by intensity),
  and co-modification (crosstalk) of two PTMs on the same peptide. Use after a
  phospho / acetyl / ubiquitin (GG) / glyco search to report "how many sites,
  on which residues" with a bar chart and a pie chart. It does not localise
  sites (ptm-site-localization does) and does not test for regulation.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "site_counts.csv"
  - "residue_distribution.csv"
  - "sites_per_protein.csv"
  - "sites_per_protein_distribution.csv"
  - "multiplicity.csv"
  - "localization_classes.csv"
  - "enrichment_efficiency.csv"
  - "co_modification.csv"
  - "ptm_site_summary.png"
parameters:
  - name: input
    type: string
    description: Site table (one row per site) or modified-peptide table (one row per peptide or PSM)
    required: true
  - name: output_dir
    type: string
    description: Folder for the tables and the plot
    required: true
  - name: table_type
    type: enum
    values: ["site", "peptide"]
    description: site = one row per site; peptide = one row per peptide with modifications written in brackets inside the sequence
    default: "site"
  - name: sample_columns
    type: string
    description: Intensity columns, one per sample (space- or comma-separated). Without them only overall counts are made
  - name: protein_column
    type: string
    description: Column with the protein of each row
    default: "Protein"
  - name: site_column
    type: string
    description: Site table; column with the site label, such as S15 or P12345_S15
    default: "Site"
  - name: residue_column
    type: string
    description: Site table; column with the modified residue letter. If absent the letter is read from site_column
    default: "Amino acid"
  - name: position_column
    type: string
    description: Site table; position in the protein, used to name sites when there is no site_column
    default: "Position"
  - name: modified_sequence_column
    type: string
    description: Peptide table; sequence with modifications in brackets, such as AAS(ph)PK or AAS[79.966]PK
    default: "Modified sequence"
  - name: peptide_start_column
    type: string
    description: Peptide table; position of the peptide's first residue in the protein, so sites get protein positions
    default: "Start"
  - name: modification
    type: string
    description: Text that names the PTM inside the brackets (ph, Phospho, 79.96, GlyGly, ac). Empty counts every bracketed modification
    default: ""
  - name: modification2
    type: string
    description: A second PTM; gives the co-modification table (peptides with both, with one, with neither)
    default: ""
  - name: localization_column
    type: string
    description: Column with the site localisation probability (0 to 1)
    default: "Localization prob"
  - name: class1_threshold
    type: number
    description: A site is class I when its probability is above this
    default: "0.75"
  - name: class2_threshold
    type: number
    description: A site is class II from this value up to class1_threshold, class III below
    default: "0.5"
  - name: class1_only
    type: boolean
    description: Count only class I sites in every table
    default: "false"
  - name: multiplicity_column
    type: string
    description: Site table; column with the number of modifications on the peptide. In a peptide table the number is counted from the sequence
    default: ""
  - name: plot_type
    type: enum
    values: ["pie", "bar"]
    description: How the residue distribution is drawn
    default: "pie"
  - name: title
    type: string
    description: Title of the count panel
    default: ""
---

# PTM site summary

Descriptive numbers on a set of identified modification sites: how many, on which residues, on
how many proteins, how well localised, and how well the enrichment worked.

```bash
python scripts/ptm_site_summary.py --input "Phospho (STY)Sites.txt" --output_dir out \
  --table_type site --protein_column Protein --residue_column "Amino acid" \
  --sample_columns "Intensity A,Intensity B"

python scripts/ptm_site_summary.py --input modified_peptides.tsv --output_dir out \
  --table_type peptide --modification Phospho --modification2 Acetyl --sample_columns s1 s2
```

## Two kinds of table

- `site`: one row per site. The residue comes from `residue_column`, or from the letter before
  the last number in `site_column` (`P1_S15` gives S).
- `peptide`: one row per peptide or PSM. Modifications are read from the brackets in
  `modified_sequence_column`: `(...)`, `[...]` or `{...}` after a residue, nested brackets
  allowed (`S(Phospho (STY))`). A bracket before the first residue is an N-terminal modification.
  A peptide counts as modified when a bracket contains the text given in `modification`
  (case does not matter). Rows with the same modified sequence are one peptide.

A site, peptide or protein counts for a sample when its value in that sample's column is above 0.

## What it writes

| File | Content |
|------|---------|
| `site_counts.csv` | `sample`, `n_sites`, `n_proteins` (and `n_modified_peptides` for a peptide table); last row `overall` |
| `residue_distribution.csv` | `residue`, `n_sites`, `percent` |
| `sites_per_protein.csv` | `protein`, `n_sites` |
| `sites_per_protein_distribution.csv` | `n_sites`, `n_proteins` (how many proteins carry 1, 2, 3... sites) |
| `multiplicity.csv` | `multiplicity`, `n`, `percent`: peptides (peptide table) or sites (site table, needs `multiplicity_column`) by number of modifications |
| `localization_classes.csv` | class I / II / III counts, when `localization_column` exists. A site seen several times takes its best probability |
| `enrichment_efficiency.csv` | peptide table only: `n_peptides`, `n_modified_peptides`, `percent_by_count`, `percent_by_intensity` per sample and overall |
| `co_modification.csv` | peptide table with `modification2`: peptides with both, one, neither; percent of the first PTM's peptides that also carry the second; Fisher exact odds ratio and p-value |
| `ptm_site_summary.png` | left: sites per sample (or overall counts); right: pie or bar of residues. Its numbers are the first two tables |

## What it does not do

- It does not compute localisation probabilities; it reads them from a column.
- In a peptide table without `peptide_start_column`, a site is named by its peptide and position
  in the peptide, so one residue covered by two overlapping peptides is counted twice.
- Modifications written as lower-case residues (`AAsPK`) or in a separate "assigned
  modifications" column are not read; the brackets must be in the sequence.
- No test of regulated sites (use `deg-analysis` or `statistical-testing` on the site matrix),
  no motif analysis, no spectrum drawing, no glycan composition tables.
