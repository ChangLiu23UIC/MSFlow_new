---
name: ptm-site-occupancy
description: >
  PTM site occupancy (stoichiometry) and site changes corrected for the protein.
  Use when a paper reports what fraction of a site is modified, or normalises
  phosphosite (or other PTM site) changes to protein abundance. Four modes:
  occupancy = modified / (modified + unmodified) from the intensities or
  spectral counts of modified peptides and their unmodified counterparts;
  olsen = occupancy from the three SILAC-style ratios of modified peptide,
  unmodified peptide and protein (Olsen et al. 2010); protein_corrected = site
  log2 fold change minus protein log2 fold change, with an optional Welch or
  paired t-test of site ratios against protein ratios; relative_to_reference =
  summed modified-peptide intensity of each site relative to a reference sample.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
outputs:
  - "occupancy.csv"
  - "occupancy_summary.csv"
  - "occupancy.png"
  - "occupancy_from_ratios.csv"
  - "site_vs_protein.csv"
  - "relative_to_reference.csv"
parameters:
  - name: input
    type: string
    description: Peptide or site table (for protein_corrected, the site matrix)
    required: true
  - name: input_protein
    type: string
    description: Protein matrix, needed for mode protein_corrected
  - name: output_dir
    type: string
    description: Folder for the results
    required: true
  - name: mode
    type: enum
    values: ["occupancy", "olsen", "protein_corrected", "relative_to_reference"]
    description: Which calculation to run
    default: "occupancy"
  - name: sample_columns
    type: string
    description: Intensity or spectral-count columns, one per sample (occupancy, relative_to_reference)
  - name: site_column
    type: string
    description: Column with the same value on a site's modified rows and its unmodified counterpart rows
    default: "Site"
  - name: modified_column
    type: string
    description: Column that tells modified rows from unmodified ones (a modification name, or true/false)
    default: ""
  - name: modified_label
    type: string
    description: Text in modified_column that marks a modified row. Empty means any value other than blank, 0, false, no, none, unmodified
    default: ""
  - name: reference_sample
    type: string
    description: relative_to_reference; the sample column set to 1 (default the first sample column)
    default: ""
  - name: modified_ratio_column
    type: string
    description: olsen; column with the modified peptide's ratio, state 2 over state 1
    default: ""
  - name: unmodified_ratio_column
    type: string
    description: olsen; column with the unmodified counterpart peptide's ratio
    default: ""
  - name: protein_ratio_column
    type: string
    description: olsen; column with the protein's ratio
    default: ""
  - name: protein_column
    type: string
    description: protein_corrected; key column present in the site table and the protein table
    default: "Protein"
  - name: group1_samples
    type: string
    description: protein_corrected; control sample columns, space-separated
  - name: group2_samples
    type: string
    description: protein_corrected; treated sample columns, space-separated
  - name: protein_group1_samples
    type: string
    description: Control sample columns in the protein table, in the same order, when they are named differently
  - name: protein_group2_samples
    type: string
    description: Treated sample columns in the protein table, in the same order, when they are named differently
  - name: ratio_samples
    type: string
    description: protein_corrected; replicate ratio columns (treated over control), used instead of the two groups
  - name: protein_ratio_samples
    type: string
    description: Replicate ratio columns in the protein table, when they are named differently
  - name: test
    type: enum
    values: ["none", "welch", "paired"]
    description: protein_corrected; t-test for the corrected change (see below)
    default: "none"
  - name: log2_input
    type: boolean
    description: The values (or ratios) are already log2
    default: "false"
  - name: fc_threshold
    type: number
    description: protein_corrected; absolute corrected log2 fold change for "significant"
    default: "1.0"
  - name: padj_threshold
    type: number
    description: protein_corrected; Benjamini-Hochberg adjusted p-value for "significant"
    default: "0.05"
  - name: id_columns
    type: string
    description: Identifier columns of the site table to keep in site_vs_protein.csv, space-separated
    default: "Protein Gene Site"
  - name: top_n
    type: integer
    description: occupancy; number of sites drawn in the dot plot, highest mean occupancy first
    default: "30"
  - name: title
    type: string
    description: Plot title
    default: ""
---

# PTM site occupancy and stoichiometry

## occupancy

Rows are peptides (or PSM counts). `site_column` has the same value on a site's modified peptides
and on their unmodified counterparts; `modified_column` says which is which. Per site and sample:

    occupancy = sum(modified) / (sum(modified) + sum(unmodified))

```bash
python scripts/ptm_site_occupancy.py --input peptides.csv --output_dir out --mode occupancy \
  --site_column Site --modified_column Modification --modified_label Phospho --sample_columns s1 s2 s3
```

Writes `occupancy.csv` (site by sample, fraction 0 to 1), `occupancy_summary.csv` (mean and SD in
percent, summed modified and unmodified signal, modified as percent of unmodified) and
`occupancy.png`, a dot plot with one point per sample and a line at the mean. A site with no
unmodified row has no occupancy (it is not called 100%). The same formula serves spectral counts
(glycosylation site occupancy from 18O-deamidated against unmodified peptides) and oxidised
against reduced cysteine peptides.

## olsen

For two states measured as ratios (SILAC, TMT). With x, y, z the ratios of the modified peptide,
the unmodified peptide and the protein, the protein being the sum of both forms:

    a = (y - z) / (z - x)      occupancy_state1 = a / (1 + a)      occupancy_state2 = x a / (x a + y)

Writes `occupancy_from_ratios.csv`: the input plus `occupancy_state1`, `occupancy_state2`,
`solvable`. A row is solvable only when the protein ratio lies between the two peptide ratios.

## protein_corrected

`input` is a site matrix, `input_protein` a protein matrix, joined on `protein_column`.

    log2FC = site_log2FC - protein_log2FC        (group 2 over group 1)

Give two groups of intensity columns (`group1_samples`, `group2_samples`) or replicate ratio
columns (`ratio_samples`). Raw values are log2-transformed (zeros are missing) unless `log2_input`.

| `test` | with two groups | with ratio columns |
|--------|-----------------|--------------------|
| `welch` | each site sample minus the protein in the same sample (same position in the list), then Welch t-test group 2 against group 1 | Welch t-test of the site's replicate ratios against the protein's |
| `paired` | replicate i of group 2 over replicate i of group 1, for site and protein; paired t-test of the site ratios against the protein ratios | paired t-test, replicate i of the site against replicate i of the protein |

Writes `site_vs_protein.csv`: id columns, `site_log2FC`, `protein_log2FC`, `log2FC`, and with a
test `p_value`, `adj_p_value` (Benjamini-Hochberg); `significant` is |log2FC| >= `fc_threshold`
(and `adj_p_value` <= `padj_threshold` when tested). Sites whose protein is not in the protein
table keep an empty corrected change.

## relative_to_reference

Sums the modified rows per site and sample and divides by the sum in `reference_sample`. Without
`modified_column` every row counts as modified. Writes `relative_to_reference.csv`, with a last
row `ALL` for the total over sites.

## What it does not do

- Intensity-based occupancy assumes the modified and unmodified peptides are detected equally
  well, which is rarely exact; it is the calculation the papers report, not a calibrated one.
  For occupancy against a heavy standard use `absolute-quantification` and divide the amounts.
- It does not find the unmodified counterpart of a peptide itself; the table must carry a shared
  site label.
- No moderated (limma) statistics, no cleavage stoichiometry (HIquant), no linear-model
  correction with protein as covariate.
