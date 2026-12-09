---
name: ptm-site-localization
description: >
  Score and localize post-translational modification sites (phospho, glyco,
  acetyl, ubiquitin) on identified peptides from search results, assigning a
  per-site localization probability and filtering to confident sites. Use for
  PTM / enrichment experiments where modification position must be pinpointed
  on the sequence, not just identified.
inputs:
  - "*_search_results.tsv"
  - "*.tsv"
  - "*.csv"
outputs:
  - "localized_sites.csv"
  - "ptm_localization_log.txt"
parameters:
  - name: input
    type: string
    description: Search results table with modified peptide identifications
    required: true
  - name: output
    type: string
    description: Output path for the localized-sites table
    required: true
  - name: ptm
    type: enum
    values: ["phospho", "glyco", "acetyl", "ubiquitin", "methyl"]
    description: Modification type to localize
    required: true
  - name: probability_threshold
    type: number
    description: Minimum localization probability to keep a site
    default: "0.75"
  - name: target_residues
    type: string
    description: Residues that can carry the modification (e.g. "STY" for phospho)
    default: "STY"
---

# PTM Site Localization

Assign modification positions on identified peptides and keep only confidently
localized sites.

## Usage

```bash
python scripts/ptm_localization.py --input search_results.tsv --ptm phospho \
  --target_residues STY --probability_threshold 0.75 --output localized_sites.csv
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input | string | yes | - | Search results with modified peptides |
| output | string | yes | - | Output localized-sites table |
| ptm | enum | yes | - | phospho, glyco, acetyl, ubiquitin, methyl |
| probability_threshold | number | no | 0.75 | Min localization probability |
| target_residues | string | no | STY | Modifiable residues |

## Process

1. Collect modified-peptide spectra for the chosen PTM.
2. Score candidate site arrangements and compute localization probabilities.
3. Filter to sites above the probability threshold.
4. Write a per-site table (protein, position, residue, probability).

## Output Files

- `localized_sites.csv` — confident modification sites with probabilities.
- `ptm_localization_log.txt` — parameters and site counts.

## Notes

- Runs after `mzml-database-search` with the matching variable modification.
- Output can feed differential analysis at the site level.
