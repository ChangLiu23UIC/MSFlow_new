---
name: dia-quantification
description: >
  Quantify proteins and peptides from DIA mzML files by peptide-centric
  extraction against a spectral library. Use for data-independent acquisition
  (DIA / diaPASEF) runs to produce a protein-by-sample intensity matrix with
  run-level FDR control. Supports ion-mobility data. Complements
  mzml-database-search, which targets DDA.
inputs:
  - "*.mzML"
  - "spectral_library.tsv"
  - "*.tsv"
outputs:
  - "protein_matrix.csv"
  - "precursor_matrix.csv"
  - "dia_quant_log.txt"
parameters:
  - name: mzml_input
    type: string
    description: Path to a DIA mzML file or directory of mzML files
    required: true
  - name: library
    type: string
    description: Spectral / assay library table for extraction
    required: true
  - name: output
    type: string
    description: Output path or directory for quantification matrices
    required: true
  - name: protein_fdr
    type: number
    description: Protein-level FDR threshold
    default: "0.01"
  - name: precursor_fdr
    type: number
    description: Precursor-level FDR threshold
    default: "0.01"
  - name: normalization
    type: enum
    values: ["rt-dependent", "global", "none"]
    description: Cross-run normalization strategy
    default: "rt-dependent"
  - name: ion_mobility
    type: boolean
    description: Use the ion-mobility dimension when present (e.g. diaPASEF)
    default: "true"
  - name: match_between_runs
    type: boolean
    description: Enable cross-run identity propagation
    default: "true"
---

# DIA Quantification

Peptide-centric extraction of DIA mzML files against a spectral library to
produce quantitative protein and precursor matrices.

## Usage

```bash
python scripts/dia_quant.py --mzml_input dia_runs/ --library spectral_library.tsv \
  --output quant/ --protein_fdr 0.01 --ion_mobility true
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| mzml_input | string | yes | - | DIA mzML file or directory |
| library | string | yes | - | Spectral library table |
| output | string | yes | - | Output matrices path |
| protein_fdr | number | no | 0.01 | Protein FDR threshold |
| precursor_fdr | number | no | 0.01 | Precursor FDR threshold |
| normalization | enum | no | rt-dependent | rt-dependent, global, none |
| ion_mobility | boolean | no | true | Use ion mobility if present |
| match_between_runs | boolean | no | true | Cross-run propagation |

## Process

1. Load the spectral library and index the DIA runs.
2. Extract fragment chromatograms per precursor (using mobility if present).
3. Score and control FDR at precursor and protein level across runs.
4. Normalize and assemble protein/precursor matrices.

## Output Files

- `protein_matrix.csv` — protein-by-sample intensities (downstream-ready).
- `precursor_matrix.csv` — precursor-level intensities.
- `dia_quant_log.txt` — run parameters and identification counts.

## Notes

- Pair with `spectral-library-build`. Output feeds `contaminant-filter` →
  `log2-transform` → differential analysis.
