---
name: spectral-library-build
description: >
  Build a spectral / assay library for DIA analysis, either from DDA search
  results (empirical library) or predicted in-silico from a FASTA database
  (library-free / predicted library). Use when a DIA quantification step needs
  a library and none was provided. Produces a peptide-centric library table
  (precursor m/z, retention time, fragment ions) consumed by dia-quantification.
inputs:
  - "*.mzML"
  - "*.fasta"
  - "*.fa"
  - "*_search_results.tsv"
outputs:
  - "spectral_library.tsv"
  - "library_build_log.txt"
parameters:
  - name: output
    type: string
    description: Output path for the spectral library table
    required: true
  - name: mode
    type: enum
    values: ["dda-empirical", "predicted", "hybrid"]
    description: Build from DDA results, predict from FASTA, or both
    default: "predicted"
  - name: fasta_db
    type: string
    description: FASTA database for predicted libraries (required for predicted/hybrid)
  - name: dda_results
    type: string
    description: DDA search results table for empirical libraries (dda-empirical/hybrid)
  - name: enzyme
    type: enum
    values: ["trypsin", "lys-c", "chymotrypsin", "glu-c", "arg-c"]
    description: Digestion enzyme used to generate peptides
    default: "trypsin"
  - name: missed_cleavages
    type: number
    description: Maximum number of missed cleavages
    default: "2"
  - name: fixed_mods
    type: string
    description: Fixed modifications, comma-separated
    default: "Carbamidomethyl (C)"
  - name: variable_mods
    type: string
    description: Variable modifications, comma-separated
    default: "Oxidation (M),Acetyl (Protein N-term)"
---

# Spectral Library Build

Construct a spectral / assay library for DIA quantification. Supports an
empirical library built from DDA identifications, an in-silico predicted
library generated directly from a FASTA database (library-free workflow), or a
hybrid of both.

## Usage

Predicted (library-free) from a FASTA:

```bash
python scripts/build_library.py --mode predicted --fasta_db human.fasta \
  --output spectral_library.tsv
```

Empirical from DDA results:

```bash
python scripts/build_library.py --mode dda-empirical \
  --dda_results dda_search_results.tsv --output spectral_library.tsv
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| output | string | yes | - | Output library table |
| mode | enum | no | predicted | dda-empirical, predicted, or hybrid |
| fasta_db | string | no | - | FASTA for predicted/hybrid |
| dda_results | string | no | - | DDA results for empirical/hybrid |
| enzyme | enum | no | trypsin | Digestion enzyme |
| missed_cleavages | number | no | 2 | Max missed cleavages |
| fixed_mods | string | no | Carbamidomethyl (C) | Fixed modifications |
| variable_mods | string | no | Oxidation (M),Acetyl (Protein N-term) | Variable modifications |

## Process

1. Resolve the build mode and validate the matching input is present.
2. Digest sequences (predicted) or collect confident PSMs (empirical).
3. Predict or extract fragment ions and retention times.
4. Write a peptide-centric library table.

## Output Files

- `spectral_library.tsv` — precursor/fragment/RT library for DIA extraction.
- `library_build_log.txt` — build parameters and counts.

## Notes

- Feeds `dia-quantification`. Pair `predicted` mode with `download-fasta`.
- For DDA workflows use `mzml-database-search` directly instead.
