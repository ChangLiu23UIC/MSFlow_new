---
name: mzml-database-search
description: Identify peptides and proteins by searching spectrum files (mzML or Thermo raw) against a protein FASTA database with FragPipe (MSFragger search, MSBooster rescoring, Percolator, ProteinProphet, FDR filtering). Can also quantify in the same step - label-free (IonQuant, MaxLFQ, match between runs) or isobaric labels (TMT, iTRAQ) - and writes a protein-by-sample matrix. Use for the database search step of any DDA or DIA experiment.
inputs:
  - "*.mzML"
  - "*.raw"
  - "*.fasta"
  - "*.fa"
  - "*.fas"
outputs:
  - "protein_matrix.csv"
  - "psm_search_results.tsv"
  - "peptides.tsv"
  - "proteins.tsv"
  - "search_summary.txt"
run:
  script: fragpipe_search.py
parameters:
  - name: mzml_input
    type: string
    description: Spectrum file, or folder of spectrum files (mzML or raw)
    required: true
  - name: fasta_db
    type: string
    description: Protein FASTA database. Reversed decoys are added for the search if it has none
    required: true
  - name: output_dir
    type: string
    description: Folder for the result tables
    required: true
  - name: search_type
    type: enum
    values: ["dda", "dia"]
    description: DDA (data dependent) or DIA (data independent) acquisition
    default: "dda"
  - name: quantification
    type: enum
    values: ["none", "lfq", "tmt6", "tmt10", "tmt11", "tmt16", "tmt18", "itraq4", "itraq8"]
    description: How the experiment was quantified. none = identification only, lfq = label-free, tmt.. / itraq.. = isobaric label and its number of channels. Sets the label modifications and runs the matching quantification
    default: "none"
  - name: enzyme
    type: enum
    values: ["trypsin", "lysc", "lysn", "glu-c", "arg-c", "asp-n", "chymotrypsin", "none"]
    description: Digestion enzyme (none = no enzyme specificity)
    default: "trypsin"
  - name: missed_cleavages
    type: string
    description: Number of allowed missed cleavages
    default: "2"
  - name: fixed_mods
    type: string
    description: Fixed modifications, comma-separated, each as "Name (site)", e.g. "Carbamidomethyl (C)". Label modifications (TMT, iTRAQ) are set by quantification and need not be listed
    default: "Carbamidomethyl (C)"
  - name: variable_mods
    type: string
    description: Variable modifications, comma-separated, each as "Name (site)", e.g. "Oxidation (M),Acetyl (Protein N-term),Phospho (STY)"
    default: "Oxidation (M),Acetyl (Protein N-term)"
  - name: precursor_tolerance
    type: string
    description: Precursor mass tolerance with its unit, e.g. "20 ppm" or "0.5 Da"
    default: "20 ppm"
  - name: fragment_tolerance
    type: string
    description: Fragment mass tolerance with its unit, e.g. "20 ppm" or "0.02 Da"
    default: "20 ppm"
  - name: fdr_threshold
    type: string
    description: False discovery rate for PSMs, peptides and proteins
    default: "0.01"
---

# Database search (FragPipe)

Runs FragPipe without its window: MSFragger search, MSBooster rescoring, Percolator,
ProteinProphet, FDR filtering, and IonQuant or TMT-Integrator when `quantification` asks for it.
The step's settings are written into a copy of FragPipe's own workflow for that kind of
experiment, so everything not set here keeps FragPipe's default.

FragPipe's location comes from `tools.yaml` (`programs: fragpipe`).

## Usage

```bash
python scripts/fragpipe_search.py --mzml_input mzml_folder --fasta_db human.fasta --output_dir search \
  --quantification tmt10 --fixed_mods "Carbamidomethyl (C)" --variable_mods "Oxidation (M)" \
  --precursor_tolerance "20 ppm" --fragment_tolerance "0.02 Da"
```

## Output

| File | What it is |
|------|------------|
| `protein_matrix.csv` | One row per protein, one column per sample. Label-free: MaxLFQ intensities (raw scale, 0 = not measured). TMT / iTRAQ: TMT-Integrator abundances (log2, normalized). No quantification: one column of intensities |
| `psm_search_results.tsv` | PSMs that pass the FDR (FragPipe's `psm.tsv`; reporter-ion intensities included for isobaric labels) |
| `peptides.tsv`, `proteins.tsv` | Peptides and proteins that pass the FDR |
| `search_summary.txt` | Counts, the settings used, and anything the script decided on its own |
| `_fragpipe/` | Everything FragPipe wrote, and the workflow and manifest it was given |

## Which file is which sample

The paper rarely says this in a form a program can read, so two optional files beside the
spectra say it:

- `samples.tsv`: `file <tab> experiment <tab> replicate`, one line per spectrum file. Fractions of
  one sample share an experiment name. Without it, label-free runs treat each file as a sample
  and labelled runs treat all files as one plex.
- a file ending `annotation.txt`: `channel sample`, one line per channel (`126 control_1`).
  Without it the channels are named `channel_126`, `channel_127N`, ...

## Modifications

Written as `Name (site)`. Known names include Carbamidomethyl, Oxidation, Acetyl, Phospho,
Deamidated, Methyl, Dimethyl, Trimethyl, GlyGly, Carbamyl, TMT6plex, TMTpro, iTRAQ4plex,
iTRAQ8plex. Any other can be given by mass: `79.96633 (STY)`. Sites are residue letters,
`N-term`, `C-term`, `Protein N-term` or `Protein C-term`.
