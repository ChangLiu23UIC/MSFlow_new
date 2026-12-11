---
name: tmt-reporter-quant
description: >
  Quantify proteins from isobaric-labeled (TMT / iTRAQ) experiments using
  reporter-ion intensities in the MS2/MS3 spectra of search results. Use for
  multiplexed labeled experiments to turn PSM-level reporter intensities into a
  protein-by-channel intensity matrix, with optional channel normalization and
  reference-channel ratios.
inputs:
  - "*_search_results.tsv"
  - "psm*.tsv"
outputs:
  - "protein_matrix.csv"
  - "psm_reporter_intensities.csv"
  - "psm_counts.csv"
  - "tmt_quant_log.txt"
parameters:
  - name: input
    type: string
    description: PSM table from the database search, with one reporter-ion intensity column per channel (the search must be run with quantification set to the label)
    required: true
  - name: output
    type: string
    description: Output path or directory for the quantification matrix
    required: true
  - name: plex
    type: enum
    values: ["tmt6", "tmt10", "tmt11", "tmt16", "tmt18", "itraq4", "itraq8"]
    description: Labeling reagent and multiplex size
    required: true
  - name: channel_map
    type: string
    description: 'JSON mapping of channel label to sample name, e.g. {"126": "control_1", "127N": "treated_1"}'
  - name: reference_channel
    type: string
    description: Channel used as the denominator for ratio quantification
  - name: normalization
    type: enum
    values: ["median", "sum", "none"]
    description: Cross-channel normalization method
    default: "median"
  - name: min_reporter_intensity
    type: number
    description: Minimum reporter intensity for a PSM to be quantified
    default: "0"
---

# TMT / iTRAQ Reporter-Ion Quantification

Turn the reporter-ion intensities in the search's PSM table into a protein-by-channel matrix.

## Usage

```bash
python scripts/tmt_quant.py --input psm_search_results.tsv --plex tmt16 \
  --channel_map '{"126":"ctrl_1","127N":"ctrl_2","134N":"case_8"}' --output protein_matrix.csv
```

## What it does

1. Reads the PSM table written by `mzml-database-search` when its `quantification` is a label
   (`tmt10`, `tmt16`, ...). Each channel is a column named `Intensity <sample>`.
2. Leaves out decoys, contaminants, PSMs shared between proteins, PSMs with precursor purity
   below 0.5, and PSMs with no reporter signal (or none reaching `min_reporter_intensity`).
3. Adds the intensities up per protein.
4. Evens out the channels: each is scaled so the channel medians (or sums) are equal. Channels
   with almost no signal are taken as unused and left out of this.
5. With `reference_channel`, divides every channel by that one.

## Output

| File | What it is |
|------|------------|
| `protein_matrix.csv` | Protein, gene, one column per channel. Summed intensities on the raw scale (not log-transformed), or ratios to the reference channel. Empty where there was no signal |
| `psm_counts.csv` | Number of PSMs behind each protein |
| `psm_reporter_intensities.csv` | The PSMs that were used, with their intensities |
| `tmt_quant_log.txt` | What was left out and the scaling applied to each channel |

The search step also writes a `protein_matrix.csv` of its own for labelled runs (TMT-Integrator:
log2, normalized, virtual reference). Use this step instead when the paper summed reporter
intensities itself, used a reference channel, or when the channels need naming.
