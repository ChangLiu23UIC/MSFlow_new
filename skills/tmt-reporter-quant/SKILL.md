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
  - "*.mzML"
  - "*.tsv"
outputs:
  - "protein_matrix.csv"
  - "psm_reporter_intensities.csv"
  - "tmt_quant_log.txt"
parameters:
  - name: input
    type: string
    description: Search results table (with reporter ions) or mzML directory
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
    description: JSON mapping of channel label to sample name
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

Aggregate reporter-ion intensities from isobaric-labeled search results into a
protein-by-channel intensity matrix.

## Usage

```bash
python scripts/tmt_quant.py --input search_results.tsv --plex tmt16 \
  --channel_map '{"126":"ctrl_1","127N":"ctrl_2","134N":"case_8"}' \
  --reference_channel 126 --output quant/
```

## Parameters

| Name | Type | Required | Default | Description |
|------|------|----------|---------|-------------|
| input | string | yes | - | Search results or mzML directory |
| output | string | yes | - | Output matrix path |
| plex | enum | yes | - | tmt6/10/11/16/18, itraq4/8 |
| channel_map | string | no | - | JSON channel → sample map |
| reference_channel | string | no | - | Denominator channel for ratios |
| normalization | enum | no | median | median, sum, none |
| min_reporter_intensity | number | no | 0 | Min reporter intensity filter |

## Process

1. Read PSM-level reporter-ion intensities for the declared plex.
2. Filter low-intensity reporters and map channels to samples.
3. Roll up PSM → peptide → protein intensities.
4. Normalize across channels; optionally compute reference-channel ratios.

## Output Files

- `protein_matrix.csv` — protein-by-channel intensities (downstream-ready).
- `psm_reporter_intensities.csv` — PSM-level reporter values.
- `tmt_quant_log.txt` — parameters and channel summary.

## Notes

- Output feeds `contaminant-filter` → `log2-transform` → statistical analysis.
- For label-free runs use the search engine's intensities directly instead.
