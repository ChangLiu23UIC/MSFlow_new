---
name: ms2-spectrum-viewer
description: >
  Compute theoretical singly-charged b- and y-ion m/z values for a peptide and
  annotate an observed MS2 spectrum (a peak list of mz,intensity) by matching
  peaks to those fragments within a mass tolerance. Use to verify a peptide
  identification by fragmentation, to generate an annotated fragment-ion table,
  or to render a labeled MS2 stem plot. Triggers include "annotate this MS2
  spectrum", "what are the b/y ions for peptide X", or confirming a PSM.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
outputs:
  - "*.csv"
  - "*.png"
  - "*.pdf"
  - "*.svg"
parameters:
  - name: peptide
    type: string
    description: Peptide sequence (one-letter amino-acid codes)
    required: true
  - name: spectrum
    type: string
    description: MS2 peak list CSV/TSV with mz and intensity columns
    required: false
  - name: tolerance
    type: number
    description: Match tolerance in Da for assigning peaks to theoretical ions
    default: "0.5"
  - name: output_table
    type: string
    description: Output CSV of theoretical ions (and matches when a spectrum is given)
    required: false
  - name: output_plot
    type: string
    description: Output annotated spectrum image (PNG/PDF/SVG); requires a spectrum
    required: false
---

# MS2 Spectrum Viewer / Fragment-Ion Annotation

Compute theoretical b/y fragment ions for a peptide and annotate an MS2 spectrum
to verify the identification by fragmentation.

**Script**: `scripts/fragment_ions.py` (`peptide_mass`, `compute_by_ions`, `annotate_spectrum`, `plot_annotated_spectrum`)
**Reference**: `references/fragment_ions.md`

## Usage

Fragment-ion table only (no spectrum):

```bash
python scripts/fragment_ions.py --peptide PEPTIDER --output_table ions.csv
```

Annotate an observed spectrum and draw the labeled plot:

```bash
python scripts/fragment_ions.py --peptide PEPTIDER \
  --spectrum scan_1234.csv --tolerance 0.5 \
  --output_table matches.csv --output_plot spectrum.png
```

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--peptide` | Peptide sequence (one-letter codes) | required |
| `--spectrum` | MS2 peak list CSV/TSV (mz, intensity) | none |
| `--tolerance` | Match tolerance in Da | `0.5` |
| `--output_table` | Output CSV of ions/matches | prints to stdout if omitted |
| `--output_plot` | Output annotated spectrum image | none |

## Process

1. Compute monoisotopic b- and y-ion m/z (singly charged) for the peptide; for a
   peptide of length n there are n-1 of each. Also report the neutral
   monoisotopic peptide mass.
2. If `--spectrum` is given, load the peak list (mz/intensity columns auto-detected,
   falling back to the first two columns) and match each theoretical ion to the
   closest peak within `--tolerance` Da, recording observed m/z, intensity, and
   mass error.
3. Merge matches into the ion table and report how many of the theoretical ions
   matched.
4. If `--output_plot` is given, draw an MS2 stem plot with all peaks in grey and
   matched b-ions (red) / y-ions (blue) highlighted and labeled.
5. Write the ion/match table to `--output_table`, or print it if not given.

## Examples

### Just the theoretical ions

```bash
python scripts/fragment_ions.py --peptide SAMPLER
```

### Tighter tolerance for high-res data

```bash
python scripts/fragment_ions.py --peptide PEPTIDER \
  --spectrum scan.tsv --tolerance 0.02 --output_plot annotated.png
```

## Output Files

- `*.csv` (`--output_table`) — theoretical ions, plus observed m/z, intensity, and
  mass error for matched ions when a spectrum is supplied.
- `*.png` / `*.pdf` / `*.svg` (`--output_plot`) — annotated MS2 stem plot.

## Notes

- Only singly-charged b/y ions for the 20 standard residues are computed; no
  modifications, neutral losses, or higher charge states.
- The peak list reader recognizes `mz`/`m/z` and `intensity`/`int` column names
  (case-insensitive); otherwise it uses the first two columns.
- See `references/fragment_ions.md` for the fragment-ion mass definitions.
