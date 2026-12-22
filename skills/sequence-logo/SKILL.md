---
name: sequence-logo
description: >
  Sequence logo and motif analysis of the residues around a site
  (phosphosite, other modification site, protease cleavage site, start codon):
  draws frequency and information-content (bits, WebLogo-style) logos from
  aligned sequence windows, compares them with a background set in the manner
  of iceLogo / dagLogo / Two Sample Logo (percentage difference per position
  and residue, Fisher's exact, t-test or z-test, only significant residues
  drawn), and counts the fraction of sites that match a motif pattern such as
  proline-directed S/T-P or basophilic R-x-x-S/T. Use when a paper shows a
  sequence logo, motif enrichment around sites, or cleavage specificity. Takes
  a column of windows, or sites (protein, position) plus a FASTA to cut the
  windows from.
inputs:
  - "*.csv"
  - "*.tsv"
  - "*.txt"
  - "*.xlsx"
  - "*.fasta"
  - "*.fa"
outputs:
  - "logo_information.png"
  - "logo_frequency.png"
  - "position_frequencies.csv"
  - "*.png"
  - "*.csv"
parameters:
  - name: input
    type: string
    description: Table with a column of aligned sequence windows, or a plain list of equal-length sequences (one per line), or a table of sites with protein and position columns when input_fasta is given
    required: true
  - name: input_background
    type: string
    description: Background set of aligned windows of the same length (for example all identified sites, or the not-regulated sites), read like input
  - name: input_fasta
    type: string
    description: Protein FASTA to cut the windows from, when the input has protein and position columns and no window column
  - name: output_dir
    type: string
    description: Folder for the logos and tables
    required: true
  - name: sequence_column
    type: string
    description: Column holding the aligned windows
    default: "Sequence window"
  - name: background_column
    type: string
    description: Window column of the background table (default the same as sequence_column)
  - name: protein_column
    type: string
    description: Column with the protein identifier as in the FASTA (whole name, accession or entry name), to cut windows
    default: "Protein"
  - name: position_column
    type: string
    description: Column with the position of the site in the protein, counted from 1
    default: "Position"
  - name: site_type
    type: enum
    values: ["residue", "bond_before", "bond_after"]
    description: What the position names when cutting windows. residue puts that residue at the centre (modification sites); bond_before and bond_after centre on the peptide bond before or after it (cleavage sites, P4 to P4')
    default: "residue"
  - name: flank
    type: integer
    description: Residues kept each side of the centre. Default 7 when cutting from a FASTA; windows given ready are trimmed to it only when set
  - name: alphabet
    type: enum
    values: ["protein", "dna", "rna"]
    description: Letters counted; anything else (padding, X) is ignored
    default: "protein"
  - name: deduplicate
    type: boolean
    description: Count each distinct window once
    default: "false"
  - name: test
    type: enum
    values: ["fisher", "t-test", "z-test"]
    description: Test for the comparison with the background. fisher is Fisher's exact test on counts; t-test is Welch's t on presence/absence per sequence; z-test is iceLogo's test against the background frequency
    default: "fisher"
  - name: p_threshold
    type: number
    description: p-value at or below which a residue is drawn in the difference logo
    default: "0.05"
  - name: adjust_p
    type: boolean
    description: Apply the threshold to Benjamini-Hochberg adjusted p-values (over all positions and residues) instead of raw p
    default: "false"
  - name: fasta_background
    type: boolean
    description: Use the overall residue composition of input_fasta as the background at every position (iceLogo's static reference), when no background windows are given
    default: "false"
  - name: motifs
    type: string
    description: Motif patterns to count, comma-separated. One element per position separated by "-"; alternatives as S/T or [ST]; x is any residue; * marks the element at the centre (first element if unmarked). Examples "S/T-P", "R-x-x-S/T*"
  - name: title
    type: string
    description: Title on the logos
---

# Sequence logo and motif around a site

Counts residues at each position of a set of aligned windows and draws them
as logos; with a background set, shows which residues are over- or
under-represented; with motif patterns, reports what fraction of sites carry
each motif.

## Usage

Logo of MaxQuant sequence windows, trimmed to +/-7, with the share of
proline-directed sites:

```bash
python scripts/sequence_logo.py --input regulated_sites.csv --output_dir logo \
  --sequence_column "Sequence window" --flank 7 --motifs "S/T-P,R-x-x-S/T*"
```

Regulated sites against all quantified sites (iceLogo-style):

```bash
python scripts/sequence_logo.py --input up_sites.csv --input_background all_sites.csv \
  --output_dir logo --test fisher --p_threshold 0.05
```

Cleavage sites from peptide N-termini, cut from the FASTA (P4 to P4'):

```bash
python scripts/sequence_logo.py --input neo_n_termini.csv --input_fasta proteome.fasta \
  --protein_column Protein --position_column Start --site_type bond_before \
  --flank 4 --fasta_background --test z-test --output_dir cleavage_logo
```

## Options

| Parameter | Meaning | Default |
|-----------|---------|---------|
| `--sequence_column` | column of aligned windows | `Sequence window` |
| `--input_fasta`, `--protein_column`, `--position_column`, `--site_type` | cut windows from a FASTA | -, `Protein`, `Position`, `residue` |
| `--flank` | residues each side of the centre | 7 when cutting |
| `--alphabet` | `protein`, `dna`, `rna` | `protein` |
| `--deduplicate` | count each distinct window once | off |
| `--input_background`, `--background_column` | background windows | - |
| `--fasta_background` | background = composition of the FASTA | off |
| `--test` | `fisher`, `t-test`, `z-test` | `fisher` |
| `--p_threshold`, `--adjust_p` | which residues are drawn | 0.05, raw p |
| `--motifs` | patterns to count | - |

Windows must all have the same length. With an odd length the middle residue
is position 0; with an even length the centre is a bond and positions run
-k..-1, +1..+k (P1 is -1, P1' is +1), and a motif's centre element is at +1.
Windows cut near a protein end are padded with `_`, which is not counted.

## Output files

- `logo_frequency.png`: letters stacked by frequency at each position.
- `logo_information.png`: information content in bits, each letter at
  frequency x information, with the small-sample correction of Schneider &
  Stephens as in WebLogo.
- `position_frequencies.csv`: `position`, `residue`, `count`, `n`,
  `frequency`, `information_bits`, `height_bits` (the numbers of both logos).
- `logo_difference.png` and `position_differences.csv` (with a background):
  per position and residue `percent`, `background_percent`, `difference`
  (percentage points), `p_value`, `adj_p_value`, `significant`. Only
  significant residues are drawn, over-represented above the axis.
- `motif_matches.csv` (with `--motifs`): `motif`, `n_sequences`, `n_matching`,
  `fraction`; with background windows also the background fraction and a
  Fisher's exact `p_value`.
- `windows.csv`: the windows used, with one True/False column per motif (use
  `filter-table` on it to keep, for example, only S/T-P sites).

## Where it differs from the original programs

- iceLogo's own statistic is the `z-test` option (the background frequency
  gives the standard deviation); `fisher` is the default here because it stays
  exact for small sets. iceLogo offers fold change and other scorings; only
  the percentage difference is drawn.
- Logos are drawn with matplotlib letter outlines scaled to height, so letter
  shapes differ slightly from WebLogo; the heights are the same numbers.
- The amino-acid background of the information logo is uniform (log2 20), as
  in WebLogo's default without composition adjustment.

## What it does not do

- No de novo motif discovery (motif-x, MoMo, MEME, pLogo's binomial motif
  extraction): motifs are counted only when you name them.
- No alignment: sequences must already be aligned windows, or be cut around a
  position from a FASTA.
- No kinase assignment from the motif (see `kinase-substrate-enrichment`), and
  no consensus clustering of sequences.
