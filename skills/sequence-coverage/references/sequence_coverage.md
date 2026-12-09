# Sequence Coverage (SCV)

Sequence coverage is the percentage of a protein's amino-acid residues that are
spanned by at least one identified peptide. It is a per-protein, per-sample
quality and confidence metric: higher coverage means more of the protein
sequence was directly observed.

## Definition

```
% coverage = (number of residues covered by >= 1 peptide / protein length) * 100
```

A residue is "covered" if it falls within the span of any identified peptide
mapped back to the protein sequence.

## Method

1. Obtain the full protein sequence (from a FASTA file or supplied directly).
2. For each identified peptide of that protein, locate **every** occurrence of
   the peptide substring within the protein sequence (a peptide can occur more
   than once).
3. Mark all residues in each matched span as covered (a boolean mask the length
   of the protein).
4. Coverage % = covered residues / protein length × 100.

Matching is case-insensitive and exact at the sequence level. Peptides that do
not map to the supplied sequence (wrong protein, isoform mismatch, or sequence
variants) contribute no coverage and are effectively ignored.

## Worked example

- Protein: `PEPTIDEKSAMPLE` (14 residues)
- Identified peptide: `PEPTIDE`
- Covered residues: positions 1–7 → 7 of 14 → **50.0% coverage**

## Visualization

The coverage map draws the protein as a horizontal track along residue position,
shading covered residues. Reading the track shows which regions of the protein
were observed and which were missed (e.g. poorly ionizing or
post-translationally modified stretches).

## Caveats

- Coverage depends on digestion (enzyme, missed cleavages) and on which peptides
  pass identification thresholds — it is not a direct measure of protein
  abundance.
- Use the protein isoform/sequence that matches the search database; coverage
  against the wrong isoform will be underestimated.
- Shared (non-proteotypic) peptides may map to multiple proteins; coverage of a
  specific protein assumes the peptides supplied belong to it.
