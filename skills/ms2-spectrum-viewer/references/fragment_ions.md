# MS2 b/y Fragment Ions

In a tandem MS (MS2) experiment a peptide precursor is fragmented, predominantly
along the backbone amide bonds, producing a ladder of **b-ions** (containing the
peptide N-terminus) and **y-ions** (containing the C-terminus). Matching an
observed MS2 spectrum to the theoretical b/y ladder of a candidate peptide is
the standard way to confirm an identification.

## Monoisotopic masses

Fragment m/z values are computed from monoisotopic residue masses (the mass of
the most abundant isotope of each atom). Constants used:

- Water (H2O): `18.010565` Da
- Proton: `1.007276` Da

The neutral monoisotopic mass of a peptide is:

```
peptide_mass = sum(residue masses) + water
```

## b- and y-ion m/z (singly charged)

For a peptide of length `n` there are `n - 1` b-ions and `n - 1` y-ions.

- **b-ion** (cumulative from the N-terminus):
  ```
  b_i = sum(residue masses of the first i residues) + proton
  ```
  So `b1 = mass(residue 1) + proton`.

- **y-ion** (cumulative from the C-terminus):
  ```
  y_i = sum(residue masses of the last i residues) + water + proton
  ```
  So `y1 = mass(last residue) + water + proton`.

Both series increase monotonically as more residues are added. For singly
charged ions the m/z equals the singly protonated mass shown above; for higher
charge states the mass would be `(neutral + z·proton) / z`.

## Complementarity

For a peptide of length `n`, the b- and y-ions are complementary:
`b_i + y_(n-i)` equals the protonated precursor mass plus a proton. This
relationship is useful for validating peak assignments.

## Annotation

Given an observed peak list (`m/z`, `intensity`), each theoretical b/y ion is
matched to the nearest peak within a mass tolerance (default 0.5 Da, appropriate
for low-resolution ion-trap MS2; use a tighter tolerance for high-resolution
data). The fraction of the b/y ladder matched, and the contiguity of the matched
series, indicate identification confidence.

## Caveats

- This computes standard backbone b/y ions only; it does not model a/c/x/z ions,
  neutral losses (water/ammonia), immonium ions, or internal fragments.
- Variable modifications shift the masses of modified residues and all ions that
  contain them — supply the modified sequence/masses to annotate PTM-bearing
  peptides.
