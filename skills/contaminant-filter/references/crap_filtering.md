# cRAP / Contaminant Filtering

Before differential-expression analysis, common laboratory contaminants must be
removed from the protein/peptide table so they do not distort normalization,
fold-change estimates, or the volcano plot.

## What is cRAP?

**cRAP** ("common Repository of Adventitious Proteins") is a curated database of
proteins that frequently contaminate proteomics samples but are not part of the
biological system under study. It is maintained by the Global Proteome Machine
(GPM) and is routinely appended to search databases so contaminant spectra are
identified rather than mis-assigned to real proteins.

Typical cRAP entries include:

- **Keratins** — human skin/hair keratins (KRT1, KRT10, ...) introduced during
  sample handling.
- **Trypsin / Lys-C / other proteases** used for digestion.
- **Bovine serum albumin (BSA)** and other carrier proteins.
- **Streptavidin, casein, ovalbumin, lysozyme** and similar reagent proteins.

## Common identifier patterns

Contaminant and decoy entries are flagged in different ways depending on the
search engine and database, so the filter scans identifier and description columns
for several patterns (case-insensitive substring match):

| Pattern | Source / meaning |
|---------|------------------|
| `cRAP`     | cRAP database accession/header |
| `contam`   | "contaminant" headers (e.g. MaxQuant `__contaminant`) |
| `CON__`    | MaxQuant contaminant prefix |
| `Keratin`  | keratin description text |
| `REV_`     | reversed-sequence decoy prefix |
| `DECOY_`   | decoy prefix used by many tools |

The defaults are defined in `scripts/filter_contaminants.py` as `DEFAULT_PATTERNS`
and can be overridden with `--patterns`. Both the identifier columns
(`--id_columns`, default `Protein Gene`) and an optional description column
(`--description_column`, default `Description`) are scanned.

## How filtering is applied

`filter_crap(df, id_columns, patterns, description_column)` returns a tuple
`(clean_df, removed_df)`:

- `clean_df` — rows with no contaminant/decoy match, used for downstream analysis.
- `removed_df` — the rows that were dropped, so the removal can be audited.

The row counts always satisfy `len(clean_df) + len(removed_df) == len(df)`.

## Notes

- Decoy entries (`REV_`, `DECOY_`) should already be removed during FDR control,
  but filtering them again here is harmless and guards against leftover rows.
- If your pipeline already filtered contaminants upstream, running this step is a
  no-op (zero rows removed) and serves as a safety check.
- Always review `removed_output` to confirm no genuine proteins of interest share a
  substring with a contaminant pattern (e.g. a real gene name containing "contam"
  is extremely unlikely but worth a glance).
