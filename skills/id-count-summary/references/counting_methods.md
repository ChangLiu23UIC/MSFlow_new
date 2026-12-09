# Identification Counting Methods

This reference explains how the `id-count-summary` skill counts proteins,
peptides, and PSMs per sample, and how replicate samples are grouped and
summarized with standard deviation (SD) error bars.

## Overview

For each sample the skill reports three kinds of identification counts:

- **Proteins** — distinct protein groups identified in a sample.
- **Peptides** — distinct peptide sequences (or precursors) identified in a
  sample.
- **PSMs** — peptide-spectrum matches, i.e. individual matched spectra.

Proteins and peptides are typically read from a **wide intensity matrix**
(one row per protein/peptide, one column per sample). PSMs are typically read
from a **long table** (one row per matched spectrum).

## Counting from a wide matrix (`matrix` mode)

Function: `count_from_matrix(df, id_columns)`

A wide matrix has metadata columns (e.g. `Protein`, `Gene`, `Peptide`) plus one
numeric column per sample holding an intensity / abundance value. Sample columns
are everything that is **not** in `id_columns`.

A row counts toward a sample when its value in that sample column is:

1. **non-NaN** (the value is present, not missing), and
2. **non-zero** (the value is not exactly 0).

For sample *s* with *N* rows:

```
Count_s = sum over rows i of  I( x[i,s] is not NaN  AND  x[i,s] != 0 )
```

where `x[i,s]` is the value of row *i* in sample *s* and `I(.)` is 1 when the
condition holds and 0 otherwise. This treats both missing values and explicit
zeros as "not identified", matching the common convention for intensity matrices
such as FragPipe `combined_protein.tsv` and `combined_peptide.tsv`.

Applying this counting to a protein matrix gives the protein count per sample;
applying it to a peptide matrix gives the peptide count per sample.

## Counting from a long PSM table (`long` mode)

Function: `count_psms_long(df, run_column)`

A long PSM table (e.g. FragPipe `psm.tsv`) has one row per matched spectrum. The
PSM count for each run is simply the number of rows that belong to that run.
Rows are grouped by the run / spectrum-file column (default `Spectrum File`):

```
Count_run = number of rows where run_column == run
```

No NaN/zero filtering is applied here because every row already represents a
reported match.

## Replicate grouping and SD

Function: `summarize_counts(counts_df, group_regex=None)`

After counting, the tidy counts table has one row per (Sample, Level, Count).
Replicate samples can be collapsed into a single group:

- If `group_regex` is provided, the **first capture group** of the regex match
  becomes the group name. For example, with `^(.*?)_rep\d+$` the samples
  `Ctrl_rep1`, `Ctrl_rep2`, `Ctrl_rep3` all map to the group `Ctrl`.
- Samples that do not match the regex keep their own name as the group.
- If no regex is given, every sample is its own group (no aggregation).

For each (Group, Level) the skill computes:

- **Mean** — the average count across replicate samples in the group.
- **SD** — the sample standard deviation (pandas `.std()`, i.e. ddof=1) across
  replicates. For a group with a single replicate, SD is reported as `0`.
- **N** — the number of replicate samples in the group.

## Plotting

Function: `plot_counts(summary_df, output_file, title=...)`

The grouped bar chart places groups on the x-axis and draws one bar per level
(Protein / Peptide / PSM) within each group, with the identification count on the
y-axis. Bar height is the group **Mean**. Error bars show the **SD** and are only
drawn when `N > 1` (a single replicate has no meaningful spread). Figures are
saved at 300 DPI.

## Notes and caveats

- Zeros and NaNs are treated equivalently as "not identified" in matrix mode;
  this cannot distinguish "truly absent" from "below detection limit".
- Remove decoys and contaminants from the input before counting if you want
  target-only identification numbers.
- Standard deviation requires at least two replicates to be informative; with
  `N = 1` the error bar is omitted.
- Counting proteins and peptides requires running the count step once per level
  (once on the protein matrix, once on the peptide matrix), then concatenating
  the tidy CSVs before plotting if you want all levels on one chart.
