# Quantile Normalization

Quantile normalization is a non-parametric normalization method that forces
every sample (column) in an intensity matrix to share an **identical**
intensity distribution. After normalization, the sorted values of any two
samples are equal; only the assignment of values to features (rows) differs.

## When to use it

- Use it when you want to remove technical, sample-to-sample distributional
  differences (e.g. differences in median, spread, or overall shape) that are
  not biologically meaningful.
- It is a common preprocessing step in proteomics and transcriptomics,
  typically applied to **log2-transformed** intensities before differential
  expression testing with tools such as `limma`.
- Apply it **after** the log2 transform, so the shared reference distribution
  is built on the variance-stabilized (log) scale.
- It assumes the bulk of features are not changing between samples. If a large
  fraction of features genuinely differ, quantile normalization can mask real
  biological signal — prefer a milder method (e.g. median centering) in that
  case.

## Algorithm (rank / averaging)

For a matrix with `n` features (rows) and `m` samples (columns):

1. **Rank** the values within each sample column. Ties receive the *average*
   of the ranks they span (pandas `Series.rank(method="average")`).
2. **Build the reference distribution.** Sort each sample column
   independently, then take the mean across samples at every rank position.
   This produces one reference value per rank (`1 .. n`): the average of all
   the largest values, the average of all second-largest values, and so on.
3. **Map back.** Replace each original value with the reference value at its
   rank. Because tied values can produce fractional ranks (e.g. `1.5`), the
   reference is interpolated linearly at those fractional positions, which
   keeps tied inputs mapped to a single averaged output.
4. **Missing values.** `NaN` entries are excluded from ranking and from the
   reference mean, and are left in place in the output.

The result is a new matrix in which every sample column has the same set of
sorted values (the reference distribution), while each feature keeps its
relative ordering within its sample.
