# limma-style empirical-Bayes moderated t-test

The `--method limma` option replaces the default Welch two-sample t-test with a
limma-style moderated t-test (Smyth, 2004). This brings limma's variance
moderation to the Python two-group path without requiring R.

## Motivation

In a typical proteomics experiment each protein has only a handful of replicates,
so the per-protein sample variance is estimated with very few degrees of freedom
and is therefore noisy. A protein can appear "significant" simply because it has,
by chance, an unusually small estimated variance. Empirical-Bayes moderation
addresses this by **borrowing strength across proteins**.

## How it works

1. **Per-protein residual variance.** For each protein we compute the pooled
   two-group residual variance `s2` with `df_resid = n1 + n2 - 2` degrees of
   freedom.

2. **Fit a prior (`fit_fdist`).** The collection of `s2` values is modelled as a
   scaled F-distribution. By method of moments (limma's `fitFDist`) we estimate a
   prior variance `var_prior` and prior degrees of freedom `df_prior`, which
   summarize the typical variance across all proteins. The Newton solver
   `trigamma_inverse` inverts the trigamma function to recover `df_prior`.

3. **Shrink (`moderated_ttest`).** Each per-protein variance is shrunk toward the
   prior as a weighted average,

   ```
   s2_post = (df_prior * var_prior + df_resid * s2) / (df_prior + df_resid)
   ```

   Proteins with extreme variance estimates are pulled toward the pooled prior;
   the posterior variance always lies between the raw variance and the prior.

4. **Moderated t-statistic.** The t-statistic uses the moderated variance and is
   compared against a t-distribution with `df_resid + df_prior` degrees of
   freedom — the borrowed prior degrees of freedom give every test extra power.
   When `df_prior` is infinite (no usable spread in the variances), the
   posterior variance collapses to `var_prior` and the reference distribution
   becomes normal.

The raw p-values are then passed through the same Benjamini-Hochberg
multiple-testing correction and the same downstream output/plotting pipeline as
the Welch path.

## Scope and relationship to full limma

This is a focused reimplementation of limma's `eBayes`/`fitFDist` for a single
two-group comparison with no covariates. For the complete limma workflow —
arbitrary design matrices, contrasts, blocking, and trend/robust variants — use
the `limma-differential-expression` skill (which calls limma in R directly).

## Reference

Smyth, G. K. (2004). *Linear models and empirical Bayes methods for assessing
differential expression in microarray experiments.* Statistical Applications in
Genetics and Molecular Biology, 3(1), Article 3.
