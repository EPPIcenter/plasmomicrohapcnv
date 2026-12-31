# Median-of-ratios size factors, in log2 space

Removes per-sample depth so that targets are comparable across samples.
A log-space, median-based analogue of the DESeq2 median-of-ratios
estimator, and more robust to composition than dividing by a sample's
total or median count.

## Usage

``` r
size_factor_normalize(cov_mat, sf_targets, ref_samples, pseudo = 0.5)
```

## Arguments

- cov_mat:

  Numeric matrix of counts, samples in rows, targets in columns.

- sf_targets:

  Character vector of target names used to estimate the size factors.
  Must exclude every locus under test and every other
  copy-number-variable locus; see
  [`vignette("getting-started")`](https://eppicenter.github.io/plasmomicrohapcnv/articles/getting-started.md).

- ref_samples:

  Character vector of sample names forming the reference set.

- pseudo:

  Pseudocount added before taking logs.

## Value

A list with `C`, the size-factor-corrected log2 matrix, and `sf`, the
per-sample log2 size factor.
