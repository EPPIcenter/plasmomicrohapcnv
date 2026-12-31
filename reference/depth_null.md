# Depth-stratified null

Coverage precision depends strongly on depth, so a single global
threshold is simultaneously too strict for deep samples and too lenient
for shallow ones. Reference samples are binned into quantiles of
`log10(depth)`; the median and MAD of the score within each bin are
interpolated to give every sample a depth-matched null centre and
spread.

## Usage

``` r
depth_null(score, depth, ref_samples, n_bin = 15, min_bin = 20)
```

## Arguments

- score:

  A data frame with `specimen_name` and `l2r`.

- depth:

  Named numeric vector of per-sample depth.

- ref_samples:

  Reference sample names.

- n_bin:

  Maximum number of quantile bins.

- min_bin:

  Bins with fewer samples than this are dropped.

## Value

A list of two functions, `med` and `sd`, each taking `log10(depth)`, and
`n_bin`, the number of bins actually used.

## Small reference sets

The number of bins is capped at what the reference set can actually fill
(`floor(n / min_bin)`), and where it cannot fill two the null degrades
to a single constant centre and width rather than failing. This matters
as soon as the null is a set of known negatives instead of the whole
cohort: a control panel of a few dozen samples cannot support fifteen
bins, and the unguarded version errors on the empty interpolation table
rather than saying so. A cohort-sized reference set is unaffected — 300
samples already support the full fifteen.
