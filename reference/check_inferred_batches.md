# Check inferred batches for contamination by the signal

The failure mode to rule out is a cluster defined *by* the duplication:
if a cluster's internal prevalence were high enough, its own median
would no longer be one copy and within-cluster centering would subtract
the signal.

## Usage

``` r
check_inferred_batches(groups, calls, max_prev = 0.2)
```

## Arguments

- groups:

  Named vector of cluster labels, from
  [`infer_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/infer_batches.md).

- calls:

  A data frame with `specimen_name`, `is_dup` and `callable`.

- max_prev:

  Prevalence above which a cluster is flagged.

## Value

A tibble, one row per cluster, with `FLAG` set where prevalence exceeds
`max_prev`.
