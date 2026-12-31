# Prevalence on a callable denominator

Samples that cannot support a call belong in neither the numerator nor
the denominator. Using every QC-passing sample instead understates
prevalence.

## Usage

``` r
prevalence(calls, by = NULL)
```

## Arguments

- calls:

  A data frame with `is_dup` and `callable`.

- by:

  Optional grouping columns.

## Value

A tibble with the callable denominator, count, prevalence and an exact
binomial interval.
