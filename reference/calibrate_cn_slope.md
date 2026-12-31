# Calibrate the log2-per-copy slope from samples of known copy number

The default slope of one assumes a doubling of template gives a full
log2 unit. Where controls of known copy number are available, fit it
instead: a regression of the centred log2 ratio on `log2(copies)`
through the origin, which is forced through the one-copy point because
that is where the null was centred.

## Usage

``` r
calibrate_cn_slope(l2r, cn)
```

## Arguments

- l2r:

  Centred log2 ratios (a call's `l2r` minus its `null_centre`).

- cn:

  Known copy number for the same samples, positive.

## Value

A list with `slope`, its standard error, `n`, and `r_squared`.

## Do not use `dup_l2r` as the slope

The package's `dup_l2r` default of 0.90 is not this quantity. It absorbs
the attenuation seen in polyclonal field samples, where only part of the
infection carries the extra copy, and is deliberately empirical.
Dividing by it in a monoclonal cohort inflates every estimate — a sample
at a true two copies would read 2.16. A slope below one here means the
*assay* compresses, which is a different claim and needs controls to
support it.
