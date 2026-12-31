# Fit an intercept-only negative-binomial GLM per target

With a log size-factor offset, fitted by maximum likelihood on the
reference samples.
[`MASS::theta.ml`](https://rdrr.io/pkg/MASS/man/theta.md.html) gives the
exact ML dispersion for this model, so this is a real NB GLM fit
computed without the iteration machinery.

## Usage

``` r
fit_nb(cov, sf_lin, ref_samples, min_theta = 0.5)
```

## Arguments

- cov:

  Count matrix, samples in rows.

- sf_lin:

  Per-sample linear size factors (`2^sf`).

- ref_samples:

  Reference sample names.

- min_theta:

  Floor on the dispersion parameter.

## Value

A list with `mu` and `theta`, both named by target.

## Details

The point is the per-observation standard error it enables: probe depth
within a locus varies by more than an order of magnitude, and an
unweighted mean lets a 6-count probe carry the same weight as a
200-count one. In development the weighted statistic more than doubled
detection power at two copies.
