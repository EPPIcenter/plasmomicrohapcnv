# Log2 ratios and inverse-variance weights from the NB fit

The delta method turns the fitted mean and dispersion into a
per-observation variance on the log2 ratio, so low-depth observations
are down-weighted rather than counted equally.

## Usage

``` r
nb_ratio(cov, sf_lin, nb)
```

## Arguments

- cov:

  Count matrix.

- sf_lin:

  Per-sample linear size factors.

- nb:

  Output of
  [`fit_nb()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/fit_nb.md).

## Value

A list with `R` (log2 ratios) and `W` (weights), both matrices with the
shape of `cov`.
