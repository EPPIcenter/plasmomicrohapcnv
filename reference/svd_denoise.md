# Remove latent sample factors

Residual sample-level structure from capture efficiency and depth is
removed by singular value decomposition. Loadings are fitted on
`fit_targets` only, so a focal amplification cannot define a component
that is then subtracted from itself; the resulting basis is then removed
from every target.

## Usage

``` r
svd_denoise(R, k, fit_targets)
```

## Arguments

- R:

  Matrix of log2 ratios.

- k:

  Number of components to remove. 0 disables.

- fit_targets:

  Targets used to fit the loadings; never include a locus under test.

## Value

`R` with the first `k` sample-space components removed.
