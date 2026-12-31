# Highest copy number the assay can still resolve

The copy state beyond which adjacent states are closer together than
`min_sep` null SDs, so no threshold separates them. Estimates above the
cap are not wrong so much as uninformative: the interval on them spans
several integers.

## Usage

``` r
cn_cap(null_sd, slope = 1, min_sep = 4, max_cn = 12)
```

## Arguments

- null_sd:

  Width of the one-copy null on the log2 scale, from a call's `null_sd`
  column. A vector is summarised by its median.

- slope:

  Observed log2 elevation per unit `log2(copies)`. One for a clean
  monoclonal cohort; see
  [`calibrate_cn_slope()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/calibrate_cn_slope.md).

- min_sep:

  Separation in null SDs required to call a pair resolvable.

- max_cn:

  Highest copy state to tabulate.

## Value

An integer: the largest `c` for which `c` and `c + 1` separate. `1L`
means even one versus two copies does not resolve; `max_cn` means the
cap was not reached within the range tabulated.

## Details

Report the cap alongside any copy-number result. It is a property of the
locus and the cohort's depth, not of the samples that happen to carry
high copy numbers, so it can be stated before any calling is done.
