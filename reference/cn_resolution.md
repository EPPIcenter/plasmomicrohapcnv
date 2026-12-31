# Adjacent copy states, and how far apart the assay puts them

Copy states compress in log space. One extra copy is a full log2 unit
from one copy to two, 0.585 from two to three, 0.415 from three to four
and 0.322 from four to five, so resolving the higher states needs a
proportionally quieter assay: 1.7x the resolution for two versus three,
2.4x for three versus four. This reports where a given locus runs out.

## Usage

``` r
cn_resolution(null_sd, slope = 1, min_sep = 4, max_cn = 8)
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

A tibble, one row per adjacent pair, with the log2 step, its size in
null SDs and whether it clears `min_sep`.

## Details

`sep_sd` is the separation between adjacent states in null standard
deviations, the same units `dup_sep` is in — indeed `dup_sep` is the
first row of this table. A pair is called resolvable on the same
criterion the caller uses for one versus two copies, so a locus with
`dup_sep` 6.4 resolves two from three only if 6.4 x 0.585 clears
`min_sep`.

## What this does not include

The separation is a property of the assay. It says nothing about whether
the *sample* is one the estimate can be inverted for — see
[`copy_number()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/copy_number.md)
for why that requires a monoclonal cohort.

## See also

[`cn_cap()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_cap.md),
[`copy_number()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/copy_number.md)
