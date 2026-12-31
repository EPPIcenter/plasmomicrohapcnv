# Estimate copy number, for a monoclonal cohort only

`$call()` answers one question — one copy, or more than one — and
answers it in a way that survives polyclonality. This answers a harder
one: how many copies. It inverts the centred log2 ratio back onto the
linear copy scale and assigns an integer state where the assay separates
that state from its neighbours.

## Usage

``` r
copy_number(
  calls,
  slope = 1,
  monoclonal = NULL,
  min_sep = 4,
  max_cn = 8,
  conf = 0.95
)
```

## Arguments

- calls:

  A call tibble from `MicrohapCNV$call()`, carrying `l2r`, `null_centre`
  and `null_sd`.

- slope:

  Log2 elevation per unit `log2(copies)`; see
  [`calibrate_cn_slope()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/calibrate_cn_slope.md).
  Leave at one unless controls say otherwise.

- monoclonal:

  Sample names known to be monoclonal. Rows outside this set are
  dropped.

- min_sep:

  Null SDs by which the assigned state must beat the runner-up.

- max_cn:

  Highest copy state considered.

- conf:

  Coverage of the reported interval.

## Value

A tibble with one row per retained sample: `cn_est` and its interval,
the assigned `cn_integer` (`NA` where no state clears the bar),
`cn_margin_sd` (how much better the assigned state fits than the
runner-up), `cn_fit_sd` (how far the assigned state sits from the
sample) and `cn_ambiguous`. Carries a `"cap"` attribute.

## This is only valid on monoclonal samples

The observed elevation is driven by two things at once: how many extra
copies are present, and what fraction of the infection carries them. A
sample sitting 0.585 above the two-copy level is equally consistent with
every parasite carrying three copies and with a subset carrying more.
Nothing in coverage separates the two, and this package does not use
complexity of infection, so the inversion is **not identifiable in
polyclonal infections**. Restrict the cohort to monoclonal samples by
whatever means you have — an estimated COI of one, a monoclonal control
— and pass them as `monoclonal`. Called without it, the function warns
and proceeds on the assumption that every sample is clonal.

On a polyclonal sample the estimate is a lower bound on the copy number
of the carrying strain, not an estimate of it.

## The cap, and what the interval covers

Integer assignment requires two things. The assigned state must fit at
least `min_sep` null SDs better than the runner-up, which is the same
bar
[`cn_resolution()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_resolution.md)
applies; and it must itself sit within `min_sep` SDs of the sample, so
that a sample no state describes is not handed the least bad one. The
second guard is what keeps a sample well below one copy — a deletion, a
collapsed library — from being reported as a confident single copy on
the strength of being even further from two.

Above
[`cn_cap()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_cap.md)
no state can clear the first bar and every sample reads `cn_ambiguous`.
That is the intended behaviour: the continuous `cn_est` is still
reported and is still semi-quantitative, but the integer is withheld
rather than guessed.

`cn_lo` and `cn_hi` propagate the width of the one-copy null and nothing
else. They do not carry uncertainty in `slope`, and they assume the null
width holds at the sample's own copy state, which is untested above one
copy.

## See also

[`cn_resolution()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_resolution.md),
[`cn_cap()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_cap.md),
[`calibrate_cn_slope()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/calibrate_cn_slope.md)
