# Duplication-calling threshold for one score vector

The threshold is stated in **null standard deviations above the one-copy
level**. Working in null-SD units rather than raw log2 makes `z_call`
mean the same thing on probes of different quality; a threshold fixed in
log2 is implicitly *looser* on noisier probes, which is backwards.

## Usage

``` r
call_threshold(
  v,
  ref_neg,
  z_call = 4,
  dup_l2r = 0.9,
  min_headroom = 1.5,
  rule = c("midpoint", "headroom")
)
```

## Arguments

- v:

  Named numeric vector of per-sample log2 ratios.

- ref_neg:

  Null sample names.

- z_call:

  Threshold in null SDs.

- dup_l2r:

  Log2 ratio a true duplication produces.

- min_headroom:

  Passed to
  [`z_for_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/z_for_locus.md).

- rule:

  Threshold rule, passed to
  [`z_for_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/z_for_locus.md).

## Value

A list carrying the threshold and the quantities needed to judge it:
`dup_sep`, `z_call`, `headroom`, `status`, and the empirical null
exceedance.

## Details

Raising `z_call` costs sensitivity and buys precision, very
asymmetrically at low prevalence — negatives outnumber positives
heavily, so PPV moves a long way while sensitivity barely does, until
`z_call` approaches `dup_sep`, where true events start dropping out
quickly. Where several loci are required together, each can be relaxed:
the conjunction supplies the specificity.
