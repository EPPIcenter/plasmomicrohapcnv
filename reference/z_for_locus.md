# Per-locus threshold in null SDs, honouring the coherence constraint

A true duplication sits `dup_sep` null standard deviations above the
null centre, so a threshold above that **cannot be met by a real
event**:

## Usage

``` r
z_for_locus(
  dup_sep,
  z_call = 4,
  min_headroom = 1.5,
  rule = c("midpoint", "headroom")
)
```

## Arguments

- dup_sep:

  Null SDs between one and two copies at this locus.

- z_call:

  Panel default threshold.

- min_headroom:

  Headroom required to use `z_call`. Used only by `rule = "headroom"`.

- rule:

  `"midpoint"` or `"headroom"`; see Details.

## Value

The threshold to use, in null SDs.

## Details

\$\$z\_{call} \< dup\\sep\$\$

Two rules are available.

- `"midpoint"` (default):

  `min(z_call, dup_sep / 2)`. The threshold is the one-/two-copy
  midpoint – the maximum-likelihood boundary under equal priors – until
  that midpoint reaches `z_call`, which happens at
  `dup_sep = 2 * z_call`. Above that `z_call` applies. The threshold
  rises continuously with `dup_sep`, and in log2 units it never rises
  above half the duplication level, so a locus whose null tightens never
  becomes less sensitive.

- `"headroom"`:

  The rule used during development: `z_call` wherever it leaves at least
  `min_headroom` below `dup_sep`, the midpoint otherwise. It is
  **discontinuous** at `dup_sep = z_call + min_headroom` (5.5 by
  default). There the threshold jumps from half the duplication level to
  about 0.7 of it, so improving a locus's null can raise its threshold
  and cost sensitivity. Kept so earlier results can be reproduced.

Why the midpoint is kept up to `2 * z_call`: the threshold's main
consumer is the multi-locus conjunction in `$call_segment()`, where the
specificity comes from agreement between loci rather than from each
locus's threshold. On synthetic cohorts, at a matched false-positive
rate, the midpoint rule allocated errors across loci of differing
quality as well as the likelihood-ratio optimum did, and better than the
headroom rule. On two real panels it raised two-locus spike-in power by
between 1 and 11 points and added a few percent more calls. Of the added
calls that could be checked against independent variant evidence, most
were supported and one was a likely false positive. Use `"headroom"`
where specificity matters more than that sensitivity.

The default `z_call` of 4 is not fitted to any truth set: it is the same
value as the callability floor.

## Examples

``` r
z_for_locus(c(4, 5.4, 5.6, 8, 10))
#> [1] 2.0 2.7 2.8 4.0 4.0
z_for_locus(c(4, 5.4, 5.6, 8, 10), rule = "headroom")   # jumps at 5.5
#> [1] 2.0 2.7 4.0 4.0 4.0
```
