# Calibrate deletion calling against loci believed present

Every normalisation target is a locus assumed present in every sample,
so every zero at one is a false positive for a deletion call. A panel
with a few hundred of them is a calibration set, and it is a far better
guide than the fitted zero probability, which ran 12 to 446 times
optimistic in development.

## Usage

``` r
deletion_calibration(
  cov,
  norm_targets,
  panel = NULL,
  max_sample_dropout = 0.02,
  breaks = NULL,
  chronic_ratio = 10,
  min_bin_obs = 500
)
```

## Arguments

- cov:

  Sample x target count matrix.

- norm_targets:

  Targets believed present in every sample.

- panel:

  Optional
  [`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md),
  used to group targets into loci for the joint-rate estimate. Without
  it, `co_dropout` is not estimated.

- max_sample_dropout:

  Sample gate, as in
  [`dropout_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_power.md).

- breaks:

  Efficiency bin edges. `NULL` (default) uses deciles of the observed
  efficiency, which adapts to the scale of the counts. Fixed edges
  assume a scale: UMI counts and read counts are not comparable, since a
  UMI is a molecule and a read is a read, and on development data a
  whole MIP panel sat inside what would have been the lowest fixed bin
  while being more accurate than an amplicon panel at the same nominal
  efficiency.

- chronic_ratio:

  A normalisation target that reads zero more than this many times as
  often as its own expected counts predict is *chronic*: it fails for a
  reason of its own, not for want of depth, and is left out of
  `by_expected`. Reported in `chronic`.

- min_bin_obs:

  Fewest observations an expected-count bin may hold; sparse bins are
  merged into their upper neighbour.

## Value

A list: `by_efficiency` and `by_expected` (tibbles), `breaks` (the
efficiency bin edges used, so a caller can place new probes on the same
curve), `min_observed` (the lowest efficiency measured), `chronic`
(targets left out of `by_expected`), `co_dropout` (the observed joint
rate over the independence prediction), and `n_samples`.

## Details

Two numbers come out, and both were surprises worth having measured:

- Efficiency governs everything:

  False-positive rate falls roughly two orders of magnitude from the
  weakest probes to the strongest. On development data, probes yielding
  under 50 counts per unit size factor were wrong 11% of the time –
  unusable at any depth or threshold – while probes above 400 sat near
  1e-3.

- Dropout is correlated within a sample:

  Requiring `k` probes to be zero is nothing like as strong as
  multiplying `k` rates together. On development data the observed joint
  rate ran between 9 and 170 times the independence prediction,
  depending on which probes were compared – so two probes bought about
  one order of magnitude rather than three. Whatever the exact figure,
  assuming independence understates the false-positive rate by orders of
  magnitude. `co_dropout` measures it for your panel.

## Two curves

`by_efficiency` bins *targets* by their efficiency (counts per unit size
factor) – the curve the `"efficiency"` rule of
[`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md)
reads. `by_expected` bins *observations* by their expected count, size
factor x efficiency, which is what a zero in one sample actually depends
on, and is the curve the default `"joint"` rule reads. Measured across
two amplicon panels, real and in-silico, the dropout rate falls smoothly
with expected count, while the bottom efficiency bin was decided by a
handful of targets failing for reasons of their own – on one panel three
targets carried 90% of its zeros. Those are the `chronic` targets.
Expected-count bins are spaced in log2 half-steps over the observed
range, so no count scale is assumed.

## Examples

``` r
if (FALSE) { # \dontrun{
cal <- deletion_calibration(cov, norm_targets, panel)
cal$by_efficiency
} # }
```
