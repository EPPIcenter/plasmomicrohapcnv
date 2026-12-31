# Call a deletion at one locus

A per-sample deletion call with a false-positive rate measured from your
own panel rather than assumed. Use it when the locus has no reciprocal
partner; if the event also raises coverage somewhere,
[`reciprocal_signal()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/reciprocal_signal.md)
is stronger, because a gain is positive evidence and a zero never is.

## Usage

``` r
call_deletion(
  cov,
  probes,
  norm_targets,
  panel = NULL,
  min_efficiency = NULL,
  max_probe_fpr = 0.01,
  max_sample_dropout = 0.02,
  calibration = NULL,
  rule = c("joint", "efficiency"),
  max_joint_fpr = 0.005,
  well_covered_fpr = 0.005,
  max_unconfirmed_zero = 0.1,
  ...
)
```

## Arguments

- cov:

  Sample x target count matrix.

- probes:

  Targets at the locus under test.

- norm_targets:

  Targets for the size factor and for calibration.

- panel:

  Optional
  [`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md),
  improving the joint-rate estimate.

- min_efficiency:

  Least counts per unit size factor a probe may yield. `NULL` (default)
  derives it from the calibration curve as the lowest threshold above
  which every bin meets `max_probe_fpr`. Pass a number to fix it.
  Deriving it is what makes this transfer between count types.

- max_probe_fpr:

  Error rate a probe must beat to be used, when `min_efficiency` is
  derived (`"efficiency"` rule).

- max_sample_dropout:

  Largest fraction of reliable normalisation targets a sample may
  already have at zero and still be called.

- calibration:

  A pre-computed
  [`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md).
  The calibration depends on the panel and the samples, not on the
  locus, so a screen over many loci should compute it once and pass it
  here rather than repeating it for every locus.

- rule:

  `"joint"` (default) or `"efficiency"`; see Details. Supplying
  `min_efficiency` implies `"efficiency"`.

- max_joint_fpr:

  Largest chance, per sample, that all its informative probes read zero
  by accident, for the sample to be callable (`"joint"`).

- well_covered_fpr:

  Curve rate at or below which a sample counts as seeing a probe well,
  for measuring the probe's own failure rate.

- max_unconfirmed_zero:

  Zero rate, among well-covered samples, beyond which a probe with no
  partner to confirm it is treated as failing rather than as deleted.
  Raise it where the event really is that common, and read
  `probes_unconfirmed` in the `"fpr"` attribute.

- ...:

  Passed to
  [`dropout_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_power.md).

## Value

A tibble, one row per sample, with `"probes"` and `"fpr"` attributes.

## Details

The call itself is simple – every probe at zero, in a sample that could
have shown otherwise. What decides "could have shown otherwise" is the
`rule`:

- `"joint"` (default):

  Each probe, in each sample, gets a false-dropout rate from the
  expected-count curve of
  [`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md)
  at that sample's expected count – or the probe's own measured failure
  rate, if that is higher (see *A probe's own failure rate*). A sample
  is callable when the chance that all its informative probes read zero
  by accident – the worst probe's rate times each other's rate x
  `co_dropout` – is at most `max_joint_fpr`. It is called deleted only
  if *every* probe with data reads zero: a flaky probe earns no credit
  in the probability, but requiring it to be zero can only add
  specificity.

- `"efficiency"`:

  The earlier rule: probes are usable above an efficiency floor
  (`min_efficiency`, derived from the efficiency curve if not given),
  and a sample is callable if its weakest usable probe expects at least
  that many counts. Passing `min_efficiency` selects this rule.

On ten truth-bearing cohorts across two amplicon panels, real and
in-silico, the joint rule found close to three times the deletions the
efficiency rule did at the same precision, cut false positives at a
multi-probe locus by an order of magnitude, and still refused a weak
single probe whose zeros the efficiency rule had correctly refused. The
thresholds were chosen on those data; treat them as a starting point.

## A probe's own failure rate

The calibration curve describes other targets. A probe can fail for
reasons of its own – polymorphism under a primer, repetitive sequence
that will not assemble – and no curve built elsewhere can see that. So
each probe's failure rate is measured in the samples that should see it
well (curve rate at most `well_covered_fpr`): how often it reads zero
*alone*, with no other probe of the locus that the sample sees well also
at zero. A real deletion removes neighbouring probes together; a failing
probe fails by itself. A single-probe locus has no partner to tell the
two apart: there its zeros are indistinguishable from the deletions
being looked for, so no own-rate is charged and the curve stands alone.
That is why a lone weak probe is rarely callable – its expected count is
low, so the curve itself refuses it – while a lone strong probe still
works. Reported per probe as `own_rate`, with `zero_well` and
`concordance`.

What matters is everything attached to it. `expected_fp` is the number
of calls the panel would have produced with no deletions present at all,
and it is the first thing to read: forty calls against two expected
false positives is a finding, and forty against thirty is not.

## Choosing probes

Efficiency decides whether a locus is callable, and the cliff is steep.
From
[`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md)
on development data, at the default sample gate:

|                             |                     |
|-----------------------------|---------------------|
| counts per unit size factor | false-positive rate |
| under 50                    | 1.1e-1              |
| 50 to 200                   | 5e-3 to 2e-2        |
| 200 to 400                  | 2.3e-3              |
| 400 to 800                  | 9.3e-4              |
| over 800                    | 7.3e-4              |

Hence `min_efficiency = 200` as a floor rather than a target. A probe
below it is not a weak probe, it is not a probe: at 11% error a
"deletion" from one carries essentially no information. Prefer one
strong probe to several weak ones – and note that a nearby probe is not
a second opinion, since a break that removes one usually removes both.

## See also

[`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md),
[`reciprocal_signal()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/reciprocal_signal.md),
[`deletion_blind_spot()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_blind_spot.md).

## Examples

``` r
nt <- setdiff(cnv_example$panel$target_name,
              cnv_example$panel$target_name[cnv_example$panel$gene_id %in%
                                          c("geneA", "geneB")])
m <- as.matrix(stats::xtabs(reads ~ specimen_name + target_name, cnv_example$counts))
d <- call_deletion(m, cnv_example$panel$target_name[
                        cnv_example$panel$gene_id == "geneB"], nt)
attr(d, "fpr")
#> # A tibble: 1 × 14
#>   rule  n_usable_probes max_joint_fpr co_dropout joint_fpr joint_fpr_upper
#>   <chr>           <dbl>         <dbl>      <dbl>     <dbl>           <dbl>
#> 1 joint               1         0.005          1   0.00105         0.00325
#> # ℹ 8 more variables: resolution_limit <dbl>, extrapolated <lgl>,
#> #   n_chronic <int>, probes_unconfirmed <int>, n_callable <int>,
#> #   n_called <int>, expected_fp <dbl>, excess_over_fp <dbl>
```
