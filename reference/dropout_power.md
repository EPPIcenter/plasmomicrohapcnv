# Power to detect a deletion

Whether a sample could have supported a deletion call at a locus, and
what a zero there would mean. This is the deletion-side analogue of
[`probe_summary()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/probe_summary.md),
but it asks a different question, because deletions are not the mirror
image of duplications.

## Usage

``` r
dropout_power(
  cov,
  probes,
  norm_targets,
  ref_samples = rownames(cov),
  max_theta = 50,
  p0_max = 0.01,
  max_sample_dropout = 0.02,
  min_expected = 0
)
```

## Arguments

- cov:

  Sample x target count matrix.

- probes:

  Targets at the locus under test.

- norm_targets:

  Targets used for the size factor. Must exclude the locus and any other
  copy-number-variable locus, deletions included.

- ref_samples:

  Samples used to fit probe efficiency; defaults to all.

- max_theta:

  Cap on the fitted dispersion parameter. Without it a probe whose zeros
  are excluded from its own fit runs away to Poisson, and every
  remaining zero reads as a confident deletion.

- p0_max:

  Threshold for the per-probe `frac_callable` diagnostic. It does
  **not** gate `callable`; see below.

- max_sample_dropout:

  Largest fraction of normalisation targets a sample may already have at
  zero and still be called. The default is strict on purpose: on
  development data half of all samples had no dropout at all and 95%
  were under 1.5%, so 0.02 discards a few percent of samples and most of
  the false positives. Vary it with
  [`dropout_sensitivity()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_sensitivity.md)
  rather than accepting any single value.

- min_expected:

  Least expected counts, at every probe, a sample must have to be
  callable – its size factor times the probe's efficiency. This is the
  gate, because it is on the same measured scale as the calibration
  curve.

## Value

A tibble, one row per sample, with a per-probe summary in the `"probes"`
attribute.

## Details

A duplication is a shift in a measured quantity: two copies give about
one log2 unit more coverage than one, and
[`probe_summary()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/probe_summary.md)'s
`dup_sep` says how many null standard deviations separate the two
states. A complete deletion in a clonal sample gives **zero counts**,
and zero is not a measurement – it is equally the signature of a locus
that is absent and of a locus that failed to amplify. So the question is
not how far apart the two states are, but how implausible a zero would
be if the locus were present.

That probability has three inputs, and on the data this was developed
against the third dominates:

- Probe efficiency:

  `mu_per_sf`, the counts a probe yields at unit size factor. A probe
  that yields 30 reads cannot rule out dropout at any depth; one that
  yields 1,000 can.

- Sample depth:

  the size factor, from the normalisation targets rather than from raw
  totals, so it is a statement about this sample relative to the panel.

- Sample dropout propensity:

  `sample_dropout`, the fraction of *reliable* normalisation targets
  already at zero in this sample – probes that themselves fail often are
  excluded from the denominator, since they say nothing about any one
  sample's quality. This is the term that matters most: samples that
  dropped a probe at a locus known to be present had **36x** the
  panel-wide dropout rate of the rest, and a median size factor of 0.11
  against 1.00. Excluding the worst tenth of samples by this measure cut
  the false-positive floor 2.8-fold.

## The model ranks, the measurements gate

`p_zero` comes from the fitted negative binomial and is reported because
it orders samples sensibly. It does not decide `callable`. Use
[`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md)
to find the efficiency a probe must reach, and pass it as
`min_expected`;
[`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md)
does this for you.

## Calibrate, do not trust the model

`p_zero` comes from the fitted negative binomial and is **systematically
optimistic** – observed zero rates at loci known to be present ran 12 to
446 times the fitted expectation. Real dropout has causes the count
model knows nothing about: a SNP under a primer, a degraded specimen, a
failed well. Use `p_zero` to rank and to gate, and get the actual
false-positive rate from
[`deletion_floor()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_floor.md)
on loci you believe are present.

## Read `excess` before believing any deletion

`excess` is the observed zero rate over the fitted expectation, per
probe. It does not distinguish real deletions from unmodelled dropout –
but a probe whose excess is far above that of the panel's control loci
is a probe that fails for reasons of its own, and its zeros mean
nothing. On one panel a probe 180 bp from a well-behaved one was zero in
52% of samples; the locus was not deleted in half the population, the
probe simply did not work.

## Every probe has a veto

A sample is callable only if **all** the probes given are individually
callable, because the call requires all of them to be zero. One weak
probe therefore makes the whole locus uncallable – on one panel a
13-read probe reduced an otherwise strong six-probe locus to zero
callable samples. That is the correct answer to the question as asked,
and the fix is the same as on the duplication side: read the `"probes"`
attribute and pass the good probes, not every probe the panel happens to
carry.

## See also

[`deletion_floor()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_floor.md)
to calibrate,
[`dropout_sensitivity()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_sensitivity.md)
to test whether a candidate survives,
[`probe_summary()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/probe_summary.md)
for duplications.

## Examples

``` r
nt <- setdiff(cnv_example$panel$target_name,
              cnv_example$panel$target_name[cnv_example$panel$gene_id %in%
                                          c("geneA", "geneB")])
m <- as.matrix(stats::xtabs(reads ~ specimen_name + target_name, cnv_example$counts))
dp <- dropout_power(m, cnv_example$panel$target_name[
                         cnv_example$panel$gene_id == "geneB"], nt)
attr(dp, "probes")
#> # A tibble: 1 × 7
#>   probe mu_per_sf theta obs_zero     exp_zero excess frac_callable
#>   <chr>     <dbl> <dbl>    <dbl>        <dbl>  <dbl>         <dbl>
#> 1 t025      1161.  6.54        0 0.0000000341      0             1
```
