# Score a reciprocal copy-number event

Some structural events raise coverage at one locus and remove it at
another – a segment of one chromosome replacing the end of a second. The
two halves are not equally informative, and the asymmetry is the point
of testing them together.

## Usage

``` r
reciprocal_signal(
  cov,
  up_probes,
  down_probes,
  norm_targets,
  batch = NULL,
  expected_up_l2 = 1,
  z_up = 4,
  z_down = -4,
  n_svd = 10,
  ratios = NULL
)
```

## Arguments

- cov:

  Sample x target count matrix.

- up_probes:

  Targets expected to gain copies.

- down_probes:

  Targets expected to be lost.

- norm_targets:

  Targets for the size factor. Must exclude both sides of the event and
  every other copy-number-variable locus.

- batch:

  Named vector of batch labels, or `NULL` to infer.

- expected_up_l2:

  Log2 gain a single extra copy predicts.

- z_up, z_down:

  Thresholds in null SDs for the two sides. The scale is estimated
  one-sidedly – from below the median for the gain, above it for the
  loss – so that the events being sought do not inflate the null they
  are measured against.

- n_svd:

  Latent factors to remove.

- ratios:

  Optional pre-computed log2 ratio matrix. Supply this when the caller
  has already normalised, so the two do not disagree: recomputing here
  with different parameters would score the same samples differently
  from the rest of the analysis.

## Value

A tibble, one row per sample, with a `"summary"` attribute carrying the
counts and the observed median gain among calls.

## Details

The **gain** side is an ordinary duplication: bounded, measurable, and
about one log2 unit. It carries three things a deletion cannot. It is
quantitative, so its magnitude can be checked against what the copy
change predicts. It is positive evidence, so it cannot be produced by a
sample failing to amplify. And it therefore acts as a per-sample
positive control: a sample showing the expected gain demonstrably
worked, which is exactly what a zero elsewhere cannot demonstrate on its
own.

The **loss** side supplies specificity. A locus can be duplicated for
reasons unrelated to the event, so a gain alone is weak; requiring loss
at the partner locus removes most of that.

On the panel this was developed against, the gain side alone flagged 124
samples and the loss side alone 85, of which 41 carried both – a 33-fold
enrichment of loss given gain. Those 41 had a median gain of 1.056 log2,
against the 1.0 a single extra copy predicts, and a median panel-wide
dropout of zero at above-average depth. A quantitative match of that
kind is worth more than any threshold.

Read `median_l2_up` with one caveat: it is measured among **called**
samples, so where the gain side is marginally powered it is biased
upward – only the events that cleared the threshold are in it. A
well-powered locus lands close to `expected_up_l2`; a weak one reads
high. Treat a large overshoot as a sign the gain side is underpowered
rather than as evidence of more copies.

## See also

[`dropout_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_power.md)
for the loss side alone,
[`deletion_blind_spot()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_blind_spot.md)
for what the panel cannot see.

## Examples

``` r
# The fixture carries no reciprocal event; this shows the call and its output.
m  <- as.matrix(stats::xtabs(reads ~ specimen_name + target_name, cnv_example$counts))
pl <- cnv_example$panel
gain <- pl$target_name[pl$gene_id == "geneA"]
loss <- pl$target_name[pl$gene_id == "geneB"]
r <- reciprocal_signal(m, up_probes = gain, down_probes = loss,
                       norm_targets = setdiff(pl$target_name, c(gain, loss)),
                       batch = cnv_example$batch, n_svd = 4)
attr(r, "summary")
#> # A tibble: 1 × 7
#>   n_gain n_loss n_both enrichment median_l2_up expected_up_l2 frac_all_zero_down
#>    <int>  <int>  <int>      <dbl>        <dbl>          <dbl>              <dbl>
#> 1      2      3      0          0           NA              1                 NA
```
