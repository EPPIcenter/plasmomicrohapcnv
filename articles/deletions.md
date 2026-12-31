# Deletions

``` r

library(plasmomicrohapcnv)
```

A duplication is a shift in something you measured. A complete deletion
in a clonal sample gives **zero counts**, and zero is not a measurement
— it is equally the signature of a locus that is absent and one that
failed to amplify. That single difference reshapes everything
downstream, so deletions get their own functions rather than a sign flip
on `$call()`.

The question changes from *how far apart are the two states* to *how
implausible would this zero be if the locus were present*.

``` r

cnv <- microhap_cnv(
  cnv_example$counts, cnv_example$panel,
  counts_col = "reads", sample_col = "specimen_name", target_col = "target_name",
  batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"))
#> min_targets_per_sample set to 41 for a panel of 67 targets.
```

## 1. Calibrate before you call

Every normalisation target is a locus assumed present in every sample.
So every zero at one is a false positive for a deletion call, and a
panel with a few hundred of them is a calibration set you already own.

``` r

cal <- cnv$deletion_calibration()
cal$by_efficiency
#> # A tibble: 10 × 7
#>    efficiency          lower_edge n_probes n_obs n_zero      fpr fpr_upper
#>    <chr>                    <dbl>    <int> <int>  <int>    <dbl>     <dbl>
#>  1 (-Inf,294]               -Inf         6  2328     29 0.0125     0.0178 
#>  2 (294,470]                 294.        6  2328      0 0          0.00158
#>  3 (470,615]                 470.        6  2328      0 0          0.00158
#>  4 (615,683]                 615.        6  2328      0 0          0.00158
#>  5 (683,787]                 683.        6  2328      0 0          0.00158
#>  6 (787,994]                 787.        6  2328      0 0          0.00158
#>  7 (994,1.1e+03]             994.        6  2328      0 0          0.00158
#>  8 (1.1e+03,1.33e+03]       1101.        6  2328      0 0          0.00158
#>  9 (1.33e+03,2.11e+03]      1335.        6  2328      0 0          0.00158
#> 10 (2.11e+03, Inf]          2112.        6  2328      1 0.000430   0.00239
```

Do not skip this. It is far more trustworthy than the fitted zero
probability from the count model, which on development data ran **12 to
446 times optimistic** — real dropout has causes a negative binomial
knows nothing about: a SNP under a primer, a degraded specimen, a failed
well.

Two things it settles.

**Probe efficiency governs everything.** The error rate falls about two
orders of magnitude from the weakest probes to the strongest. On
development data, probes yielding under 50 counts per unit size factor
were wrong 11% of the time — unusable at any depth or any threshold —
while probes above 400 sat near 1e-3. That is where
`min_efficiency = 200` comes from. A probe below it is not a weak probe;
it is not a probe.

**Dropout is correlated within a sample.** `co_dropout` is the observed
joint zero rate over what independence would predict. It ran between 9
and 170 on development data, so requiring two probes bought about one
order of magnitude rather than three. Multiplying per-probe rates
together understates the joint rate badly.

## 2. Is this sample even able to answer?

``` r

dp <- dropout_power(cnv$get_coverage(),
                    cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneB"],
                    cnv$get_norm_targets())
#> n_svd set to 6 for 60 normalisation targets.
attr(dp, "probes")
#> # A tibble: 1 × 7
#>   probe mu_per_sf theta obs_zero      exp_zero excess frac_callable
#>   <chr>     <dbl> <dbl>    <dbl>         <dbl>  <dbl>         <dbl>
#> 1 t025      1164.  6.55        0 0.00000000479      0             1
```

Three inputs decide whether a zero means anything, and on real data the
third dominates: probe efficiency, the sample’s size factor, and
`sample_dropout` — the fraction of *reliable* normalisation targets
already at zero in this sample. Samples that dropped a probe at a locus
known to be present had **36 times** the panel-wide dropout rate of the
rest, and a median size factor of 0.11 against 1.00.

Which is the formal version of the obvious question: did this sample
amplify well enough elsewhere that the locus should have shown up?

`excess` in that table is observed zeros over the model’s expectation.
It does not separate real deletions from unmodelled dropout, but a probe
whose excess is far above the panel’s is failing for reasons of its own.

## 3. Call, and read the expected false positives first

``` r

del <- cnv$call_deletion("geneB")
attr(del, "fpr")
#> # A tibble: 1 × 14
#>   rule  n_usable_probes max_joint_fpr co_dropout joint_fpr joint_fpr_upper
#>   <chr>           <dbl>         <dbl>      <dbl>     <dbl>           <dbl>
#> 1 joint               1         0.005          1   0.00105         0.00325
#> # ℹ 8 more variables: resolution_limit <dbl>, extrapolated <lgl>,
#> #   n_chronic <int>, probes_unconfirmed <int>, n_callable <int>,
#> #   n_called <int>, expected_fp <dbl>, excess_over_fp <dbl>
```

`expected_fp` is the headline: how many calls this panel would produce
with nothing deleted at all. Forty calls against two expected is a
finding; forty against thirty is not. It comes from the **upper**
confidence bound rather than the point estimate, because observing no
failures in N tries bounds the rate near 3/N — it does not establish
that there are none.

Nothing is deleted in this dataset, so the call finds nothing and
`excess_over_fp` is around zero. Plant one and it comes back:

``` r

m <- cnv$get_coverage()
pr <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneB"],
                colnames(m))
planted <- sample(rownames(m), 30)
m[planted, pr] <- 0L

cnv2 <- microhap_cnv(m, cnv_example$panel, batch = cnv_example$batch,
                     exclude_loci = c("geneA", "geneB"))
#> min_targets_per_sample set to 40 for a panel of 66 targets.
d2 <- cnv2$call_deletion("geneB")
c(recovered = length(intersect(d2$specimen_name[d2$is_deleted], planted)),
  planted = length(planted),
  false_positives = length(setdiff(d2$specimen_name[d2$is_deleted], planted)))
#>       recovered         planted false_positives 
#>              27              30               0
```

Not every planted sample returns, and that is the sample gate working
rather than a failure: a few of them were already too dropout-prone for
a zero to mean anything.

## 4. Does a candidate survive scrutiny?

Without a truth set, the most useful discriminator found between a real
deletion and accumulated dropout is how the candidate responds to
tightening the sample gate.

``` r

dropout_sensitivity(cov, candidate_probes,
                    list(ctrlA = probes_a, ctrlB = probes_b), norm_targets)
```

The logic: a deletion is a property of the parasite and is spread evenly
across sample quality, so tightening the gate removes candidates roughly
in proportion to the samples it removes. Dropout is a property of the
specimen and is concentrated in exactly the samples the gate removes
first, so its apparent rate collapses much faster than the sample count
does.

On development data a locus of real clinical interest looked like a
finding at a loose gate — five times the control floor. Tightening the
gate discarded 4% of samples and **95% of its apparent deletions**,
while the control floor barely moved. That is the signature of artefact.

## 5. When the event also gains coverage somewhere

Some structural events replace the end of one chromosome with a segment
of another: coverage falls at one locus and rises at another. That is
much easier to call than either half alone, and worth going out of your
way to use.

The gain side is an ordinary duplication — bounded, measurable, about
one log2 unit. It carries three things a deletion cannot. It is
quantitative, so its size can be checked against what the copy change
predicts. It is positive evidence, so no amount of amplification failure
produces it. And it therefore acts as a **per-sample positive control**:
a sample showing the expected gain demonstrably worked, which is exactly
what a zero can never demonstrate on its own.

``` r

m2 <- cnv$get_coverage()
up   <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneA"],
                  colnames(m2))
down <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneB"],
                  colnames(m2))
ev <- sample(rownames(m2), 25)
m2[ev, up]   <- round(m2[ev, up] * 2)     # one extra copy
m2[ev, down] <- 0L                        # lost

cnv3 <- microhap_cnv(m2, cnv_example$panel, batch = cnv_example$batch,
                     exclude_loci = c("geneA", "geneB"))
#> min_targets_per_sample set to 40 for a panel of 66 targets.
attr(cnv3$reciprocal("geneA", "geneB"), "summary")
#> n_svd set to 6 for 60 normalisation targets.
#> # A tibble: 1 × 7
#>   n_gain n_loss n_both enrichment median_l2_up expected_up_l2 frac_all_zero_down
#>    <int>  <int>  <int>      <dbl>        <dbl>          <dbl>              <dbl>
#> 1     19     27     16       12.4         1.20              1                  1
```

On real data the gain side alone flagged 124 samples and the loss side
85, of which 41 carried both — a 33-fold enrichment of loss given gain,
at a median gain of 1.056 log2 against the 1.0 an extra copy predicts.
That quantitative agreement is worth more than any threshold: it is a
prediction from the biology that the data meets.

Two cautions. `median_l2_up` is measured among *called* samples, so
where the gain side is marginally powered it reads high — only the
events that cleared the bar are in it. And nulls here are scaled
one-sidedly, from below the median for the gain and above it for the
loss, because at even a few percent prevalence the events inflate the
null they would otherwise be measured against.

## 6. What your panel cannot see

A deletion running from a break to the end of a chromosome removes
everything distal to it. Whether you notice depends entirely on where
your targets sit, and the failure is silent — nothing in a calling
result says the panel was structurally incapable of the question.

``` r

cnv$blind_spot("geneB")
#> # A tibble: 1 × 7
#>   locus chrom direction nearest_retained_probe blind_window_bp n_probes_beyond
#>   <chr> <chr> <chr>     <chr>                            <dbl>           <int>
#> 1 geneB chr3  distal    t024                             27040               2
#> # ℹ 1 more variable: detectable_only_by_locus_probes <lgl>
```

`blind_window_bp` is the span in which a break would remove the locus
while leaving every usable probe intact.
`detectable_only_by_locus_probes` is the warning that matters: when
nothing lies beyond the locus, its own probes are the only witnesses,
and if they do not amplify the mechanism is undetectable at any depth.

On one development panel the usable probes stopped 24 kb short of a
clinically important gene, with no targets in between and none beyond it
— so one of that gene’s two known deletion mechanisms could not be seen
at all. A prevalence from such a panel is a lower bound on one
mechanism, not a deletion frequency, and should be reported that way.

## A short checklist

1.  [`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md)
    — what is my error rate, and which targets fail for reasons of their
    own (`chronic`)?
2.  Under the default `rule = "joint"` the floor is per sample, not per
    probe, and a probe that fails more than its depth explains is
    charged for it. Read `probes_unconfirmed`: a one-probe locus cannot
    tell its own failures from the deletions you are looking for. Under
    `rule = "efficiency"`, drop probes below `min_efficiency`. Prefer
    one strong probe to several weak ones, and remember a nearby probe
    is not a second opinion: a break that removes one usually removes
    both.
3.  `blind_spot()` — can this panel see the mechanism I care about?
4.  [`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md)
    — and read `expected_fp` before the call count.
5.  [`dropout_sensitivity()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_sensitivity.md)
    — does the candidate survive a tighter gate?
6.  If the event gains coverage anywhere, use `reciprocal()` instead.
