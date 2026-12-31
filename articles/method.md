# The method

``` r

library(plasmomicrohapcnv)
```

What follows is the reasoning behind each stage, in the order it runs,
with the choices that turned out to matter and the ones that turned out
not to.

## The problem

Counts at a target are the product of copy number and a long list of
things that are not copy number: how much template the sample
contributed, how efficiently that probe amplifies, which library prep it
went through, how deeply the run was sequenced. In log2 space these are
additive, which is the only reason any of this is tractable. The signal
being chased is about **0.9 log2 units** — a duplication is not quite
2x, because a real sample is rarely a clean single clone — against
per-target noise that is routinely larger than that before correction.

So the method is: subtract the nuisance terms one at a time, then judge
what is left against a null built from the same data.

## 1. Size factors

A DESeq-style median-of-ratios factor per sample, in log2 space,
computed on the normalisation targets only.

``` r

sfn <- size_factor_normalize(cov, norm_targets, ref_samples)
```

The median makes it robust to a minority of targets behaving oddly. This
removes per-sample depth, and nothing else — it cannot touch anything
that varies by target.

## 2. Per-target centering, within batch

This is the stage most often got wrong. Different library preparations
over- and under-amplify particular probes, so the bias is a **target ×
batch interaction**, not a per-sample scalar. Centering each target on
its global reference median removes the average bias across all samples
and leaves the batch-specific part untouched.

``` r

R <- center_targets(C, ref_samples, mode = "batch", batch = batch)
```

On the panel this was developed against, the residual interaction
measured **0.574 log2 SD** — comfortably larger than the signal.
[`interaction_size()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/interaction_size.md)
measures it on your own data; run it before deciding this stage is
optional.

### When batch is not recorded

Very often it isn’t.
[`infer_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/infer_batches.md)
clusters samples on the principal components of the normalisation
targets and returns labels usable in place of real ones.

Two details do most of the work. First, clustering runs on the
**least-dispersed quarter** of probes: a handful of very noisy probes
dominate the principal components without carrying batch information.
Second, the scan over `k` takes the largest value clearing a
cluster-size floor, and does not stop at the first failure — minimum
cluster size is not monotone in `k`, and an early exit can terminate far
below the usable range.

Over-splitting is the safe direction. A cluster containing one batch
centres correctly even if that batch is spread over three clusters; a
cluster containing two batches does not.

Validate inferred batches two ways. Against recorded labels where you
have them, with
[`adj_rand()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/adj_rand.md)
— but more importantly by the functional question, whether `dup_sep` at
your locus is as good as it would have been with real labels.
[`check_inferred_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/check_inferred_batches.md)
catches the failure that matters: a cluster whose duplication prevalence
is implausibly high is a cluster the normalisation has manufactured.

## 3. Negative-binomial weights

Counts are overdispersed.
[`fit_nb()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/fit_nb.md)
fits an intercept-only NB per target with the log size factor as offset,
estimating θ by maximum likelihood, and converts the delta-method
standard errors into inverse-variance weights.

The payoff is not a better point estimate but a better *pooled* one:
probes are combined by precision rather than equally, so a noisy probe
contributes in proportion to how little it knows.

## 4. Latent-factor removal

``` r

R <- svd_denoise(R, k = 10, fit_targets = norm_targets)
```

Whatever structure survives the first three stages — capture efficiency,
storage, extraction batch — tends to be low-rank. The loadings are fit
on normalisation targets **only**, then every target is residualised on
them. Fitting them on all targets would let the duplication define a
component and remove itself.

## 5. The null, stratified by depth

A shallow sample is noisier than a deep one, so a single threshold is
either too lax at the top or too strict at the bottom.
[`depth_null()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/depth_null.md)
bins reference samples by depth, takes the median and MAD of the log2
ratio in each bin, and interpolates. Each sample is then judged against
the null *at its own depth*.

This is what makes `dup_sep` a per-sample quantity:

``` math
\textrm{dup\_sep} = \frac{\textrm{dup\_l2r} - \textrm{null centre}}{\textrm{null SD}}
```

## 6. Calling, and the ambiguous state

The call tests a sample against both hypotheses rather than splitting at
a midpoint. Two distances are used, both in null SDs at the sample’s
depth: `z`, how far it sits above one copy, and `z_vs_dup`, how far it
sits from the level one extra copy would produce.

``` r
dup     if  z >= z_call_lo  &  z_vs_dup >  -z_below_dup
no_dup  if  z <  z_call_lo  &  z_vs_dup <= -z_below_dup
ambiguous otherwise
```

With the defaults, `z_call_lo = 3` and `z_below_dup = 2`: a duplication
is called when the sample is at least 3 SDs above one copy and no more
than 2 SDs below the duplication level, and excluded when it is under 3
SDs above one copy and at least 2 SDs below the duplication level.

The scores compatible with one copy and those compatible with two are
only disjoint when `dup_sep >= z_call_lo + z_below_dup`, 5 by default.
Below that they overlap, and a sample in the overlap fits both. Above it
a gap opens, and a sample in the gap is clear of one copy but short of
two. Either way it meets neither rule, and is reported as `ambiguous`
and left uncalled. An earlier version evaluated the two conditions in
order and took the first match, which silently resolved every overlap as
a duplication — a bug that inflated sensitivity by 15 points before it
was found.

`z_call_lo` is not `z_call`. `z_call_lo` is the threshold of this
standalone call. `z_call`, next, caps a separate cohort-wide threshold
that is reported as `above_threshold` and combined across loci in
section 7; it plays no part in `cov_call` or `is_dup`.

### Choosing `z_call`

`z_call` is in null SDs above one copy. Raising it buys precision and
costs sensitivity, very asymmetrically at low prevalence: with negatives
outnumbering positives 50:1, PPV moves a long way while sensitivity
barely does — until `z_call` approaches `dup_sep`, at which point true
events start dropping out fast.

The default of 4 is defensible without being tuned to any dataset. But a
threshold at `z_call` is only coherent if the locus has room for it, and
[`z_for_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/z_for_locus.md)
decides how much room is enough. By default the threshold is the
one-/two-copy midpoint, `dup_sep / 2`, until that reaches `z_call`:

``` r

z_for_locus(dup_sep = c(4, 5, 6, 8, 10), z_call = 4)
#> [1] 2.0 2.5 3.0 4.0 4.0
```

The midpoint is equidistant from both hypotheses. It is kept until
`dup_sep = 2 * z_call` because the threshold’s main use is inside a
multi-locus conjunction (section 7), where the agreement supplies the
specificity.

**The rule must be continuous in `dup_sep`.** An earlier rule used
`z_call` wherever it left 1.5 SDs of headroom and the midpoint
otherwise. That jumps at `dup_sep = 5.5`: just below, the threshold is
half the duplication level; just above, about 0.7 of it. Improving a
locus’s null could therefore *raise* its threshold. On one real panel,
removing noisy probes tightened a locus’s null and cut two-locus power
by 4 points, when it should have raised it. On synthetic cohorts with
attenuated carriers, power fell from 0.92 to 0.82 across the switch. The
old rule is kept for reproducing earlier results:

``` r

z_for_locus(dup_sep = c(5.4, 5.6), z_call = 4)                      # continuous
#> [1] 2.7 2.8
z_for_locus(dup_sep = c(5.4, 5.6), z_call = 4, rule = "headroom")   # jumps
#> [1] 2.7 4.0
```

Set it for a whole analysis with `threshold_rule = "headroom"`.
[`call_threshold()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_threshold.md)
applies the rule automatically and reports which happened in its
`status`. Never write the formula out at a call site — a copy of it once
survived a change to the rule and quietly reintroduced the old behaviour
at one locus.

**Making the threshold depth-aware does not change the midpoint rule.**
In log2 units the midpoint is `(null centre + dup_l2r) / 2` whatever the
null width, so a depth-matched null gives the same calls. A penalty that
grows with the null variance (the likelihood-ratio form
`dup_sep/2 + c/dup_sep`) does hold back shallow samples. It helped on
one panel and cost sensitivity on another and on simulation, so it is
not offered.

**Lower the default only with a multi-locus rule.** That is a defensible
trade, because specificity then comes from agreement rather than from
the threshold.

## 7. Multi-locus conjunction

If a panel covers two loci in the same segment, requiring both to agree
removes false calls that appear at only one of them. This is optional,
and the gain depends on the panel. On one amplicon panel whose main
locus gave many false calls alone, it raised PPV roughly threefold with
little loss of sensitivity. On another, a single locus was already
precise enough by itself. It helps least when the two loci share the
same noise, as close neighbours can, and it costs sensitivity when one
of them is weak.

It also lets each locus sit near its most sensitive setting, which is
why `call_segment()` uses each locus’s `above_threshold` rather than its
gated standalone call: a locus below the callability bar still carries
information.

## Two things that did not work

**UMI saturation correction.** Estimating true molecule counts from
distinct UMIs via `U = M(1 - e^{-r/M})` is correct in principle. Where
sequencing gives close to one read per molecule, `M` is barely
identifiable, and inverting a nearly flat curve amplifies noise: it
reduced detection power threefold. Implemented, benchmarked, rejected.

**GC and length regression.**
[`gc_correct()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/gc_correct.md)
is available and made no measurable difference on the panels tested.
Insert GC is largely absorbed by per-target centering already — it is a
fixed property of the probe, not something that varies by sample. Left
in as an option, off by default.

The general point: both were reasonable and both were checked against a
spike-in benchmark rather than argued about.
[`spike_in()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/spike_in.md)
builds the benchmark.

## Validation without truth

[`spike_in()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/spike_in.md)
multiplies coverage at a locus for a random subset of samples and
returns the modified matrix along with the reference set it must be
normalised against — spiked samples are excluded, or they would define
the null they are being measured against.

``` r

cnv <- microhap_cnv(
  cnv_example$counts, cnv_example$panel,
  counts_col = "reads", sample_col = "specimen_name", target_col = "target_name",
  batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"))
#> min_targets_per_sample set to 41 for a panel of 67 targets.

m  <- cnv$get_coverage()
pr <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneB"],
                colnames(m))
sp <- spike_in(m, pr, rownames(m), cn = 2, n_spike = 60, seed = 3)

cnv2 <- microhap_cnv(sp$cov, cnv_example$panel, batch = cnv_example$batch,
                     exclude_loci = c("geneA", "geneB"))
#> min_targets_per_sample set to 40 for a panel of 66 targets.
out <- suppressWarnings(cnv2$call("geneB"))
#> n_svd set to 6 for 60 normalisation targets.
auc(out$l2r[out$specimen_name %in% sp$spiked],
    out$l2r[!out$specimen_name %in% sp$spiked])
#> [1] 0.9568338
```

An in-silico duplication is not a real one — it has no junction, no
altered allele fractions, perfect uniformity across probes — so treat
this as an upper bound on power, not an estimate of accuracy.
