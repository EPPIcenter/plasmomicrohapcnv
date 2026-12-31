# Changelog

## plasmomicrohapcnv 0.1.0

First release, experimental. Coverage-based copy-number calling for
microhaplotype panels, developed and validated across several panels of
differing design — molecular inversion probe panels with UMI counts, and
amplicon panels with read counts — spanning roughly 50 to 800 targets.

### Features

- `MicrohapCNV`, an R6 class carrying the mapping of your sample /
  target / count columns together with the panel annotation, with a
  convenience constructor
  [`microhap_cnv()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/microhap_cnv.md).
  Column defaults follow the
  [PMO](https://plasmogenepi.github.io/PMO_Docs/) convention. Each stage
  runs the one before it if needed, so `$call()` on a fresh object does
  the whole pipeline.
- Normalisation: median-of-ratios size factors, per-target centering
  **within sequencing batch**, latent-factor removal by SVD, and an
  intercept-only negative-binomial GLM per target giving
  inverse-variance weights.
- [`infer_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/infer_batches.md)
  recovers batch structure from the coverage profiles when it is not
  recorded, with
  [`check_inferred_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/check_inferred_batches.md)
  to verify the result.
- [`probe_summary()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/probe_summary.md)
  reports `dup_sep` — null standard deviations between one and two
  copies — per probe, which decides whether a locus is callable at all.
- [`flag_unstable_probes()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/flag_unstable_probes.md)
  screens probes before they are pooled.
- Calling in units of null SDs with a hard coherence constraint
  ([`z_for_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/z_for_locus.md)),
  a depth-stratified null, and an explicit ambiguous state.
- The locus threshold is continuous in `dup_sep`: the one-/two-copy
  midpoint, capped at `z_call` (`threshold_rule = "midpoint"`, the
  default). The rule used during development
  (`threshold_rule = "headroom"`: `z_call` where it leaves
  `min_headroom` SDs below two copies, the midpoint otherwise) jumped at
  `dup_sep = 5.5`, so a locus whose null improved could lose
  sensitivity. It remains available for reproducing earlier results. On
  the development panels the new default adds a few percent more
  two-locus calls.
- [`prevalence()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/prevalence.md)
  on a callable denominator.
- `min_targets_per_sample` and `n_svd` scale with the panel unless set:
  60% of the panel’s targets, at most 100, and a tenth of the
  normalisation targets, at most 10. They were fixed at 100 and 10, so a
  panel of fewer than 100 targets lost every sample and failed with
  `subscript out of bounds`. Panels with at least 167 targets and 95
  normalisation targets keep the previous values. The values used are in
  `$params`.
- Sample and target QC runs when the object is created instead of at the
  first call, so its result can be checked before normalising.
  [`print()`](https://rdrr.io/r/base/print.html) gives the totals,
  `$get_qc()` returns a table of samples and a table of targets, and
  `$set_qc()` changes the thresholds and applies them again from the
  full count matrix. If no sample passes, construction warns and the
  object can still be inspected; calling is an error that names the
  thresholds.
- `min_counts_per_target` sets the counts a sample needs at a target for
  QC to treat it as covered. The default of 1 is the previous behaviour.
  It does not change the counts used for normalising or calling.
- `reference` takes a larger set of samples run on the same panel and
  fits it together with yours, for runs too small to estimate a null
  from. It stacks the two on their shared targets, labels them as
  separate batches, and returns results for your samples only
  (`include_reference = TRUE` adds the rest). Construction warns when a
  batch of yours is too small to centre on itself. Deletion calls use
  your samples alone. `reference` can also be a `MicrohapCNV`, which
  brings the samples that passed its QC and the batches it uses.
- A missing sample, target or count column is reported by name, as is
  having no normalisation target left.
- [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md)
  defines what a locus is, for every function that takes one: any mix of
  gene ids, target names and regions (`"chrom:start-end"` or a
  `chrom`/`start`/`end` table), unioned. Several gene ids make one
  pooled locus, so `$reciprocal(c("geneA", "geneB"), ...)` pools them
  instead of failing. An element that matches nothing is an error naming
  it; previously it was dropped, or a gene-id vector was read as target
  names and matched nothing.
- `exclude_loci` accepts the same forms, so unannotated targets (flank
  probes with no gene id) can be excluded by region or name, and receive
  the relaxed `goi_min_sample_frac` target QC. Previously only gene ids
  matched, and such probes were dropped by target QC in a deletion-rich
  cohort or left in the normalisation set. Entries matching nothing are
  now warned about.
- `$call_segment()` names its per-locus columns from `names(loci)`,
  falling back to each locus’s label, and refuses repeated names. Two
  unnamed target-vector loci previously shared one set of columns, the
  second overwriting the first.
- A target with no gene id – missing, empty, or no gene column at all –
  takes its target name as its gene id, so it is a locus of its own.
  `gene_annotated` records which targets had a real one;
  [`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md)
  reports the count and [`print()`](https://rdrr.io/r/base/print.html)
  shows it. A target in more than one gene is written `"geneA;geneB"`
  (`gene_sep`) and belongs to each; previously it matched neither.
- [`set_gene_ids()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/set_gene_ids.md)
  assigns or resets gene ids on a loaded panel from a `target_name` /
  `gene_id` table (also `cnv_panel(gene_map = )`): to apply a curated
  annotation, group flank probes under the locus they flank, or pool two
  genes. `unlisted = "reset"` makes the table the whole annotation.
- [`read_panel_bed()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/read_panel_bed.md)
  takes the first `ID=` of an attribute string (it took the last), reads
  `ID=NA` and a missing `ID=` as no gene (the whole attribute string
  used to become the gene id), and keeps the first record of a
  headerless BED (it was read as the header and lost).
- [`deletion_blind_spot()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_blind_spot.md)
  and `$blind_spot()` only count probes that produce data as witnesses
  of where a deletion stops; a hard-QC probe could be reported as the
  nearest retained probe.
- Coverage targets missing from the panel are warned about and kept out
  of normalisation and batch clustering; previously they silently became
  normalisation targets.

#### Deletion calling: a per-sample joint rate

- [`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md)
  gains `rule`. The new default, `"joint"`, replaces the single
  efficiency floor with a per-sample false-deletion probability: each
  probe’s rate comes from a calibration by **expected count** (size
  factor x efficiency) rather than by probe efficiency, and a sample is
  callable when the chance that all its informative probes read zero by
  accident is at most `max_joint_fpr` (0.005). `rule = "efficiency"`, or
  supplying `min_efficiency`, keeps the previous behaviour.
- Why: dropout at loci believed present tracks expected count smoothly,
  while binning by probe efficiency let a few chronically failing
  targets decide the lowest bin – on one panel three targets carried 90%
  of its zeros – and the floor that resulted declared a whole locus
  unassessable at ordinary sequencing depth. Measured on ten
  truth-bearing cohorts across two amplicon panels, real and in-silico:
  deletions found at a gene rose from 116 to 324 at the same precision,
  and false positives at a multi-probe arm fell from 34 to 2.
- [`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md)
  returns `by_expected` (the new curve) alongside `by_efficiency`
  (unchanged), plus `chronic`, the targets that fail far more than their
  own depth explains and are left out of the curve. Its bins are log2
  half-steps over the observed range, merged until each holds
  `min_bin_obs`, with the bound filled forward and held non-increasing:
  dropout does not rise with depth, so the deepest bin – always the
  thinnest – must not hand its samples a looser rate than the bins
  beneath it.
- A probe can fail for reasons of its own that no curve built from other
  targets can see. Each probe’s `own_rate` is how often it reads zero
  *alone*, with no partner probe at the locus that the sample also sees
  well, and it floors that probe’s rate. Reported with `zero_well` and
  `concordance`.
- **A locus with one probe cannot separate the two**: its zeros are the
  deletions being looked for. Up to `max_unconfirmed_zero` (0.10) they
  are taken at face value; beyond it they are charged to the probe, the
  locus is not called, and a warning names it. `probes_unconfirmed`
  reports the count. Where this bites, add a second probe at the locus
  or use
  [`reciprocal_signal()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/reciprocal_signal.md)
  – a gain is positive evidence and a zero never is.
- A sample is called deleted only if **every** probe with data reads
  zero. A flaky probe earns no credit in the probability, but requiring
  it to be zero can only add specificity.
- `deletion_rule` and `max_joint_fpr` join
  [`default_cnv_params()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/default_cnv_params.md).

#### Estimating how many copies (monoclonal cohorts only)

`$call()` answers one copy versus more than one.
[`copy_number()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/copy_number.md)
answers how many, by inverting the centred log2 ratio back onto the
linear copy scale, and is deliberately narrower: the observed elevation
confounds copy number with the fraction of the infection carrying the
extra copies, and this package does not use complexity of infection, so
the inversion is identifiable only where every sample is clonal. The
`monoclonal` argument is not optional in practice — omitting it warns.

Copy states compress in log space (1.00, 0.585, 0.415, 0.322 log2 for
the steps 1→2, 2→3, 3→4, 4→5), so resolving the higher ones needs a
proportionally quieter assay.
[`cn_resolution()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_resolution.md)
tabulates the separation of every adjacent pair in null SDs — its first
row is `dup_sep` — and
[`cn_cap()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cn_cap.md)
reports where the locus runs out. Above the cap the continuous estimate
is still reported but the integer is withheld rather than guessed.
Assignment takes two guards, not one: the state must beat the runner-up
by `min_sep` and must itself sit within `min_sep` of the sample, so a
sample below one copy — a deletion, a collapsed library — is not
reported as a confident single copy on the strength of being even
further from two. On the bundled fixture’s `geneB` the cap is 2; a locus
with a null width of 0.05 reaches 7.

[`calibrate_cn_slope()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/calibrate_cn_slope.md)
fits the log2-per-copy slope from controls of known copy number. Note
that `dup_l2r` is **not** that slope: 0.90 absorbs polyclonal
attenuation, and using it here would read a true 1.87 copies as a clean
2.

#### Handling a prevalent event

The default null is every QC-passing sample, which is right while the
event is rare and degrades once it is not, because the carriers sit
inside the null they are measured against. Measured on simulations
matched to the validation panels (`dup_sep` 6.4 at baseline): no
material effect to 20% prevalence; callability collapsing between 25%
and 45% while the calls that survive stay correct; essentially nothing
callable to 70%; and above 70% the null anchors on the carriers and
calls **invert**, which was previously silent. Sample ranking (AUC) was
undamaged at every prevalence — what fails is the calibration, not the
measurement. Deletion calling is unaffected until about 80%, because it
never estimates a null at the locus, and then goes uncallable rather
than wrong.

Three additions, all defaulting to the previous behaviour:

- [`locus_mixture()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/locus_mixture.md)
  splits a locus score into two components by exact one-dimensional
  2-means and estimates the prevalence from the split. Four gates keep
  it from splitting something that is not a mixture: the gap must be
  about one copy and **not more than a few** (a gap of 4 or 8 is
  dropout, not a copy change), the components must be resolved relative
  to their own spread, and each must hold more than `min_frac` of the
  samples. A `reason` field says which gate refused.

  `min_ratio` is **not** the general discriminant, though it reads that
  way on simulation. On real panels it holds with margin for a score
  pooled over many probes — across 31 pooled loci the ratio spanned 1.95
  to 2.36, none separating — and fails for a single-probe score, where
  33% of 228 targets cleared it. On a single-probe locus a resolution
  gate cannot help, because a dropout tail is genuinely and cleanly
  separated.

- `$call()` now carries a `"mixture"` attribute and **warns** when the
  estimated prevalence is contaminating the null, distinguishing the
  conservative regime from the inverted one. This closes the only case
  where the method was confidently wrong rather than silent.

- Every split is restricted to samples that could actually be measured
  at the locus. A sample with no coverage still carries a score — a
  large negative one — and 2-means reads that tail as the one-copy
  component, reporting the rest of the cohort as carriers. On real data
  three zero-coverage samples in 127 gave a prevalence of 0.976 and
  warned on the probe carrying the panel’s calls; `min_frac` did not
  stop it, because 3/127 is 2.4%. Restricting the input removed every
  false flag on both amplicon panels and **recovered two genuine
  per-batch signals** that the dropout tail had been masking.

- `null_mode` selects what defines one copy: `"cohort"` (default,
  unchanged), `"negatives"` for a `ref_neg` set given at construction,
  or `"mixture"` to re-anchor the fit on the lower component. The last
  two both restore calling well past 50% prevalence, and `"mixture"`
  needs no external information.

- `$profile_probes()` takes `null_mode` (and `dup_l2r`) and summarises
  probes against the same null `$call()` uses. Previously it always used
  the cohort null, so at high prevalence a dispersion screen built on it
  discarded every probe at the locus – the carriers inflate all of them
  together – even when the call itself was mixture-anchored.

#### Batch-clustered prevalence

Carrier status usually tracks geography, and geography tracks the
shipment that became a plate. Because centering is per batch, a batch
that is majority-carrier has a median that is itself a carrier, and the
signal is subtracted from exactly the samples that have it — while the
cohort rate, and therefore the guard above, stays quiet. Measured with
one hot batch against a 5% background: at a 12% cohort rate, recall
inside that batch was **0.062 with callability still at 0.94**. The
callability gate does not catch this, so unlike the uniform case there
is no conservative failure to fall back on; the samples are confidently
called `no_dup`.
[`check_inferred_batches()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/check_inferred_batches.md)
does not catch it either, and cannot: it reads `is_dup`, which is
already suppressed, so the damage drives its statistic in the wrong
direction.

- [`batch_prevalence()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/batch_prevalence.md)
  estimates the carrier rate **within each batch** and flags a batch
  carrying the event at a rate that biases its own centre. It recovered
  planted rates of 0.400, 0.600 and 0.800 exactly, with no false flag on
  any background batch. `$call()` warns when it fires, and withholds the
  warning where nothing at the locus is callable — a locus that cannot
  be called has no calls to distrust.

  One false positive is **known and not fixed**. Every gate is relative
  — gap, resolution, both fractions — so a subgroup that is merely
  *depressed* rather than absent can take the one-copy slot, leaving the
  ordinary majority reported as ~80% carriers. An absolute test on the
  upper component’s level would catch it, and `min_elevation` implements
  one, but it is off by default because neither available score gives it
  a trustworthy zero point: per-batch centering destroys the distinction
  on the centred score (a real 80%-carrier batch and a depressed
  subgroup differ by 0.003 there), and probe-by-batch amplification bias
  corrupts it on the pre-centering score (the same real case read
  +1.304, because that batch’s whole level sat over a copy high). Turn
  it on only where `low_offset` shows the between-batch spread is small
  relative to a copy.

- [`svd_confounding()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_confounding.md)
  reports how much of each batch indicator lies in the latent-factor
  basis — an upper bound on how much of a batch-confined signal
  [`svd_denoise()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_denoise.md)
  can remove. It reads 0.004 when batches are well centred and 0.69 for
  a batch that fell back to global centering, which is the case where
  `n_svd` is genuinely unsafe. This was the one addition that behaved on
  real panels exactly as it had on simulation.

- [`batch_centering_status()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/batch_centering_status.md)
  reports which batches could not centre on themselves, the upstream
  cause of the above. It takes the rows of the matrix being centred,
  because a batch vector built from a QC table covers samples that
  contribute no rows at all — on one panel a batch of 415 samples, every
  one of which failed QC, was reported as a centering fallback.

**`low_offset` is reported but never flagged.** A threshold on a batch’s
one-copy level was meant to catch a batch in which every sample carries
the event. Real panels killed it: probe-by-batch amplification bias is
several times one copy, so a fixed half-copy rule flagged at least one
batch on **12 of 12** normalisation targets — loci that are one copy in
every sample by construction. Scaling the cut to the panel’s own
between-batch spread still left 3 of 12, and asking whether a batch is
odd at that locus specifically has no power at all: one copy is 2.95 SD
in those units while 72% of clean targets already exceed 2 on some
batch. An all-carrier batch is therefore **not detectable** by this
route on panels with this much probe-by-batch bias, and the package says
so rather than pretending otherwise.

[`svd_denoise()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_denoise.md)
now carries the basis it removed as an `svd_u` attribute, since
recomputing it from the denoised matrix finds nothing.

**A flag is not an instruction to drop the batch.** A genuinely
high-prevalence batch is a finding; excluding it removes the
highest-prevalence samples from the denominator and biases the
prevalence estimate down exactly where the signal is. Resolve a flag
with known negatives instead. A batch in which every sample carries the
event cannot be rescued by any choice of null — it is indistinguishable
from a batch with different amplification efficiency — and should be
reported as unassessable.

Two practical notes. A `ref_neg` set must be sized **per batch** — fewer
than `batch_min_n` negatives in a batch silently drops that batch’s
target-by-batch correction, which costs more than the small sample size
does, and `$normalize()` now warns about it.
[`depth_null()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/depth_null.md)
caps its bin count at what the reference set can fill and degrades to a
constant null rather than erroring, which is what makes a small control
panel usable at all.

### Notes

- The allele-fraction / heterozygosity axis is deliberately not
  included. It is confirmatory only, depends on external variant
  calling, and only works where a duplication carries a divergent copy.
  The interface for supplying such evidence is documented so it can be
  added without a rewrite.
- UMI-saturation correction was implemented during development and
  **rejected**: where sequencing gives close to one read per molecule
  the library complexity is not identifiable, and the correction reduced
  detection power threefold.

### Bundled data and plots

- `cnv_example`, a small anonymised amplicon dataset (400 samples, 67
  targets, two adjacent loci in one segment) for examples and tests.
  Sample and target names are generated, coordinates sit on a fictional
  contig, and no metadata beyond batch is carried. Distances, dispersion
  and depth structure are preserved because the method depends on them.
  Prevalence in it is inflated by construction and power is lower than
  the source data – it is a fixture, not a study.
- [`plot_log2()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/plot_log2.md)
  – log2 ratio by call, with the null centre, the expected duplication
  level and the threshold drawn in. Uncallable samples are shown as
  their own group rather than dropped.
- [`plot_probe_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/plot_probe_power.md)
  – `dup_sep` per probe against the callability bar, coloured by
  dispersion.
- Vignettes: `getting-started`, `basic-approach`, `method`, `deletions`.

### Deletions (experimental)

Deletion support is deliberately narrower than duplication support:
these functions say whether a zero could have meant anything, and
calibrate how often a zero appears where the locus is known to be
present. They do not call deletions for you.

- [`dropout_power()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_power.md)
  – per-sample power to detect a deletion, from probe efficiency, size
  factor, and the sample’s own dropout rate at reliable normalisation
  targets. The third term dominates: on development data, samples that
  dropped a probe at a present locus had 36x the panel-wide dropout rate
  of the rest and a tenth of the size factor.
- [`deletion_floor()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_floor.md)
  – the empirical false-positive rate, measured at loci believed
  present. Needed because the fitted zero probability is not calibrated:
  observed zero rates ran 12 to 446 times the model’s expectation.
- [`dropout_sensitivity()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_sensitivity.md)
  – sweeps the sample-quality gate and shows the candidate’s rate beside
  the control floor. A real deletion holds as the gate tightens;
  accumulated dropout collapses.
- [`reciprocal_signal()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/reciprocal_signal.md)
  – for events that raise coverage at one locus and remove it at
  another. The gain side is quantitative and cannot be faked by a sample
  failing to amplify, so it doubles as a per-sample positive control;
  the loss side supplies specificity. Nulls are scaled one-sidedly so
  the events do not inflate the null they are measured against.
- [`deletion_blind_spot()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_blind_spot.md)
  – the window in which a one-sided deletion would be invisible, given
  where the panel’s targets actually sit. The failure it catches is
  silent: a panel can be structurally incapable of seeing one deletion
  mechanism while reporting a confident prevalence for another.
- [`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md)
  – a per-sample deletion call for a single locus, with the
  false-positive rate measured from the panel rather than assumed.
  `expected_fp` is the headline: the number of calls the panel would
  produce with nothing deleted at all. It is computed from the upper
  confidence bound, so a clean calibration set does not report an
  expectation of exactly zero.
- [`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md)
  – the efficiency-versus-error curve, from which `min_efficiency = 200`
  is derived, plus the measured co-dropout factor.
- `MicrohapCNV` gains `$call_deletion()`, `$reciprocal()`,
  `$blind_spot()` and `$deletion_calibration()`, so the deletion path is
  reachable from the same object as the duplication path.
  `$reciprocal()` reuses the ratios the object already computed rather
  than renormalising, so its scores agree with `$call()`.
- [`reciprocal_signal()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/reciprocal_signal.md)
  accepts pre-computed `ratios` for the same reason.
- Vignette: `deletions`.

#### Deletion calling made scale-independent

Screening a UMI-based MIP panel as a negative control exposed several
defaults that were silently specific to read-count amplicon data.

- [`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md)
  now bins efficiency by **deciles of the observed values** rather than
  fixed edges. UMI counts and read counts are not comparable – a UMI is
  a molecule and a read is a read – and a whole MIP panel sat inside
  what had been the lowest fixed bin while being *more* accurate than
  the amplicon panel at the same nominal efficiency. It also returns
  `breaks` and `min_observed`.
- [`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md)
  derives `min_efficiency` from that curve instead of defaulting to 200:
  the lowest cut point above which every bin meets `max_probe_fpr`,
  floored at the lowest efficiency actually measured. The curve says
  nothing below its own range, so a derived floor never extrapolates
  there.
- Callability is decided on the measured scale throughout. The fitted
  zero probability is still reported, and still ranks samples usefully,
  but no longer gates: it contradicted the empirical floor badly enough
  that on the MIP panel it left almost no sample callable while the
  measured error rate was good.
- `expected_fp` is floored at the calibration set’s resolution. A
  74-probe locus previously reported an expectation of 1e-42, which no
  dataset of a few thousand samples can support.
- [`deletion_floor()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_floor.md)
  and
  [`dropout_sensitivity()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_sensitivity.md)
  no longer error when a control locus is also a normalisation target –
  which is the normal case, since “believed present” is what both mean.
- [`dropout_sensitivity()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/dropout_sensitivity.md)
  reports `floor_resolved`, and computes `ratio` against the resolution
  limit when the control floor is zero.
- [`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md)
  accepts a pre-computed `calibration`, and `MicrohapCNV` caches one, so
  a screen over many loci pays for it once.
