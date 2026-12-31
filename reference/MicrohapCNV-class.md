# MicrohapCNV

An R6 class for calling gene-level copy number from microhaplotype panel
coverage. The class carries the mapping of your data columns and the
panel annotation, so they only have to be supplied once.

The pipeline is: build a sample x target coverage matrix from an allele
table, normalise it (size factors, per-target centering within batch,
latent-factor removal, negative-binomial weights), then score and call a
locus against a depth-stratified null.

Creating the object builds the coverage matrix and applies sample and
target QC, so printing it, or `$get_qc()`, shows what QC did before
anything is normalised; `$set_qc()` changes the thresholds. Later stages
run when needed, so `$call()` on a fresh object does the rest of the
pipeline.

Methods that transform state (`set_qc()`, `normalize()`) mutate the
object and return it invisibly, so they can be chained; `get_*()` and
[`call()`](https://rdrr.io/r/base/call.html) return data.

Three things about this method are easy to get wrong and are worth
stating plainly:

- The exclusion set:

  `norm_targets` must exclude the locus under test, **the entire
  amplified segment it sits in**, and any other copy-number-variable
  locus in the population. Probes inside a duplication that are left in
  the normalisation set help normalise away the signal being measured.

- Screen probes before pooling:

  Per-probe dispersion spans a large range. Averaging an outlier probe
  into a locus score does not dilute it, it dominates.
  `$profile_probes()` reports this; `$call()` warns.

- Callability:

  A locus the assay cannot resolve is reported as `not_callable` rather
  than called either way, and such samples belong in neither the
  numerator nor the denominator of a prevalence.

## Prevalence

By default every QC-passing sample defines one copy. That is right while
the event is rare and degrades as it stops being rare, because the
carriers are inside the null they are being measured against. On
simulations matched to the panels this package was developed against
(`dup_sep` 6.4 at baseline):

|  |  |
|----|----|
| prevalence | what happens |
| up to 20% | no material effect; callability above 95% |
| 25 to 45% | the null widens, `dup_sep` falls below `min_sep`, and callability collapses – **calls that survive stay correct** |
| 45 to 70% | essentially nothing is callable |
| above 70% | the null anchors on the carriers and calls **invert**: callability returns and every carrier reads `no_dup` |

Only the last regime is dangerous, and `$call()` warns on it: the
ranking of samples is undamaged at every prevalence (AUC stayed at 1.00
throughout), so what fails is the calibration of the null, not the
measurement. Two ways out, both of which restore calling well past 50%:

- `ref_neg`:

  Known negatives, given at construction. Size the set **per batch**:
  fewer than `batch_min_n` negatives in a batch silently drops that
  batch's target-by-batch correction, which costs more than the small
  sample size does.

- `null_mode = "mixture"`:

  No external information needed.
  [`locus_mixture()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/locus_mixture.md)
  splits the locus score in two and the fit is re-anchored on the lower
  component. On the same simulations this recovered planted prevalence
  to within 0.01 from 5% to 80%.

## Borrowing a larger cohort

The null width, the dispersion model and the latent factors are
estimated from the cohort, so a small run may be too small to call on
its own. Give `reference` a larger set of samples run on the same panel,
with the same kind of counts, and the two are fitted together on the
targets they share. Each set is centred on itself, because probes
amplify differently between laboratories, and everything else is
estimated from both.

Results cover your samples only; `include_reference = TRUE` on
`$call()`, `$call_segment()` and the `get_*()` methods adds the rest.
Points to know:

- A target must pass QC in **each** set. Judged on both together, a
  large reference would hide a target that failed in yours.

- Your samples are one batch unless you give `batch`, which must then
  label all of them. Yours are never inferred.

- A reference given as a table or matrix is one batch, unless `batch`
  labels its samples too. Given as a `MicrohapCNV`, it brings its
  samples that passed QC and the batches it uses, recorded or inferred.
  Nothing else is taken from it: `exclude_loci`, `ref_neg` and the
  tuning parameters are the ones given here.

- A batch below `batch_min_n` samples cannot be centred on itself and
  takes the centre of all samples, which is mostly the reference's.
  Construction warns when this affects your samples.

- The null is shared, so it is right for your samples only if they are
  about as noisy as the reference. Compare the spread of `z` between the
  two with `$call(locus, include_reference = TRUE)`.

- `$call_deletion()` and `$deletion_calibration()` use your samples
  alone. A zero is judged against what a probe usually yields, and the
  yield in another laboratory does not say what yours could have shown.

Column defaults follow the [Portable Microhaplotype Object
(PMO)](https://plasmogenepi.github.io/PMO_Docs/) convention.

## Public fields

- `params`:

  Named list of tuning parameters; see
  [`default_cnv_params()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/default_cnv_params.md).
  Those left to scale with the panel are `NA` until the stage that uses
  them has run, and then hold the value used.

## Methods

### Public methods

- [`MicrohapCNV$new()`](#method-MicrohapCNV-initialize)

- [`MicrohapCNV$build_coverage()`](#method-MicrohapCNV-build_coverage)

- [`MicrohapCNV$set_qc()`](#method-MicrohapCNV-set_qc)

- [`MicrohapCNV$get_qc()`](#method-MicrohapCNV-get_qc)

- [`MicrohapCNV$normalize()`](#method-MicrohapCNV-normalize)

- [`MicrohapCNV$profile_probes()`](#method-MicrohapCNV-profile_probes)

- [`MicrohapCNV$call()`](#method-MicrohapCNV-call)

- [`MicrohapCNV$call_segment()`](#method-MicrohapCNV-call_segment)

- [`MicrohapCNV$copy_number()`](#method-MicrohapCNV-copy_number)

- [`MicrohapCNV$call_deletion()`](#method-MicrohapCNV-call_deletion)

- [`MicrohapCNV$reciprocal()`](#method-MicrohapCNV-reciprocal)

- [`MicrohapCNV$blind_spot()`](#method-MicrohapCNV-blind_spot)

- [`MicrohapCNV$deletion_calibration()`](#method-MicrohapCNV-deletion_calibration)

- [`MicrohapCNV$batch_prevalence()`](#method-MicrohapCNV-batch_prevalence)

- [`MicrohapCNV$get_coverage()`](#method-MicrohapCNV-get_coverage)

- [`MicrohapCNV$get_ratios()`](#method-MicrohapCNV-get_ratios)

- [`MicrohapCNV$get_batches()`](#method-MicrohapCNV-get_batches)

- [`MicrohapCNV$get_norm_targets()`](#method-MicrohapCNV-get_norm_targets)

- [`MicrohapCNV$print()`](#method-MicrohapCNV-print)

- [`MicrohapCNV$clone()`](#method-MicrohapCNV-clone)

------------------------------------------------------------------------

### `MicrohapCNV$new()`

Create a new MicrohapCNV.

#### Usage

    MicrohapCNV$new(
      data,
      panel,
      counts_col = "reads",
      sample_col = "library_sample_name",
      target_col = "target_name",
      batch = NULL,
      exclude_loci = character(),
      ref_neg = NULL,
      reference = NULL,
      ...
    )

#### Arguments

- `data`:

  Allele table, one row per (sample, target, haplotype), or a pre-built
  sample x target count matrix.

- `panel`:

  A
  [`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md),
  or anything it accepts. Targets failing hard QC are dropped
  everywhere; targets failing soft QC are dropped from normalisation and
  batch clustering but remain callable.

- `counts_col`:

  Column holding the counts (`"reads"`, or a UMI column).

- `sample_col, target_col`:

  Column names for sample and target.

- `batch`:

  Named vector of batch labels, or `NULL` to infer them.

- `exclude_loci`:

  Loci that must never contribute to normalisation, beyond the locus
  under test. Give the **whole segment** and every other known
  copy-number-variable locus. Any mix of gene ids, target names and
  regions (`"chrom:start-end"`, or a data frame of
  `chrom`/`start`/`end`) is accepted; see
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md).
  An unannotated target is named by its target name. Excluded targets
  also get the relaxed `goi_min_sample_frac` target QC. Entries matching
  nothing are warned about.

- `ref_neg`:

  Sample names known **not** to carry the event: the samples that define
  one copy. `NULL` (the default) uses every QC-passing sample, which is
  right at low prevalence and wrong once a sizeable fraction of the
  cohort carries the event. See the *Prevalence* section.

- `reference`:

  Optional larger set of samples on the same panel, to estimate the null
  from when yours are too few: an allele table with the same column
  names as `data`, a count matrix, or a `MicrohapCNV` already made from
  them, whose sample QC and batches are then used. Sample names must not
  repeat between the two. See *Borrowing a larger cohort*.

- `...`:

  Tuning parameters overriding the defaults.

------------------------------------------------------------------------

### `MicrohapCNV$build_coverage()`

Bring the coverage matrix up to date with the QC thresholds.

Construction already does this. It is only needed after editing
`$params` by hand, and every later stage runs it anyway. Fails if no
sample passes QC.

#### Usage

    MicrohapCNV$build_coverage()

#### Returns

The object, invisibly.

------------------------------------------------------------------------

### `MicrohapCNV$set_qc()`

Change QC thresholds and apply them again.

Starts from the full count matrix, so samples and targets dropped before
can come back. Any normalisation already done is discarded and redone
when next needed.

#### Usage

    MicrohapCNV$set_qc(...)

#### Arguments

- `...`:

  Any of `min_counts_per_target`, `min_targets_per_sample`,
  `min_counts_per_sample`, `min_sample_frac_per_target` and
  `goi_min_sample_frac`, by name; see
  [`default_cnv_params()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/default_cnv_params.md).

#### Returns

The object, invisibly.

------------------------------------------------------------------------

### `MicrohapCNV$get_qc()`

What sample and target QC measured and decided.

#### Usage

    MicrohapCNV$get_qc(include_reference = FALSE)

#### Arguments

- `include_reference`:

  Add the reference samples to `samples`, with a `set` column telling
  the two apart.

#### Returns

A list of two tibbles. `samples` has one row per input sample:
`specimen_name`, `n_targets` (targets covered), `total_counts`,
`pass_targets`, `pass_counts` and `pass`. `targets` has one row per
input target: `target_name`, `in_panel`, `qc_hard`, `excluded` (in
`exclude_loci`), `frac_samples` (share of passing samples covering it),
`min_frac` (the threshold it was held to) and `pass`. The last three are
measured on passing samples, so `frac_samples` and `pass` are `NA` when
there are none. With a `reference`, `frac_samples` is over your samples,
`frac_reference` is the same for the reference, and `pass` needs both.

------------------------------------------------------------------------

### `MicrohapCNV$normalize()`

Normalise coverage and fit the dispersion model.

#### Usage

    MicrohapCNV$normalize()

#### Returns

The object, invisibly.

------------------------------------------------------------------------

### `MicrohapCNV$profile_probes()`

Per-probe power and stability for one locus.

The summary is computed against the same null `$call()` would use, so a
probe screen built on it agrees with the call. Under a cohort null at
high prevalence the carriers inflate every probe's dispersion together,
and a screen on that null drops the probes that measure the event;
`null_mode = "mixture"` or known negatives avoid it here as they do in
the call.

#### Usage

    MicrohapCNV$profile_probes(locus, null_mode = NULL, dup_l2r = NULL)

#### Arguments

- `locus`:

  Gene id(s), target name(s) or region(s); see
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md).

- `null_mode`:

  As in `$call()`. Defaults to the parameter set.

- `dup_l2r`:

  As in `$call()`. Defaults to the parameter set.

#### Returns

A tibble; see
[`probe_summary()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/probe_summary.md).
Carries `"null_mode"` and `"n_null"` attributes, as `$call()` does.

------------------------------------------------------------------------

### `MicrohapCNV$call()`

Call copy number at one locus.

Each sample is tested against both hypotheses rather than split at a
midpoint. Two distances are computed in null standard deviations at the
sample's own depth: `z`, how far it sits above one copy, and `z_vs_dup`,
how far it sits from the level one extra copy would produce (`dup_l2r`).
Then, for a callable sample:

- `dup` if `z >= z_call_lo` and `z_vs_dup > -z_below_dup`;

- `no_dup` if `z < z_call_lo` and `z_vs_dup <= -z_below_dup`;

- otherwise ambiguous, and left uncalled.

With the defaults (`z_call_lo = 3`, `z_below_dup = 2`) the two rules
meet exactly when `dup_sep` is 5. Below that a band of scores is
compatible with both one copy and two; above it a band is clear of one
copy but short of two. A sample in either band is ambiguous.

A sample is callable when `dup_sep >= min_sep` at its depth and at least
`min_probe_frac` of the locus's probes are covered. Samples that are not
callable, and ambiguous ones, have `cov_call = NA` and
`callable = FALSE`; `ambiguous` tells the two apart.

`above_threshold` is a separate test and uses a different parameter. It
compares the score with one cohort-wide threshold from
[`call_threshold()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_threshold.md),
set by `z_call` and `threshold_rule`, and is reported for every sample
whether callable or not. It does not enter `cov_call` or `is_dup`;
`$call_segment()` is what combines it across loci. See *Calling
parameters* in
[`default_cnv_params()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/default_cnv_params.md).

#### Usage

    MicrohapCNV$call(
      locus,
      dup_l2r = NULL,
      null_mode = NULL,
      include_reference = FALSE
    )

#### Arguments

- `locus`:

  Gene id(s), target name(s) or region(s); see
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md).

- `dup_l2r`:

  Log2 ratio a duplication produces; defaults to the parameter set.

- `null_mode`:

  Which samples define one copy at this locus. `"cohort"` uses the whole
  reference set, `"negatives"` the `ref_neg` given to the constructor,
  `"mixture"` splits the locus score and re-anchors on the lower
  component. Defaults to the parameter set.

- `include_reference`:

  Also return the reference samples, with a `set` column telling the two
  apart.

#### Returns

A tibble, one row per sample, carrying a `"mixture"` attribute with the
prevalence estimate and a `"null_mode"` attribute recording which null
was used.

------------------------------------------------------------------------

### `MicrohapCNV$call_segment()`

Call a segment, requiring agreement across its loci.

Optional, for panels that cover more than one locus in the segment. It
removes false calls that appear at only one locus, so it helps most
where a locus gives many false calls alone, and it costs sensitivity
when one of the loci is weak. Because agreement supplies the
specificity, each locus may sit near its most sensitive setting.

#### Usage

    MicrohapCNV$call_segment(loci, dup_l2r = NULL, include_reference = FALSE)

#### Arguments

- `loci`:

  Two or more loci, as accepted by
  [`call()`](https://rdrr.io/r/base/call.html): a character vector (one
  locus per element) or a list (each element one locus, in any form
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md)
  accepts). Names, where given, label the per-locus columns; otherwise
  each locus's own label is used. Labels must be distinct.

- `dup_l2r`:

  Optional vector of per-locus duplication levels.

- `include_reference`:

  As in `$call()`.

#### Returns

A tibble with one column per locus plus the joint call.

------------------------------------------------------------------------

### `MicrohapCNV$copy_number()`

Estimate how many copies, for a monoclonal cohort only.

`$call()` asks whether a sample carries more than one copy; this asks
how many. It is a strictly narrower tool. The observed elevation
confounds copy number with the fraction of the infection carrying the
extra copies, and this package does not use complexity of infection, so
the inversion is identifiable only where every sample is clonal. Pass
the monoclonal samples explicitly; called without them it warns.

Read the `"cap"` attribute before the estimates. Copy states compress in
log space, so above the cap no state separates from its neighbours and
the integer is withheld rather than guessed.

#### Usage

    MicrohapCNV$copy_number(locus, monoclonal = NULL, slope = 1, ...)

#### Arguments

- `locus`:

  Locus to estimate, as accepted by
  [`call()`](https://rdrr.io/r/base/call.html).

- `monoclonal`:

  Sample names known to be monoclonal.

- `slope`:

  Log2 elevation per unit `log2(copies)`; see
  [`calibrate_cn_slope()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/calibrate_cn_slope.md).
  Not `dup_l2r`, which absorbs polyclonal attenuation and would inflate
  every estimate here.

- `...`:

  Passed to
  [`copy_number()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/copy_number.md).

#### Returns

A tibble from
[`copy_number()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/copy_number.md).

------------------------------------------------------------------------

### `MicrohapCNV$call_deletion()`

Call a deletion at one locus.

Deletions are not the mirror image of duplications. `$call()` measures
how far a sample sits from one copy in units of the null width; a
complete deletion gives zero counts, and zero is equally the signature
of a locus that is absent and one that failed to amplify. So this asks a
different question – could this sample have shown coverage here – and
attaches a false-positive rate measured from the panel's own
normalisation targets, every one of which is a locus believed present.

Read `attr(x, "fpr")$expected_fp` first: it is how many calls the panel
would produce with nothing deleted at all.

#### Usage

    MicrohapCNV$call_deletion(locus, min_efficiency = NULL, ...)

#### Arguments

- `locus`:

  Gene id(s), target name(s) or region(s); see
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md).

- `min_efficiency`:

  Least counts per unit size factor a probe may yield and still be used.
  Supplying it selects the `"efficiency"` rule; by default the
  `deletion_rule` parameter decides (`"joint"`), with `max_joint_fpr`
  from the parameter set. See
  [`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md).

- `...`:

  Passed to
  [`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md).

#### Returns

A tibble, one row per sample; see
[`call_deletion()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/call_deletion.md).

------------------------------------------------------------------------

### `MicrohapCNV$reciprocal()`

Score a reciprocal event: coverage gained at one locus and lost at
another.

Stronger than calling either half alone. The gain is a positive,
quantitative measurement, so it can be checked against what the copy
change predicts and cannot be produced by a sample failing to amplify –
which makes it a per-sample positive control for the loss.

Uses the ratios this object already computed, so its scores agree with
`$call()` rather than being renormalised separately.

#### Usage

    MicrohapCNV$reciprocal(up_locus, down_locus, expected_up_l2 = 1, ...)

#### Arguments

- `up_locus, down_locus`:

  Loci expected to gain and to lose copies, each in any form
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md)
  accepts – several gene ids pool into one side.

- `expected_up_l2`:

  Log2 gain a single extra copy predicts.

- `...`:

  Passed to
  [`reciprocal_signal()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/reciprocal_signal.md).

#### Returns

A tibble, one row per sample; see
[`reciprocal_signal()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/reciprocal_signal.md).

------------------------------------------------------------------------

### `MicrohapCNV$blind_spot()`

Where a one-sided deletion at this locus would be invisible.

#### Usage

    MicrohapCNV$blind_spot(locus, direction = c("distal", "proximal"))

#### Arguments

- `locus`:

  Gene id(s), target name(s) or region(s); see
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md).

- `direction`:

  `"distal"` or `"proximal"`; see
  [`deletion_blind_spot()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_blind_spot.md).

#### Returns

A one-row tibble.

------------------------------------------------------------------------

### `MicrohapCNV$deletion_calibration()`

The panel's deletion error rate, by probe efficiency.

#### Usage

    MicrohapCNV$deletion_calibration(...)

#### Arguments

- `...`:

  Passed to
  [`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md).

#### Returns

A list; see
[`deletion_calibration()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/deletion_calibration.md).

------------------------------------------------------------------------

### `MicrohapCNV$batch_prevalence()`

Per-batch carrier rate at a locus, and the batch-level hazards that a
cohort-wide check cannot see.

Centering is per batch, so a majority-carrier batch has a median that is
itself a carrier and the signal is subtracted from the samples that have
it. Callability stays high while this happens, so the usual safety net
does not catch it. See
[`batch_prevalence()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/batch_prevalence.md).

#### Usage

    MicrohapCNV$batch_prevalence(locus)

#### Arguments

- `locus`:

  Gene id(s), target name(s) or region(s); see
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md).

#### Returns

A tibble, one row per batch, with `"svd"` and `"centering"` attributes
carrying
[`svd_confounding()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/svd_confounding.md)
and
[`batch_centering_status()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/batch_centering_status.md).
`low_offset` is reported but never flagged – see
[`batch_prevalence()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/batch_prevalence.md)
for why an all-carrier batch is not detectable on real panels.

------------------------------------------------------------------------

### `MicrohapCNV$get_coverage()`

The coverage matrix.

#### Usage

    MicrohapCNV$get_coverage(include_reference = FALSE)

#### Arguments

- `include_reference`:

  Include the reference samples.

------------------------------------------------------------------------

### `MicrohapCNV$get_ratios()`

The normalised log2 ratio matrix.

#### Usage

    MicrohapCNV$get_ratios(include_reference = FALSE)

#### Arguments

- `include_reference`:

  Include the reference samples.

------------------------------------------------------------------------

### `MicrohapCNV$get_batches()`

The batch labels in use, and whether they were inferred.

#### Usage

    MicrohapCNV$get_batches(include_reference = FALSE)

#### Arguments

- `include_reference`:

  Include the reference samples.

------------------------------------------------------------------------

### `MicrohapCNV$get_norm_targets()`

The targets used for normalisation.

#### Usage

    MicrohapCNV$get_norm_targets()

------------------------------------------------------------------------

### `MicrohapCNV$print()`

Print a short summary.

#### Usage

    MicrohapCNV$print(...)

#### Arguments

- `...`:

  Ignored.

------------------------------------------------------------------------

### `MicrohapCNV$clone()`

The objects of this class are cloneable with this method.

#### Usage

    MicrohapCNV$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
if (FALSE) { # \dontrun{
cnv <- microhap_cnv(allele_table, panel, counts_col = "reads",
                    exclude_loci = c("my_gene", "neighbouring_gene"))
cnv$profile_probes("my_gene")          # always look before calling
cnv$call("my_gene")
cnv$call_segment(c("my_gene", "neighbouring_gene"))
} # }
```
