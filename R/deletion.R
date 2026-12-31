#' Power to detect a deletion
#'
#' Whether a sample could have supported a deletion call at a locus, and what a
#' zero there would mean. This is the deletion-side analogue of [probe_summary()],
#' but it asks a different question, because deletions are not the mirror image
#' of duplications.
#'
#' A duplication is a shift in a measured quantity: two copies give about one
#' log2 unit more coverage than one, and [probe_summary()]'s `dup_sep` says how
#' many null standard deviations separate the two states. A complete deletion in
#' a clonal sample gives **zero counts**, and zero is not a measurement -- it is
#' equally the signature of a locus that is absent and of a locus that failed to
#' amplify. So the question is not how far apart the two states are, but how
#' implausible a zero would be if the locus were present.
#'
#' That probability has three inputs, and on the data this was developed against
#' the third dominates:
#'
#' \describe{
#'   \item{Probe efficiency}{`mu_per_sf`, the counts a probe yields at unit size
#'     factor. A probe that yields 30 reads cannot rule out dropout at any
#'     depth; one that yields 1,000 can.}
#'   \item{Sample depth}{the size factor, from the normalisation targets rather
#'     than from raw totals, so it is a statement about this sample relative to
#'     the panel.}
#'   \item{Sample dropout propensity}{`sample_dropout`, the fraction of
#'     *reliable* normalisation targets already at zero in this sample -- probes
#'     that themselves fail often are excluded from the denominator, since they
#'     say nothing about any one sample's quality. This is the term
#'     that matters most: samples that dropped a probe at a locus known to be
#'     present had **36x** the panel-wide dropout rate of the rest, and a median
#'     size factor of 0.11 against 1.00. Excluding the worst tenth of samples by
#'     this measure cut the false-positive floor 2.8-fold.}
#' }
#'
#' @section The model ranks, the measurements gate:
#' `p_zero` comes from the fitted negative binomial and is reported because it
#' orders samples sensibly. It does not decide `callable`. Use
#' [deletion_calibration()] to find the efficiency a probe must reach, and pass
#' it as `min_expected`; [call_deletion()] does this for you.
#'
#' @section Calibrate, do not trust the model:
#' `p_zero` comes from the fitted negative binomial and is **systematically
#' optimistic** -- observed zero rates at loci known to be present ran 12 to 446
#' times the fitted expectation. Real dropout has causes the count model knows
#' nothing about: a SNP under a primer, a degraded specimen, a failed well. Use
#' `p_zero` to rank and to gate, and get the actual false-positive rate from
#' [deletion_floor()] on loci you believe are present.
#'
#' @section Read `excess` before believing any deletion:
#' `excess` is the observed zero rate over the fitted expectation, per probe. It
#' does not distinguish real deletions from unmodelled dropout -- but a probe
#' whose excess is far above that of the panel's control loci is a probe that
#' fails for reasons of its own, and its zeros mean nothing. On one panel a probe
#' 180 bp from a well-behaved one was zero in 52% of samples; the locus was not
#' deleted in half the population, the probe simply did not work.
#'
#' @param cov Sample x target count matrix.
#' @param probes Targets at the locus under test.
#' @param norm_targets Targets used for the size factor. Must exclude the locus
#'   and any other copy-number-variable locus, deletions included.
#' @param ref_samples Samples used to fit probe efficiency; defaults to all.
#' @param max_theta Cap on the fitted dispersion parameter. Without it a probe
#'   whose zeros are excluded from its own fit runs away to Poisson, and every
#'   remaining zero reads as a confident deletion.
#' @param p0_max Threshold for the per-probe `frac_callable` diagnostic. It does
#'   **not** gate `callable`; see below.
#' @param min_expected Least expected counts, at every probe, a sample must have
#'   to be callable -- its size factor times the probe's efficiency. This is the
#'   gate, because it is on the same measured scale as the calibration curve.
#' @param max_sample_dropout Largest fraction of normalisation targets a sample
#'   may already have at zero and still be called. The default is strict on
#'   purpose: on development data half of all samples had no dropout at all and
#'   95% were under 1.5%, so 0.02 discards a few percent of samples and most of
#'   the false positives. Vary it with [dropout_sensitivity()] rather than
#'   accepting any single value.
#' @return A tibble, one row per sample, with a per-probe summary in the
#'   `"probes"` attribute.
#'
#' @section Every probe has a veto:
#' A sample is callable only if **all** the probes given are individually
#' callable, because the call requires all of them to be zero. One weak probe
#' therefore makes the whole locus uncallable -- on one panel a 13-read probe
#' reduced an otherwise strong six-probe locus to zero callable samples. That is
#' the correct answer to the question as asked, and the fix is the same as on the
#' duplication side: read the `"probes"` attribute and pass the good probes, not
#' every probe the panel happens to carry.
#'
#' @seealso [deletion_floor()] to calibrate, [dropout_sensitivity()] to test
#'   whether a candidate survives, [probe_summary()] for duplications.
#' @examples
#' nt <- setdiff(cnv_example$panel$target_name,
#'               cnv_example$panel$target_name[cnv_example$panel$gene_id %in%
#'                                           c("geneA", "geneB")])
#' m <- as.matrix(stats::xtabs(reads ~ specimen_name + target_name, cnv_example$counts))
#' dp <- dropout_power(m, cnv_example$panel$target_name[
#'                          cnv_example$panel$gene_id == "geneB"], nt)
#' attr(dp, "probes")
#' @export
dropout_power <- function(cov, probes, norm_targets,
                          ref_samples = rownames(cov),
                          max_theta = 50, p0_max = 0.01,
                          max_sample_dropout = 0.02, min_expected = 0) {
  probes <- intersect(probes, colnames(cov))
  if (!length(probes)) stop("None of `probes` are in `cov`.", call. = FALSE)
  nt <- intersect(norm_targets, colnames(cov))
  if (length(intersect(nt, probes)))
    stop("`norm_targets` overlaps `probes`; the locus would normalise itself.",
         call. = FALSE)

  sf <- 2^size_factor_normalize(cov, nt, ref_samples)$sf
  ## Measure a sample's dropout propensity only against probes that work. A
  ## normalisation target that is itself zero in 40% of samples says nothing
  ## about any particular sample's quality, and leaving such probes in the
  ## denominator inflates every sample's score and shrinks callability panel-wide.
  reliable <- nt[colMeans(cov[, nt, drop = FALSE] == 0) <= 0.10]
  if (length(reliable) < 10) reliable <- nt   # too few to screen; use them all
  sample_dropout <- rowMeans(cov[, reliable, drop = FALSE] == 0)

  ref <- rownames(cov) %in% ref_samples
  ## Fit on every sample, including the zeros. Dropping them and refitting
  ## removes exactly the observations carrying the overdispersion.
  fits <- lapply(probes, function(tg) {
    y <- cov[ref, tg]; s <- sf[ref]
    mu <- sum(y) / sum(s)
    th <- tryCatch(suppressWarnings(MASS::theta.ml(y, mu * s, limit = 25)),
                   error = function(e) 0.5)
    th <- min(max(th, 0.5), max_theta)
    p0 <- (th / (th + mu * sf))^th
    list(mu = mu, theta = th, p0 = p0,
         obs_zero = mean(cov[, tg] == 0), exp_zero = mean(p0))
  })
  names(fits) <- probes

  P0 <- vapply(fits, `[[`, numeric(nrow(cov)), "p0")
  dim(P0) <- c(nrow(cov), length(probes))
  n_zero <- rowSums(cov[, probes, drop = FALSE] == 0)

  ## Computed before the tibble, and deliberately not named `min_expected`.
  ## tibble() evaluates in order and lets later arguments see earlier columns,
  ## so a column sharing a parameter's name silently turns the gate into
  ## `x >= x` and passes every sample.
  worst_expected <- apply(outer(sf, vapply(fits, `[[`, numeric(1), "mu")), 1, min)
  is_callable <- sample_dropout <= max_sample_dropout &
                 worst_expected >= min_expected

  probe_tbl <- tibble::tibble(
    probe        = probes,
    mu_per_sf    = vapply(fits, `[[`, numeric(1), "mu"),
    theta        = vapply(fits, `[[`, numeric(1), "theta"),
    obs_zero     = vapply(fits, `[[`, numeric(1), "obs_zero"),
    exp_zero     = vapply(fits, `[[`, numeric(1), "exp_zero"),
    excess       = vapply(fits, `[[`, numeric(1), "obs_zero") /
                   pmax(vapply(fits, `[[`, numeric(1), "exp_zero"), 1e-12),
    frac_callable = colMeans(P0 <= p0_max))
  probe_tbl <- probe_tbl[order(-probe_tbl$mu_per_sf), ]

  out <- tibble::tibble(
    specimen_name    = rownames(cov),
    size_factor      = unname(sf),
    sample_dropout   = unname(sample_dropout),
    n_probes         = length(probes),
    n_zero           = unname(n_zero),
    expected_at_worst = unname(worst_expected),
    p_zero           = unname(apply(P0, 1, max)),   # the weakest probe governs
    p_zero_joint     = unname(apply(P0, 1, prod)),
    ## Two independent gates. The model says the counts should have been there;
    ## the sample's own behaviour elsewhere says it was capable of producing
    ## them. The second catches what the count model cannot see.
    ## Gated on the measured scale, not the modelled one. `p_zero` is reported
    ## because it ranks samples usefully, but it is not the gate: it ran 12 to
    ## 446 times optimistic in development, and gating on it contradicts the
    ## efficiency floor derived from observed failures -- on a UMI panel it
    ## called almost no sample callable while the measured error rate was better
    ## than the read-count panel it was tuned on.
    callable         = unname(is_callable),
    all_zero         = unname(n_zero == length(probes)))
  out$is_deleted <- out$callable & out$all_zero
  attr(out, "probes") <- probe_tbl
  out
}

#' Empirical false-positive floor for deletion calls
#'
#' The rate at which loci you believe are present nevertheless show zero
#' coverage, among samples [dropout_power()] considers callable. This is the
#' number to quote as a deletion false-positive rate, because the fitted zero
#' probability is not calibrated -- it ran 12 to 446 times optimistic on
#' development data.
#'
#' Choose controls that are well covered and not copy-number variable in your
#' population, and use several: the floor varied fivefold across four controls on
#' one panel (0.05% to 0.51%), and the spread is itself the useful information.
#' A candidate locus whose zero rate sits inside that spread is not evidence of
#' deletion. On development data a gene of real clinical interest had a 0.63%
#' zero rate that looked like a finding, and 0.012% once dropout-prone samples
#' were excluded -- below the control floor, so no signal at all.
#'
#' @param cov Sample x target count matrix.
#' @param control_probes Targets at loci believed present in every sample.
#'   Supply a named list to get one row per control locus.
#' @param norm_targets Targets used for the size factor.
#' @param ... Passed to [dropout_power()].
#' @return A tibble, one row per control locus.
#' @examples
#' \dontrun{
#' deletion_floor(cov, list(ctrlA = probes_a, ctrlB = probes_b), norm_targets)
#' }
#' @export
deletion_floor <- function(cov, control_probes, norm_targets, ...) {
  if (!is.list(control_probes)) control_probes <- list(control = control_probes)
  rows <- lapply(names(control_probes), function(nm) {
    ## A control locus is normally one of the normalisation targets -- that is
    ## what "believed present" means here -- so drop it from its own reference
    ## set rather than refusing the combination.
    dp <- dropout_power(cov, control_probes[[nm]],
                        setdiff(norm_targets, control_probes[[nm]]), ...)
    tibble::tibble(
      control      = nm,
      n_callable   = sum(dp$callable),
      n_zero       = sum(dp$is_deleted),
      zero_rate    = sum(dp$is_deleted) / max(1L, sum(dp$callable)),
      worst_probe_mu = min(attr(dp, "probes")$mu_per_sf))
  })
  out <- dplyr::bind_rows(rows)
  out[order(-out$zero_rate), ]
}

#' Does a deletion candidate survive tightening the sample gate?
#'
#' Sweeps `max_sample_dropout` and reports the candidate's zero rate beside the
#' control floor at each value. This is the most useful discriminator found
#' between a real deletion and accumulated dropout, and it works without any
#' truth set.
#'
#' The logic is that dropout and deletion should respond differently to
#' excluding poor-quality samples. A real deletion is a property of the parasite
#' and is spread across sample quality roughly evenly, so tightening the gate
#' removes candidates in proportion to the samples it removes. Dropout is a
#' property of the specimen and is concentrated in the samples the gate removes
#' first, so its apparent rate collapses much faster than the sample count does.
#'
#' On development data a locus of real clinical interest looked like a finding at
#' a loose gate -- five times the control floor. Tightening the gate from 0.10 to
#' 0.01 discarded 4% of samples and 95% of its apparent deletions, while the
#' control floor barely moved. That is the signature of artefact. A locus whose
#' rate holds steady as the gate tightens, while the control floor stays flat
#' beneath it, is the signature to look for instead.
#'
#' @param cov Sample x target count matrix.
#' @param probes Targets at the candidate locus.
#' @param control_probes Named list of probe sets at loci believed present.
#' @param norm_targets Targets used for the size factor.
#' @param gates Values of `max_sample_dropout` to try, loosest first.
#' @param ... Passed to [dropout_power()].
#' @return A tibble, one row per gate.
#' @examples
#' \dontrun{
#' dropout_sensitivity(cov, candidate_probes,
#'                     list(ctrlA = a, ctrlB = b), norm_targets)
#' }
#' @export
dropout_sensitivity <- function(cov, probes, control_probes, norm_targets,
                                gates = c(0.5, 0.2, 0.1, 0.05, 0.02, 0.01),
                                ...) {
  if (!is.list(control_probes)) control_probes <- list(control = control_probes)
  rows <- lapply(gates, function(g) {
    d <- dropout_power(cov, probes, setdiff(norm_targets, probes),
                       max_sample_dropout = g, ...)
    f <- deletion_floor(cov, control_probes, norm_targets,
                        max_sample_dropout = g, ...)
    cf <- sum(f$n_zero) / max(1L, sum(f$n_callable))
    ## A control floor of zero means "below what this many samples can resolve",
    ## not "impossible". Dividing by it yields numbers like 1e10; use the
    ## resolution limit as the denominator instead, so the ratio stays on a
    ## scale that means something.
    floor_lo <- max(cf, 1 / max(1L, sum(f$n_callable)))
    rate <- sum(d$is_deleted) / max(1L, sum(d$callable))
    tibble::tibble(gate = g, n_callable = sum(d$callable),
                   n_deleted = sum(d$is_deleted), rate = rate,
                   control_floor = cf,
                   floor_resolved = cf > 0,
                   ratio = rate / floor_lo)
  })
  dplyr::bind_rows(rows)
}
