#' Per-locus threshold in null SDs, honouring the coherence constraint
#'
#' A true duplication sits `dup_sep` null standard deviations above the null
#' centre, so a threshold above that **cannot be met by a real event**:
#'
#' \deqn{z_{call} < dup\_sep}
#'
#' Two rules are available.
#'
#' \describe{
#'   \item{`"midpoint"` (default)}{`min(z_call, dup_sep / 2)`. The threshold is
#'     the one-/two-copy midpoint -- the maximum-likelihood boundary under equal
#'     priors -- until that midpoint reaches `z_call`, which happens at
#'     `dup_sep = 2 * z_call`. Above that `z_call` applies. The threshold rises
#'     continuously with `dup_sep`, and in log2 units it never rises above
#'     half the duplication level, so a locus whose null tightens never becomes
#'     less sensitive.}
#'   \item{`"headroom"`}{The rule used during development: `z_call`
#'     wherever it leaves at least `min_headroom` below `dup_sep`, the midpoint
#'     otherwise. It is **discontinuous** at `dup_sep = z_call + min_headroom`
#'     (5.5 by default). There the threshold jumps from half the duplication
#'     level to about 0.7 of it, so improving a locus's null can raise its
#'     threshold and cost sensitivity. Kept so earlier results can be
#'     reproduced.}
#' }
#'
#' Why the midpoint is kept up to `2 * z_call`: the threshold's main consumer is
#' the multi-locus conjunction in `$call_segment()`, where the specificity comes
#' from agreement between loci rather than from each locus's threshold. On
#' synthetic cohorts, at a matched false-positive rate, the midpoint rule
#' allocated errors across loci of differing quality as well as the
#' likelihood-ratio optimum did, and better than the headroom rule. On two real
#' panels it raised two-locus spike-in power by between 1 and 11 points and
#' added a few percent more calls. Of the added calls that could be checked
#' against independent variant evidence, most were supported and one was a
#' likely false positive. Use `"headroom"` where specificity matters more than
#' that sensitivity.
#'
#' The default `z_call` of 4 is not fitted to any truth set: it is the same value
#' as the callability floor.
#'
#' @param dup_sep Null SDs between one and two copies at this locus.
#' @param z_call Panel default threshold.
#' @param min_headroom Headroom required to use `z_call`. Used only by
#'   `rule = "headroom"`.
#' @param rule `"midpoint"` or `"headroom"`; see Details.
#' @return The threshold to use, in null SDs.
#' @examples
#' z_for_locus(c(4, 5.4, 5.6, 8, 10))
#' z_for_locus(c(4, 5.4, 5.6, 8, 10), rule = "headroom")   # jumps at 5.5
#' @export
z_for_locus <- function(dup_sep, z_call = 4, min_headroom = 1.5,
                        rule = c("midpoint", "headroom")) {
  rule <- match.arg(rule)
  switch(rule,
         midpoint = pmin(z_call, dup_sep / 2),
         headroom = ifelse(z_call <= dup_sep - min_headroom, z_call, dup_sep / 2))
}

#' Duplication-calling threshold for one score vector
#'
#' The threshold is stated in **null standard deviations above the one-copy
#' level**. Working in null-SD units rather than raw log2 makes `z_call` mean the
#' same thing on probes of different quality; a threshold fixed in log2 is
#' implicitly *looser* on noisier probes, which is backwards.
#'
#' Raising `z_call` costs sensitivity and buys precision, very asymmetrically at
#' low prevalence — negatives outnumber positives heavily, so PPV moves a long
#' way while sensitivity barely does, until `z_call` approaches `dup_sep`, where
#' true events start dropping out quickly. Where several loci are required
#' together, each can be relaxed: the conjunction supplies the specificity.
#'
#' @param v Named numeric vector of per-sample log2 ratios.
#' @param ref_neg Null sample names.
#' @param z_call Threshold in null SDs.
#' @param dup_l2r Log2 ratio a true duplication produces.
#' @param min_headroom Passed to [z_for_locus()].
#' @param rule Threshold rule, passed to [z_for_locus()].
#' @return A list carrying the threshold and the quantities needed to judge it:
#'   `dup_sep`, `z_call`, `headroom`, `status`, and the empirical null
#'   exceedance.
#' @export
call_threshold <- function(v, ref_neg, z_call = 4, dup_l2r = 0.90,
                           min_headroom = 1.5, rule = c("midpoint", "headroom")) {
  rule <- match.arg(rule)
  nv <- v[names(v) %in% ref_neg]
  if (length(nv) == 0) nv <- v
  c0 <- stats::median(nv, na.rm = TRUE); s <- stats::mad(nv, na.rm = TRUE)
  dup_sep <- dup_l2r / s
  z <- z_for_locus(dup_sep, z_call, min_headroom, rule)
  ## Report what happened, not what the headroom implies: after the midpoint
  ## fallback z sits exactly at dup_sep/2, which can clear the headroom test and
  ## read as "ok" even though the requested z_call was unusable.
  status <- if (z >= dup_sep) "INCOHERENT: z >= dup_sep"
            else if (z < z_call) "midpoint (z_call not reached)"
            else "ok"
  list(threshold = c0 + z * s, null_centre = c0, null_sd = s,
       dup_sep = dup_sep, z_call = z_call, z_used = z, rule = rule,
       headroom = dup_sep - z, status = status,
       n_null_above = sum(nv > c0 + z * s, na.rm = TRUE),
       empirical_fpr = mean(nv > c0 + z * s, na.rm = TRUE))
}

#' Inverse-variance weighted locus score
#'
#' Combines a locus's probes into one log2 ratio per sample. With weights the
#' combination is inverse-variance weighted; without, a median.
#'
#' @param R Matrix of log2 ratios.
#' @param W Optional weight matrix of the same shape, from [nb_ratio()].
#' @param probes Probes belonging to the locus.
#' @param ref_neg Null sample names, used to standardise.
#' @return A tibble with `specimen_name`, `l2r` and `z`.
#' @export
score_gene <- function(R, W, probes, ref_neg) {
  Rg <- R[, probes, drop = FALSE]
  v <- if (is.null(W)) matrixStats::rowMedians(Rg, na.rm = TRUE) else {
    Wg <- W[, probes, drop = FALSE]
    rowSums(Rg * Wg, na.rm = TRUE) / rowSums(Wg, na.rm = TRUE)
  }
  nullv <- v[rownames(R) %in% ref_neg]
  tibble::tibble(specimen_name = rownames(R), l2r = v,
                 z = (v - stats::median(nullv, na.rm = TRUE)) /
                     stats::mad(nullv, na.rm = TRUE))
}

#' Prevalence on a callable denominator
#'
#' Samples that cannot support a call belong in neither the numerator nor the
#' denominator. Using every QC-passing sample instead understates prevalence.
#'
#' @param calls A data frame with `is_dup` and `callable`.
#' @param by Optional grouping columns.
#' @return A tibble with the callable denominator, count, prevalence and an exact
#'   binomial interval.
#' @export
prevalence <- function(calls, by = NULL) {
  d <- calls[calls$callable, , drop = FALSE]
  g <- if (is.null(by)) d |> dplyr::summarise(.groups = "drop") else d
  out <- (if (is.null(by)) d else dplyr::group_by(d, dplyr::across(dplyr::all_of(by)))) |>
    dplyr::summarise(
      n_callable = dplyr::n(),
      n_dup      = sum(.data$is_dup),
      prev       = .data$n_dup / .data$n_callable,
      lo = stats::binom.test(sum(.data$is_dup), dplyr::n())$conf.int[1],
      hi = stats::binom.test(sum(.data$is_dup), dplyr::n())$conf.int[2],
      .groups = "drop")
  dplyr::arrange(out, dplyr::desc(.data$prev))
}
