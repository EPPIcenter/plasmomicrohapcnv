#' Depth-stratified null
#'
#' Coverage precision depends strongly on depth, so a single global threshold is
#' simultaneously too strict for deep samples and too lenient for shallow ones.
#' Reference samples are binned into quantiles of `log10(depth)`; the median and
#' MAD of the score within each bin are interpolated to give every sample a
#' depth-matched null centre and spread.
#'
#' @section Small reference sets:
#' The number of bins is capped at what the reference set can actually fill
#' (`floor(n / min_bin)`), and where it cannot fill two the null degrades to a
#' single constant centre and width rather than failing. This matters as soon as
#' the null is a set of known negatives instead of the whole cohort: a control
#' panel of a few dozen samples cannot support fifteen bins, and the unguarded
#' version errors on the empty interpolation table rather than saying so. A
#' cohort-sized reference set is unaffected — 300 samples already support the
#' full fifteen.
#'
#' @param score A data frame with `specimen_name` and `l2r`.
#' @param depth Named numeric vector of per-sample depth.
#' @param ref_samples Reference sample names.
#' @param n_bin Maximum number of quantile bins.
#' @param min_bin Bins with fewer samples than this are dropped.
#' @return A list of two functions, `med` and `sd`, each taking `log10(depth)`,
#'   and `n_bin`, the number of bins actually used.
#' @export
depth_null <- function(score, depth, ref_samples, n_bin = 15, min_bin = 20) {
  r <- score[score$specimen_name %in% ref_samples, , drop = FALSE]
  r$depth <- depth[r$specimen_name]
  r <- r[is.finite(r$l2r) & !is.na(r$depth) & r$depth > 0, , drop = FALSE]
  if (!nrow(r)) stop("No reference sample has a finite score and depth.",
                     call. = FALSE)
  r$ld <- log10(r$depth)

  ## A constant null. Correct, just not depth-aware -- the honest answer when
  ## there are too few reference samples to say how the width varies with depth.
  flat <- function() {
    m0 <- stats::median(r$l2r); s0 <- stats::mad(r$l2r)
    list(med = function(x) rep(m0, length(x)),
         sd  = function(x) rep(s0, length(x)), n_bin = 1L)
  }
  nb <- max(1L, min(as.integer(n_bin), floor(nrow(r) / min_bin)))
  if (nb < 2L) return(flat())

  br <- stats::quantile(r$ld, seq(0, 1, length.out = nb + 1))
  br[1] <- -Inf; br[length(br)] <- Inf
  r$b <- cut(r$ld, br)
  tab <- do.call(rbind, lapply(split(r, r$b), function(d) {
    if (nrow(d) < min_bin) return(NULL)
    data.frame(ld = stats::median(d$ld), med = stats::median(d$l2r),
               sd = stats::mad(d$l2r))
  }))
  ## Ties in depth can collapse the quantile breaks and leave one usable bin
  ## even when the count said otherwise; approxfun needs two.
  if (is.null(tab) || nrow(tab) < 2L) return(flat())
  list(med = stats::approxfun(tab$ld, tab$med, rule = 2),
       sd  = stats::approxfun(tab$ld, tab$sd,  rule = 2), n_bin = nrow(tab))
}

#' Per-probe power and threshold summary
#'
#' **Run this first on any new panel or locus.** `dup_sep` — the number of null
#' standard deviations between one and two copies — decides both whether a locus
#' is callable at all and which threshold is coherent for it.
#'
#' @param R Matrix of log2 ratios.
#' @param probes Probes to summarise.
#' @param ref_neg Sample names forming the null (reference, non-duplicated).
#' @param cov_mat Optional count matrix, to report depth.
#' @param panel_targets Optional target set, to report dispersion relative to the
#'   panel.
#' @param dup_l2r Log2 ratio a true duplication produces. The default allows for
#'   the attenuation measured on real data; the theoretical value is 1.
#' @param z_call Default threshold in null SDs.
#' @param min_sep `dup_sep` required for a locus to be callable.
#' @param min_headroom Headroom below `dup_sep` required to use `z_call`, under
#'   `rule = "headroom"`.
#' @param rule Threshold rule; see [z_for_locus()].
#' @return A tibble, one row per probe, sorted by `dup_sep`.
#' @export
probe_summary <- function(R, probes, ref_neg, cov_mat = NULL, panel_targets = NULL,
                          dup_l2r = 0.90, z_call = 4, min_sep = 4,
                          min_headroom = 1.5, rule = c("midpoint", "headroom")) {
  rule <- match.arg(rule)
  panel_med <- if (!is.null(panel_targets))
    stats::median(matrixStats::colMads(
      R[rownames(R) %in% ref_neg, panel_targets, drop = FALSE])) else NA_real_
  purrr::map_dfr(probes, function(tg) {
    v  <- R[, tg]; nv <- v[rownames(R) %in% ref_neg]
    c0 <- stats::median(nv, na.rm = TRUE); s <- stats::mad(nv, na.rm = TRUE)
    ds <- dup_l2r / s
    zl <- z_for_locus(ds, z_call, min_headroom, rule)
    tibble::tibble(
      probe       = tg,
      depth       = if (!is.null(cov_mat)) stats::median(cov_mat[, tg]) else NA_real_,
      null_centre = c0,
      null_sd     = s,
      dispersion_vs_panel = if (is.na(panel_med)) NA_real_ else s / panel_med,
      dup_sep     = ds,
      callable    = ds >= min_sep,
      z_used      = zl,
      headroom    = ds - zl,
      coherent    = zl < ds,
      threshold   = c0 + zl * s,
      null_exceedance = mean(nv > c0 + zl * s, na.rm = TRUE))
  }) |> dplyr::arrange(dplyr::desc(.data$dup_sep))
}

#' Flag probes too dispersed to be trusted
#'
#' Screens the probes being called on, as opposed to the clustering-feature
#' filter in [infer_batches()]. A probe whose reference-null dispersion is an
#' outlier contributes noise, and averaging it into a locus-level score does not
#' dilute it — it dominates. On one panel a single probe sat at 13x the panel
#' median and made a pooled score useless.
#'
#' A flagged probe is not dropped automatically: it may be the only coverage at a
#' position. It must never enter an unweighted average.
#'
#' @param R Matrix of log2 ratios.
#' @param probes Probes to screen.
#' @param ref_neg Null sample names.
#' @param panel_targets Targets defining the panel-typical dispersion.
#' @param max_ratio Dispersion ratio above which a probe is flagged.
#' @return A tibble sorted by dispersion, with `FLAG_unstable`.
#' @export
flag_unstable_probes <- function(R, probes, ref_neg, panel_targets, max_ratio = 2) {
  panel_med <- stats::median(matrixStats::colMads(
    R[rownames(R) %in% ref_neg, panel_targets, drop = FALSE]))
  tibble::tibble(
    probe = probes,
    null_mad = vapply(probes, function(tg)
      stats::mad(R[rownames(R) %in% ref_neg, tg]), numeric(1)),
    panel_median_mad = panel_med) |>
    dplyr::mutate(ratio_to_panel = .data$null_mad / panel_med,
                  FLAG_unstable  = .data$ratio_to_panel > max_ratio) |>
    dplyr::arrange(dplyr::desc(.data$null_mad))
}
