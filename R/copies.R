#' Adjacent copy states, and how far apart the assay puts them
#'
#' Copy states compress in log space. One extra copy is a full log2 unit from
#' one copy to two, 0.585 from two to three, 0.415 from three to four and 0.322
#' from four to five, so resolving the higher states needs a proportionally
#' quieter assay: 1.7x the resolution for two versus three, 2.4x for three
#' versus four. This reports where a given locus runs out.
#'
#' `sep_sd` is the separation between adjacent states in null standard
#' deviations, the same units `dup_sep` is in — indeed `dup_sep` is the first row
#' of this table. A pair is called resolvable on the same criterion the caller
#' uses for one versus two copies, so a locus with `dup_sep` 6.4 resolves two
#' from three only if 6.4 x 0.585 clears `min_sep`.
#'
#' @section What this does not include:
#' The separation is a property of the assay. It says nothing about whether the
#' *sample* is one the estimate can be inverted for — see [copy_number()] for
#' why that requires a monoclonal cohort.
#'
#' @param null_sd Width of the one-copy null on the log2 scale, from a call's
#'   `null_sd` column. A vector is summarised by its median.
#' @param slope Observed log2 elevation per unit `log2(copies)`. One for a clean
#'   monoclonal cohort; see [calibrate_cn_slope()].
#' @param min_sep Separation in null SDs required to call a pair resolvable.
#' @param max_cn Highest copy state to tabulate.
#' @return A tibble, one row per adjacent pair, with the log2 step, its size in
#'   null SDs and whether it clears `min_sep`.
#' @seealso [cn_cap()], [copy_number()]
#' @export
cn_resolution <- function(null_sd, slope = 1, min_sep = 4, max_cn = 8) {
  s <- stats::median(null_sd[is.finite(null_sd) & null_sd > 0])
  if (!is.finite(s) || s <= 0)
    stop("`null_sd` has no finite positive value.", call. = FALSE)
  if (max_cn < 2) stop("`max_cn` must be at least 2.", call. = FALSE)
  k <- seq_len(max_cn - 1L)
  d <- slope * log2((k + 1) / k)
  tibble::tibble(cn_from = k, cn_to = k + 1L, delta_l2r = d,
                 sep_sd = d / s, resolvable = d / s >= min_sep)
}

#' Highest copy number the assay can still resolve
#'
#' The copy state beyond which adjacent states are closer together than
#' `min_sep` null SDs, so no threshold separates them. Estimates above the cap
#' are not wrong so much as uninformative: the interval on them spans several
#' integers.
#'
#' Report the cap alongside any copy-number result. It is a property of the
#' locus and the cohort's depth, not of the samples that happen to carry high
#' copy numbers, so it can be stated before any calling is done.
#'
#' @inheritParams cn_resolution
#' @return An integer: the largest `c` for which `c` and `c + 1` separate. `1L`
#'   means even one versus two copies does not resolve; `max_cn` means the cap
#'   was not reached within the range tabulated.
#' @export
cn_cap <- function(null_sd, slope = 1, min_sep = 4, max_cn = 12) {
  r <- cn_resolution(null_sd, slope, min_sep, max_cn)
  ## The cap is the last state that resolves from its successor without a gap
  ## before it. Separation shrinks monotonically, so the first failure ends it.
  bad <- which(!r$resolvable)
  if (!length(bad)) return(as.integer(max_cn))
  as.integer(r$cn_from[bad[1]])
}

#' Calibrate the log2-per-copy slope from samples of known copy number
#'
#' The default slope of one assumes a doubling of template gives a full log2
#' unit. Where controls of known copy number are available, fit it instead: a
#' regression of the centred log2 ratio on `log2(copies)` through the origin,
#' which is forced through the one-copy point because that is where the null was
#' centred.
#'
#' @section Do not use `dup_l2r` as the slope:
#' The package's `dup_l2r` default of 0.90 is not this quantity. It absorbs the
#' attenuation seen in polyclonal field samples, where only part of the infection
#' carries the extra copy, and is deliberately empirical. Dividing by it in a
#' monoclonal cohort inflates every estimate — a sample at a true two copies
#' would read 2.16. A slope below one here means the *assay* compresses, which is
#' a different claim and needs controls to support it.
#'
#' @param l2r Centred log2 ratios (a call's `l2r` minus its `null_centre`).
#' @param cn Known copy number for the same samples, positive.
#' @return A list with `slope`, its standard error, `n`, and `r_squared`.
#' @export
calibrate_cn_slope <- function(l2r, cn) {
  if (length(l2r) != length(cn))
    stop("`l2r` and `cn` must be the same length.", call. = FALSE)
  ok <- is.finite(l2r) & is.finite(cn) & cn > 0
  x <- log2(cn[ok]); y <- l2r[ok]
  if (sum(ok) < 2 || all(x == 0))
    stop("Need at least two samples with a known copy number above one.",
         call. = FALSE)
  fit <- stats::lm(y ~ x + 0)
  sm  <- summary(fit)
  list(slope = unname(stats::coef(fit)[1]),
       se = unname(sm$coefficients[1, 2]), n = sum(ok),
       r_squared = sm$r.squared)
}

#' Estimate copy number, for a monoclonal cohort only
#'
#' `$call()` answers one question — one copy, or more than one — and answers it
#' in a way that survives polyclonality. This answers a harder one: how many
#' copies. It inverts the centred log2 ratio back onto the linear copy scale and
#' assigns an integer state where the assay separates that state from its
#' neighbours.
#'
#' @section This is only valid on monoclonal samples:
#' The observed elevation is driven by two things at once: how many extra copies
#' are present, and what fraction of the infection carries them. A sample sitting
#' 0.585 above the two-copy level is equally consistent with every parasite
#' carrying three copies and with a subset carrying more. Nothing in coverage
#' separates the two, and this package does not use complexity of infection, so
#' the inversion is **not identifiable in polyclonal infections**. Restrict the
#' cohort to monoclonal samples by whatever means you have — an estimated COI of
#' one, a monoclonal control — and pass them as `monoclonal`. Called without it,
#' the function warns and proceeds on the assumption that every sample is clonal.
#'
#' On a polyclonal sample the estimate is a lower bound on the copy number of the
#' carrying strain, not an estimate of it.
#'
#' @section The cap, and what the interval covers:
#' Integer assignment requires two things. The assigned state must fit at least
#' `min_sep` null SDs better than the runner-up, which is the same bar
#' [cn_resolution()] applies; and it must itself sit within `min_sep` SDs of the
#' sample, so that a sample no state describes is not handed the least bad one.
#' The second guard is what keeps a sample well below one copy — a deletion, a
#' collapsed library — from being reported as a confident single copy on the
#' strength of being even further from two.
#'
#' Above [cn_cap()] no state can clear the first bar and every sample reads
#' `cn_ambiguous`. That is the intended behaviour: the continuous `cn_est` is
#' still reported and is still semi-quantitative, but the integer is withheld
#' rather than guessed.
#'
#' `cn_lo` and `cn_hi` propagate the width of the one-copy null and nothing else.
#' They do not carry uncertainty in `slope`, and they assume the null width holds
#' at the sample's own copy state, which is untested above one copy.
#'
#' @param calls A call tibble from `MicrohapCNV$call()`, carrying `l2r`,
#'   `null_centre` and `null_sd`.
#' @param slope Log2 elevation per unit `log2(copies)`; see
#'   [calibrate_cn_slope()]. Leave at one unless controls say otherwise.
#' @param monoclonal Sample names known to be monoclonal. Rows outside this set
#'   are dropped.
#' @param min_sep Null SDs by which the assigned state must beat the runner-up.
#' @param max_cn Highest copy state considered.
#' @param conf Coverage of the reported interval.
#' @return A tibble with one row per retained sample: `cn_est` and its interval,
#'   the assigned `cn_integer` (`NA` where no state clears the bar),
#'   `cn_margin_sd` (how much better the assigned state fits than the runner-up),
#'   `cn_fit_sd` (how far the assigned state sits from the sample) and
#'   `cn_ambiguous`. Carries a `"cap"` attribute.
#' @seealso [cn_resolution()], [cn_cap()], [calibrate_cn_slope()]
#' @export
copy_number <- function(calls, slope = 1, monoclonal = NULL, min_sep = 4,
                        max_cn = 8, conf = 0.95) {
  need <- c("specimen_name", "l2r", "null_centre", "null_sd")
  if (!all(need %in% names(calls)))
    stop("`calls` must carry ", paste(need, collapse = ", "),
         " -- pass the output of $call().", call. = FALSE)
  if (!is.finite(slope) || slope <= 0)
    stop("`slope` must be positive.", call. = FALSE)
  if (is.null(monoclonal))
    warning("No `monoclonal` set given: copy-number estimates assume every ",
            "sample is clonal. In a polyclonal sample the estimate is a lower ",
            "bound on the carrying strain's copy number.", call. = FALSE)
  else calls <- calls[calls$specimen_name %in% monoclonal, , drop = FALSE]

  d <- calls[is.finite(calls$l2r) & is.finite(calls$null_centre) &
             is.finite(calls$null_sd) & calls$null_sd > 0, , drop = FALSE]
  if (!nrow(d))
    stop("No sample has a finite score and a usable null.", call. = FALSE)

  centred <- d$l2r - d$null_centre
  est <- 2^(centred / slope)
  zq  <- stats::qnorm(1 - (1 - conf) / 2)

  ## Distance to every candidate state, in null SDs, so the margin is comparable
  ## across samples of different depth.
  states <- seq_len(max(2L, as.integer(max_cn)))
  lvl <- slope * log2(states)
  dist <- abs(outer(centred, lvl, "-")) / d$null_sd
  ord  <- t(apply(dist, 1, order))
  best <- ord[, 1]
  near <- dist[cbind(seq_len(nrow(dist)), best)]
  runner <- dist[cbind(seq_len(nrow(dist)), ord[, 2])]
  margin <- runner - near
  ## Two guards, not one. The margin says the winning state beats the runner-up;
  ## `near` says the winner describes the sample at all. Without the second, a
  ## sample at a quarter of one copy is assigned one copy on the strength of
  ## being even further from two.
  ok <- margin >= min_sep & near <= min_sep

  out <- tibble::tibble(
    specimen_name = d$specimen_name,
    locus = if ("locus" %in% names(d)) d$locus else NA_character_,
    l2r_centred = centred,
    cn_est = est,
    cn_lo = 2^((centred - zq * d$null_sd) / slope),
    cn_hi = 2^((centred + zq * d$null_sd) / slope),
    cn_integer = ifelse(ok, states[best], NA_integer_),
    cn_margin_sd = margin,
    cn_fit_sd = near,
    cn_ambiguous = !ok)
  attr(out, "cap") <- cn_cap(d$null_sd, slope, min_sep, max_cn)
  attr(out, "slope") <- slope
  out
}
