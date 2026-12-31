#' Split a locus score into two copy-number components
#'
#' Partitions a per-sample locus score into a low and a high component by exact
#' one-dimensional 2-means, and reports what fraction of samples sit in the high
#' one. That fraction is an estimate of the prevalence of the event at this
#' locus, obtained without any known negatives.
#'
#' The split is exact rather than iterative: for a sorted vector the optimal
#' 2-means partition is a single cut point, so every cut is scored in one pass
#' over the prefix sums and the best is taken. There is no seed and no restart
#' policy to get wrong, and repeated calls on the same data give the same answer.
#'
#' @section Why two separation checks:
#' 2-means always returns two clusters, including on pure noise, so a split on
#' its own is not evidence of anything. Two things have to hold before the
#' prevalence is reported.
#'
#' The first is scale: a genuine one-copy difference puts the centres about
#' `dup_l2r` apart, so `gap` must reach `gap_tol` of it. The second, and the one
#' that does the real work, is **resolution**: `gap` divided by the wider
#' component's own spread. Cutting a unimodal distribution at its optimal 2-means
#' point yields a ratio near 2.2 almost regardless of the distribution, because
#' the two halves are each about as wide as the distance between them. A real
#' mixture is nowhere near that. Measured:
#'
#' \tabular{lrr}{
#'   score \tab gap \tab ratio \cr
#'   unimodal noise, five draws \tab 0.20 \tab 2.21 to 2.30 \cr
#'   a weak locus with no event \tab 0.45 \tab 2.17 \cr
#'   a real duplication at 11% \tab 1.02 \tab 4.03 \cr
#'   an attenuated one-copy gain \tab 0.70 \tab 4.03 \cr
#'   a clean one-copy gain, 5% to 80% \tab 0.88 \tab 5.78 to 6.63
#' }
#'
#' Hence `min_ratio = 3`, with a wide margin on both sides. The gap check alone
#' is not enough: the weak locus above cleared it and was still noise.
#'
#' **`min_ratio` is not the general discriminant, despite the above.** On real
#' panels it holds with margin for a score pooled over many probes -- across 31
#' pooled loci the ratio spanned 1.95 to 2.36, none separating -- and fails badly
#' for a single-probe score, where 33% of 228 targets cleared it. What stops
#' those is `min_frac`, and on a single-probe locus a resolution gate cannot help:
#' a dropout tail is genuinely, cleanly separated. See the next section.
#'
#' @section Dropout is not a copy-number state:
#' A sample with no coverage at the locus still has a score -- a large negative
#' one -- and 2-means will happily cut those off as the low component, leaving
#' the entire rest of the cohort as the "high" one. Measured on a real amplicon
#' cluster of 127 samples of which 3 had zero reads at the probe: prevalence
#' 0.976, gap 4.14, ratio 18.07, and both original gates cleared by a wide
#' margin. `min_frac` did not stop it either, because 3/127 is 2.4%.
#'
#' Two things prevent it. **Filter the input** to samples that could actually be
#' measured at the locus -- callers inside this package pass only samples with
#' coverage on enough probes -- and **bound the gap from above**: one extra copy
#' is about 0.9 and even six copies is 2.6, so a gap of 4 or 8 is not a copy
#' number difference at all. On the same panel the seven genuine splits ran
#' 0.94 to 1.18 while the dropout ones ran 3.69, 4.14 and 8.27, which is what
#' `max_gap_mult` is set to separate.
#'
#' @section What it cannot tell you:
#' Which component is one copy. Coverage fixes the *distance* between the two
#' states, not their absolute level, so a cohort that is 80% duplicated and one
#' that is 20% deleted produce the same picture. Everything here assumes the
#' lower component is the unduplicated state, which is the right assumption for
#' a duplication screen and the wrong one if the locus is deleted in a minority.
#' Read [locus_mixture()] as "these samples differ by about one copy, and this
#' many are in the upper group".
#'
#' @param v Named numeric vector of per-sample locus scores, typically the `l2r`
#'   column of a call.
#' @param dup_l2r Log2 ratio a one-copy gain produces, used only to judge whether
#'   the two components are far enough apart to be real.
#' @param gap_tol Fraction of `dup_l2r` the gap must reach. Deliberately
#'   permissive at 0.5, because `min_ratio` is the discriminating test and a
#'   real gain attenuates in polyclonal samples.
#' @param min_frac Smallest component, as a fraction of samples, that is reported
#'   as a mixture rather than as a tail.
#' @param min_ratio Gap divided by the wider component's spread, below which the
#'   split is treated as a cut through one distribution. Discriminating on a
#'   pooled score, close to useless on a single-probe one.
#' @param max_gap_mult Multiple of `dup_l2r` the gap may not exceed. Guards
#'   against a dropout tail being read as the one-copy component; the default of
#'   3 admits up to about six copies and rejects the 3.7-to-8.3 gaps that
#'   zero-coverage samples produce.
#' @param min_elevation Absolute floor on `centre_hi`, in log2 above the score's
#'   zero point. Every other gate is relative, so a subgroup that is merely
#'   *depressed* can take the one-copy slot and leave the ordinary majority
#'   reported as carriers. `NA` (the default) disables the check, which is
#'   required on any score whose zero point is not one copy.
#' @return A list with `prevalence` (fraction in the high component, `NA` when
#'   the components are not separated), `separated`, `gap`, `ratio`, `reason`
#'   (why a split was rejected, `"separated"` when it was not), `centre_lo`,
#'   `centre_hi`, `n_lo`, `n_hi`, and the member names `low` and `high`.
#' @examples
#' set.seed(1)
#' v <- stats::setNames(c(stats::rnorm(800, 0, 0.15), stats::rnorm(200, 0.9, 0.15)),
#'                      sprintf("s%04d", 1:1000))
#' m <- locus_mixture(v)
#' round(m$prevalence, 2)
#' @export
locus_mixture <- function(v, dup_l2r = 0.90, gap_tol = 0.5, min_frac = 0.02,
                          min_ratio = 3, max_gap_mult = 3,
                          min_elevation = NA_real_) {
  v <- v[is.finite(v)]
  n <- length(v)
  none <- list(prevalence = NA_real_, separated = FALSE, gap = NA_real_,
               ratio = NA_real_, reason = "too few samples",
               centre_lo = NA_real_, centre_hi = NA_real_,
               n_lo = n, n_hi = 0L, low = names(v), high = character(0))
  if (n < 20L) return(none)

  ## Exact 1-D 2-means. The optimal partition of sorted values is a single cut,
  ## so scoring every cut from the prefix sums finds the global optimum in one
  ## pass -- no seed, no restarts, identical answer every time.
  o  <- order(v)
  x  <- unname(v[o])
  s1 <- cumsum(x); q1 <- cumsum(x^2)
  k  <- seq_len(n - 1L)
  st <- s1[n]; qt <- q1[n]
  s2 <- st - s1[k]; q2 <- qt - q1[k]
  wcss <- (q1[k] - s1[k]^2 / k) + (q2 - s2^2 / (n - k))
  kb <- which.min(wcss)

  lo <- x[seq_len(kb)]; hi <- x[(kb + 1L):n]
  c_lo <- stats::median(lo); c_hi <- stats::median(hi)
  gap  <- c_hi - c_lo
  ## The wider component sets the bar: a tight cluster beside a diffuse one is
  ## not two resolved states, and taking the mean of the two would hide that.
  within <- max(stats::mad(lo), stats::mad(hi))
  ratio  <- if (is.finite(within) && within > 0) gap / within else Inf
  frac_hi <- length(hi) / n

  ## Ordered so the reported reason is the most informative one. The gap ceiling
  ## comes first because a score that fails it is not a weak mixture, it is not a
  ## mixture at all -- something in the low group was never measured.
  reason <-
    if (!is.finite(gap))                        "gap not finite"
    else if (gap > max_gap_mult * dup_l2r)      "gap too wide for a copy change"
    else if (gap < gap_tol * dup_l2r)           "gap too small"
    else if (ratio < min_ratio)                 "components not resolved"
    else if (frac_hi < min_frac)                "upper component too small"
    else if ((1 - frac_hi) < min_frac)          "lower component too small"
    else if (is.finite(min_elevation) && c_hi < min_elevation)
                                                "upper component not elevated"
    else                                        "separated"

  if (reason != "separated") {
    none$gap <- gap; none$ratio <- ratio; none$reason <- reason
    none$centre_lo <- c_lo; none$centre_hi <- c_hi
    return(none)
  }
  nm <- names(v)[o]
  list(prevalence = frac_hi, separated = TRUE, gap = gap, ratio = ratio,
       reason = "separated", centre_lo = c_lo, centre_hi = c_hi,
       n_lo = kb, n_hi = n - kb,
       low = nm[seq_len(kb)], high = nm[(kb + 1L):n])
}
