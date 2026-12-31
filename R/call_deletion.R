#' Calibrate deletion calling against loci believed present
#'
#' Every normalisation target is a locus assumed present in every sample, so
#' every zero at one is a false positive for a deletion call. A panel with a few
#' hundred of them is a calibration set, and it is a far better guide than the
#' fitted zero probability, which ran 12 to 446 times optimistic in development.
#'
#' Two numbers come out, and both were surprises worth having measured:
#'
#' \describe{
#'   \item{Efficiency governs everything}{False-positive rate falls roughly two
#'     orders of magnitude from the weakest probes to the strongest. On
#'     development data, probes yielding under 50 counts per unit size factor
#'     were wrong 11% of the time -- unusable at any depth or threshold -- while
#'     probes above 400 sat near 1e-3.}
#'   \item{Dropout is correlated within a sample}{Requiring `k` probes to be zero
#'     is nothing like as strong as multiplying `k` rates together. On
#'     development data the observed joint rate ran between 9 and 170 times the
#'     independence prediction, depending on which probes were compared -- so two
#'     probes bought about one order of magnitude rather than three. Whatever the
#'     exact figure, assuming independence understates the false-positive rate by
#'     orders of magnitude. `co_dropout` measures it for your panel.}
#' }
#'
#' @param cov Sample x target count matrix.
#' @param norm_targets Targets believed present in every sample.
#' @param panel Optional [cnv_panel()], used to group targets into loci for the
#'   joint-rate estimate. Without it, `co_dropout` is not estimated.
#' @param max_sample_dropout Sample gate, as in [dropout_power()].
#' @param chronic_ratio A normalisation target that reads zero more than this
#'   many times as often as its own expected counts predict is *chronic*: it
#'   fails for a reason of its own, not for want of depth, and is left out of
#'   `by_expected`. Reported in `chronic`.
#' @param min_bin_obs Fewest observations an expected-count bin may hold; sparse
#'   bins are merged into their upper neighbour.
#' @param breaks Efficiency bin edges. `NULL` (default) uses deciles of the
#'   observed efficiency, which adapts to the scale of the counts. Fixed edges
#'   assume a scale: UMI counts and read counts are not comparable, since a UMI
#'   is a molecule and a read is a read, and on development data a whole MIP
#'   panel sat inside what would have been the lowest fixed bin while being more
#'   accurate than an amplicon panel at the same nominal efficiency.
#' @section Two curves:
#' `by_efficiency` bins *targets* by their efficiency (counts per unit size
#' factor) -- the curve the `"efficiency"` rule of [call_deletion()] reads.
#' `by_expected` bins *observations* by their expected count, size factor x
#' efficiency, which is what a zero in one sample actually depends on, and is
#' the curve the default `"joint"` rule reads. Measured across two amplicon
#' panels, real and in-silico, the dropout rate falls smoothly with expected
#' count, while the bottom efficiency bin was decided by a handful of targets
#' failing for reasons of their own -- on one panel three targets carried 90% of
#' its zeros. Those are the `chronic` targets. Expected-count bins are spaced in
#' log2 half-steps over the observed range, so no count scale is assumed.
#'
#' @return A list: `by_efficiency` and `by_expected` (tibbles), `breaks` (the
#'   efficiency bin edges used, so a caller can place new probes on the same
#'   curve), `min_observed` (the lowest efficiency measured), `chronic` (targets
#'   left out of `by_expected`), `co_dropout` (the observed joint rate over the
#'   independence prediction), and `n_samples`.
#' @examples
#' \dontrun{
#' cal <- deletion_calibration(cov, norm_targets, panel)
#' cal$by_efficiency
#' }
#' @export
deletion_calibration <- function(cov, norm_targets, panel = NULL,
                                 max_sample_dropout = 0.02, breaks = NULL,
                                 chronic_ratio = 10, min_bin_obs = 500) {
  nt <- intersect(norm_targets, colnames(cov))
  sf <- 2^size_factor_normalize(cov, nt, rownames(cov))$sf
  eff <- colSums(cov[, nt, drop = FALSE]) / sum(sf)
  rel <- nt[colMeans(cov[, nt, drop = FALSE] == 0) <= 0.10]
  if (length(rel) < 10) rel <- nt
  ok <- rowMeans(cov[, rel, drop = FALSE] == 0) <= max_sample_dropout

  if (is.null(breaks)) {
    breaks <- unique(stats::quantile(eff, seq(0, 1, 0.1), na.rm = TRUE))
    if (length(breaks) < 3) breaks <- c(0, Inf)
  }
  breaks[1] <- -Inf; breaks[length(breaks)] <- Inf
  b <- cut(eff, breaks)
  lower <- breaks[-length(breaks)]
  by_eff <- dplyr::bind_rows(lapply(seq_along(levels(b)), function(k) {
    lv <- levels(b)[k]
    i <- which(b == lv)
    if (!length(i)) return(NULL)
    Z <- cov[ok, nt[i], drop = FALSE] == 0
    ## A clean calibration set gives zero observed failures, and a rate of zero
    ## would say the call is infallible when it only says the set is too small
    ## to resolve one. Carry the exact binomial upper bound alongside, and let
    ## downstream use that -- with 0 in N it is about 3/N, not 0.
    ub <- stats::binom.test(sum(Z), length(Z))$conf.int[2]
    tibble::tibble(efficiency = lv, lower_edge = lower[k], n_probes = length(i),
                   n_obs = length(Z), n_zero = sum(Z),
                   fpr = mean(Z), fpr_upper = ub)
  }))

  co <- NA_real_
  if (!is.null(panel)) {
    ## A target in two genes counts in both; an unannotated target is a
    ## singleton, dropped below.
    tgn <- target_genes(panel)[match(nt, panel$target_name)]
    g <- split(rep(nt, lengths(tgn)), unlist(tgn))
    g <- g[vapply(g, length, 1L) >= 2]
    if (length(g)) {
      obs <- vapply(g, function(tg) {
        Z <- cov[ok, tg, drop = FALSE] == 0
        mean(rowSums(Z) == length(tg))
      }, numeric(1))
      ind <- vapply(g, function(tg)
        prod(colMeans(cov[ok, tg, drop = FALSE] == 0)), numeric(1))
      ## A locus where some probe never drops out contributes a zero to the
      ## independence prediction and nothing to the ratio; averaging those in
      ## makes the whole estimate NA or infinite.
      use <- is.finite(ind) & ind > 0
      if (any(use)) co <- mean(obs[use]) / mean(ind[use])
    }
  }
  ## ---- by expected count, per observation ----
  E  <- outer(sf[ok], eff)
  Z  <- cov[ok, nt, drop = FALSE] == 0
  ## A chronic target is one that fails far more than its OWN depth explains, so
  ## it is judged against a provisional curve evaluated at its own expected
  ## counts. Comparing every target with the panel's median depth instead would
  ## leave the low-efficiency ones unassessable -- the very ones most likely to
  ## be chronic.
  prov <- expected_curve(E, Z, min_bin_obs)
  exp_zero_t <- colSums(matrix(rate_at_expected(E, prov), nrow(E), ncol(E)))
  obs_zero_t <- colSums(Z)
  chronic <- nt[obs_zero_t > chronic_ratio * pmax(exp_zero_t, 1)]
  keep <- !nt %in% chronic
  if (!any(keep)) keep <- rep(TRUE, length(nt))
  by_exp <- expected_curve(E[, keep, drop = FALSE], Z[, keep, drop = FALSE], min_bin_obs)

  list(by_efficiency = by_eff, by_expected = by_exp, breaks = breaks,
       chronic = chronic,
       ## The lowest efficiency actually measured. The curve says nothing below
       ## it, so a derived floor must never fall under it.
       min_observed = min(eff, na.rm = TRUE),
       co_dropout = co, n_samples = sum(ok))
}

## Dropout rate by expected count, in log2 half-step bins over the observed
## range, sparse bins merged upward. Spacing on a log scale assumes no count
## scale: a UMI panel and a read panel each get bins across their own range.
expected_curve <- function(E, Z, min_bin_obs = 500) {
  e <- as.vector(E); z <- as.vector(Z)
  pos <- e > 0; e <- e[pos]; z <- z[pos]
  if (!length(e)) return(tibble::tibble(lower = Inf, upper_edge = Inf, n_obs = 0L,
                                        n_zero = 0L, fpr = NA_real_, fpr_upper = NA_real_))
  lo <- floor(2 * log2(min(e))) / 2; hi <- ceiling(2 * log2(max(e))) / 2
  br <- 2^seq(lo, max(hi, lo + 0.5), by = 0.5)
  ## The first edge is the lowest expected count measured: the curve says
  ## nothing below its own range, so an observation there gets no rate at all.
  br[1] <- min(e); br[length(br)] <- Inf
  ## Merge sparse bins. With no failures observed, the upper bound is set by the
  ## bin's size alone, so a thin bin would hand its observations a looser rate
  ## than the bins below it -- and the thin one is usually at the top, i.e. the
  ## deepest observations of all.
  repeat {
    n <- tabulate(findInterval(e, br, rightmost.closed = TRUE), nbins = length(br) - 1)
    small <- which(n < min_bin_obs)
    if (!length(small) || length(br) <= 2) break
    k <- small[1]
    ## drop the edge that merges it into a neighbour: upward, or downward when
    ## it is the top bin
    br <- br[-(if (k == length(n)) k else k + 1)]
  }
  i <- findInterval(e, br, rightmost.closed = TRUE)
  out <- lapply(seq_len(length(br) - 1), function(k) {
    zk <- z[i == k]; nk <- length(zk); kz <- sum(zk)
    tibble::tibble(lower = br[k], upper_edge = br[k + 1], n_obs = nk, n_zero = kz,
                   fpr = if (nk) kz / nk else NA_real_,
                   fpr_upper = if (nk) stats::binom.test(kz, nk)$conf.int[2] else NA_real_)
  })
  tab <- dplyr::bind_rows(out)
  ## An empty bin has no bound of its own; carry the one from the bin below,
  ## where there is less depth and so at least as much dropout. Then enforce
  ## that the bound never rises with expected count: dropout does not increase
  ## with depth, so a thin bin -- usually the deepest, where fewest
  ## observations land -- must not hand its samples a looser rate than the
  ## better-measured bins beneath it.
  u <- tab$fpr_upper
  for (k in seq_along(u)) if (is.na(u[k])) u[k] <- if (k > 1) u[k - 1] else 1
  tab$fpr_upper <- cummin(u)
  tab
}

## False-dropout rate for observations at expected count `E`: the upper bound
## of their bin. Below the curve, or in an empty bin, there is no evidence, and
## the rate is 1 -- such an observation can never support a deletion.
rate_at_expected <- function(E, curve) {
  i <- findInterval(E, curve$lower)
  r <- curve$fpr_upper[pmax(i, 1L)]
  r[i < 1L | is.na(r)] <- 1
  r
}

#' Call a deletion at one locus
#'
#' A per-sample deletion call with a false-positive rate measured from your own
#' panel rather than assumed. Use it when the locus has no reciprocal partner; if
#' the event also raises coverage somewhere, [reciprocal_signal()] is stronger,
#' because a gain is positive evidence and a zero never is.
#'
#' The call itself is simple -- every probe at zero, in a sample that could have
#' shown otherwise. What decides "could have shown otherwise" is the `rule`:
#'
#' \describe{
#'   \item{`"joint"` (default)}{Each probe, in each sample, gets a false-dropout
#'     rate from the expected-count curve of [deletion_calibration()] at that
#'     sample's expected count -- or the probe's own measured failure rate, if
#'     that is higher (see *A probe's own failure rate*). A sample is callable
#'     when the chance that all its informative probes read zero by accident --
#'     the worst probe's rate times each other's rate x `co_dropout` -- is at most
#'     `max_joint_fpr`. It is called deleted only if *every* probe with data
#'     reads zero: a flaky probe earns no credit in the probability, but
#'     requiring it to be zero can only add specificity.}
#'   \item{`"efficiency"`}{The earlier rule: probes are usable above an
#'     efficiency floor (`min_efficiency`, derived from the efficiency curve if
#'     not given), and a sample is callable if its weakest usable probe expects
#'     at least that many counts. Passing `min_efficiency` selects this rule.}
#' }
#'
#' On ten truth-bearing cohorts across two amplicon panels, real and in-silico,
#' the joint rule found close to three times the deletions the efficiency rule
#' did at the same precision, cut false positives at a multi-probe locus by an
#' order of magnitude, and still refused a weak single probe whose zeros the
#' efficiency rule had correctly refused. The thresholds were chosen on those
#' data; treat them as a starting point.
#'
#' @section A probe's own failure rate:
#' The calibration curve describes other targets. A probe can fail for reasons
#' of its own -- polymorphism under a primer, repetitive sequence that will not
#' assemble -- and no curve built elsewhere can see that. So each probe's
#' failure rate is measured in the samples that should see it well (curve rate
#' at most `well_covered_fpr`): how often it reads zero *alone*, with no other
#' probe of the locus that the sample sees well also at zero. A real deletion
#' removes neighbouring probes together; a failing probe fails by itself. A
#' single-probe locus has no partner to tell the two apart: there its zeros are
#' indistinguishable from the deletions being looked for, so no own-rate is
#' charged and the curve stands alone. That is why a lone weak probe is rarely
#' callable -- its expected count is low, so the curve itself refuses it --
#' while a lone strong probe still works. Reported per probe as `own_rate`,
#' with `zero_well` and `concordance`.
#'
#' What matters is everything attached to it. `expected_fp` is
#' the number of calls the panel would have produced with no deletions present at
#' all, and it is the first thing to read: forty calls against two expected false
#' positives is a finding, and forty against thirty is not.
#'
#' @section Choosing probes:
#' Efficiency decides whether a locus is callable, and the cliff is steep. From
#' [deletion_calibration()] on development data, at the default sample gate:
#'
#' \tabular{lr}{
#'   counts per unit size factor \tab false-positive rate \cr
#'   under 50   \tab 1.1e-1 \cr
#'   50 to 200  \tab 5e-3 to 2e-2 \cr
#'   200 to 400 \tab 2.3e-3 \cr
#'   400 to 800 \tab 9.3e-4 \cr
#'   over 800   \tab 7.3e-4
#' }
#'
#' Hence `min_efficiency = 200` as a floor rather than a target. A probe below it
#' is not a weak probe, it is not a probe: at 11% error a "deletion" from one
#' carries essentially no information. Prefer one strong probe to several weak
#' ones -- and note that a nearby probe is not a second opinion, since a break
#' that removes one usually removes both.
#'
#' @param cov Sample x target count matrix.
#' @param probes Targets at the locus under test.
#' @param norm_targets Targets for the size factor and for calibration.
#' @param panel Optional [cnv_panel()], improving the joint-rate estimate.
#' @param min_efficiency Least counts per unit size factor a probe may yield.
#'   `NULL` (default) derives it from the calibration curve as the lowest
#'   threshold above which every bin meets `max_probe_fpr`. Pass a number to fix
#'   it. Deriving it is what makes this transfer between count types.
#' @param max_probe_fpr Error rate a probe must beat to be used, when
#'   `min_efficiency` is derived (`"efficiency"` rule).
#' @param rule `"joint"` (default) or `"efficiency"`; see Details. Supplying
#'   `min_efficiency` implies `"efficiency"`.
#' @param max_joint_fpr Largest chance, per sample, that all its informative
#'   probes read zero by accident, for the sample to be callable (`"joint"`).
#' @param well_covered_fpr Curve rate at or below which a sample counts as
#'   seeing a probe well, for measuring the probe's own failure rate.
#' @param max_unconfirmed_zero Zero rate, among well-covered samples, beyond
#'   which a probe with no partner to confirm it is treated as failing rather
#'   than as deleted. Raise it where the event really is that common, and read
#'   `probes_unconfirmed` in the `"fpr"` attribute.
#' @param max_sample_dropout Largest fraction of reliable normalisation targets
#'   a sample may already have at zero and still be called.
#' @param calibration A pre-computed [deletion_calibration()]. The calibration
#'   depends on the panel and the samples, not on the locus, so a screen over
#'   many loci should compute it once and pass it here rather than repeating it
#'   for every locus.
#' @param ... Passed to [dropout_power()].
#' @return A tibble, one row per sample, with `"probes"` and `"fpr"` attributes.
#' @seealso [deletion_calibration()], [reciprocal_signal()],
#'   [deletion_blind_spot()].
#' @examples
#' nt <- setdiff(cnv_example$panel$target_name,
#'               cnv_example$panel$target_name[cnv_example$panel$gene_id %in%
#'                                           c("geneA", "geneB")])
#' m <- as.matrix(stats::xtabs(reads ~ specimen_name + target_name, cnv_example$counts))
#' d <- call_deletion(m, cnv_example$panel$target_name[
#'                         cnv_example$panel$gene_id == "geneB"], nt)
#' attr(d, "fpr")
#' @export
call_deletion <- function(cov, probes, norm_targets, panel = NULL,
                          min_efficiency = NULL, max_probe_fpr = 0.01,
                          max_sample_dropout = 0.02, calibration = NULL,
                          rule = c("joint", "efficiency"), max_joint_fpr = 0.005,
                          well_covered_fpr = 0.005, max_unconfirmed_zero = 0.10,
                          ...) {
  rule <- match.arg(rule)
  if (!is.null(min_efficiency)) rule <- "efficiency"
  cal <- if (is.null(calibration) || is.null(calibration$by_expected))
    deletion_calibration(cov, norm_targets, panel,
                         max_sample_dropout = max_sample_dropout)
  else calibration
  if (rule == "joint")
    return(call_deletion_joint(cov, probes, norm_targets, cal, max_joint_fpr,
                               well_covered_fpr, max_unconfirmed_zero,
                               max_sample_dropout, ...))
  bins <- cal$by_efficiency

  ## Derive the floor rather than assume one: the lowest cut point above which
  ## *every* bin meets the target. Taking the first bin that passes would accept
  ## a low one while a higher, worse bin sat above it, and the curve is not
  ## always monotone.
  if (is.null(min_efficiency)) {
    ok_bin <- bins$fpr_upper <= max_probe_fpr
    all_above <- rev(cumprod(rev(as.integer(ok_bin))) > 0)
    ## Floored at the lowest efficiency the curve actually covers. When every
    ## bin passes, the honest answer is "as low as I measured", not "zero" --
    ## the calibration has no evidence below its own range.
    min_efficiency <- if (any(all_above))
      max(cal$min_observed, bins$lower_edge[which(all_above)[1]]) else Inf
  }

  dp <- dropout_power(cov, probes, norm_targets,
                      max_sample_dropout = max_sample_dropout, ...)
  pt <- attr(dp, "probes")
  usable <- pt$mu_per_sf >= min_efficiency
  pt$usable <- usable
  if (!any(usable))
    warning("No probe at this locus reaches min_efficiency = ",
            signif(min_efficiency, 3), " (best is ", round(max(pt$mu_per_sf)),
            "). A zero here cannot be distinguished from failure to amplify; ",
            "report the locus as unassessable rather than calling it.",
            call. = FALSE)

  ## Place each probe on the curve using the breaks the calibration actually
  ## used. Assuming fixed edges here would silently miss on an adaptive curve
  ## and hand every probe the worst bin's rate.
  rate_of <- function(e, col) {
    i <- findInterval(e, cal$breaks, rightmost.closed = TRUE, all.inside = TRUE)
    r <- bins[[col]][match(levels(cut(e, cal$breaks))[i], bins$efficiency)]
    ifelse(is.na(r), max(bins[[col]], na.rm = TRUE), r)
  }
  p1  <- if (any(usable)) max(rate_of(pt$mu_per_sf[usable], "fpr")) else NA_real_
  p1u <- if (any(usable)) max(rate_of(pt$mu_per_sf[usable], "fpr_upper")) else NA_real_
  k   <- sum(usable)
  co  <- if (is.finite(cal$co_dropout)) cal$co_dropout else 1
  fpr  <- if (is.na(p1))  NA_real_ else min(p1,  p1  * (p1  * co)^(k - 1))
  fpru <- if (is.na(p1u)) NA_real_ else min(p1u, p1u * (p1u * co)^(k - 1))
  ## The calibration set cannot resolve a rate below about 1/n. Anything smaller
  ## is extrapolation from the single-probe rate and the co-dropout factor.
  resolution <- 1 / max(1L, cal$n_samples)

  keep <- pt$probe[usable]
  n0 <- if (length(keep)) rowSums(cov[, keep, drop = FALSE] == 0) else NA_integer_
  out <- dp
  out$n_usable_probes <- k
  out$n_zero_usable   <- unname(n0)
  ## The same floor gates samples, but only across the probes actually used --
  ## letting a discarded probe set the per-sample bar would undo the point of
  ## discarding it, and made every sample uncallable at a locus with one weak
  ## probe and one strong one.
  out$expected_at_worst <- if (k) dp$size_factor * min(pt$mu_per_sf[usable]) else 0
  out$callable <- k > 0 & dp$sample_dropout <= max_sample_dropout &
                  out$expected_at_worst >= min_efficiency
  out$is_deleted      <- out$callable & !is.na(n0) & n0 == k
  attr(out, "probes") <- pt
  attr(out, "fpr") <- tibble::tibble(
    rule = "efficiency",
    n_usable_probes = k,
    min_efficiency = min_efficiency,
    per_probe_fpr = p1,
    per_probe_fpr_upper = p1u,
    co_dropout = co,
    joint_fpr = fpr,
    joint_fpr_upper = fpru,
    resolution_limit = resolution,
    extrapolated = isTRUE(fpr < resolution),
    n_callable = sum(out$callable),
    n_called = sum(out$is_deleted),
    ## From the upper bound, and floored at what the calibration set can
    ## resolve. Without the floor a many-probe locus reports an expectation like
    ## 1e-42 -- a number no dataset of a few thousand samples can support, and
    ## one that reads as proof rather than as extrapolation.
    expected_fp = max(fpru, resolution, na.rm = TRUE) * sum(out$callable),
    excess_over_fp = sum(out$is_deleted) -
      max(fpru, resolution, na.rm = TRUE) * sum(out$callable))
  out
}

## The "joint" rule of call_deletion(). Kept apart from the efficiency rule so
## each reads straight through.
call_deletion_joint <- function(cov, probes, norm_targets, cal, max_joint_fpr,
                                well_covered_fpr, max_unconfirmed_zero,
                                max_sample_dropout, ...) {
  dp <- dropout_power(cov, probes, norm_targets,
                      max_sample_dropout = max_sample_dropout, ...)
  pt <- attr(dp, "probes")
  pr <- pt$probe
  sf <- dp$size_factor
  okS <- dp$sample_dropout <= max_sample_dropout
  ## Each observation's rate from the expected-count curve.
  E <- outer(sf, pt$mu_per_sf)
  P <- matrix(rate_at_expected(E, cal$by_expected), nrow(E), ncol(E))
  Z <- cov[dp$specimen_name, pr, drop = FALSE] == 0

  ## A probe's own failure rate: zeros among samples that see it well, counting
  ## only the ones no well-seen partner shares. A single probe has no partner,
  ## so every zero counts.
  well <- P <= well_covered_fpr & okS
  stats_j <- lapply(seq_along(pr), function(j) {
    w <- well[, j]; n <- sum(w)
    zw <- if (n) mean(Z[w, j]) else NA_real_
    others <- seq_along(pr)[-j]
    ## Concordance is measured only over the zeros that COULD have been
    ## confirmed -- those in a sample that also sees a partner well. A sample
    ## too shallow to see the partner is no evidence either way, and counting it
    ## as unconfirmed would charge the probe for the very deletions being
    ## sought.
    idx <- which(w & Z[, j])
    if (length(others) && length(idx)) {
      hasp <- vapply(idx, function(i) any(well[i, others]), logical(1))
      conc <- if (any(hasp))
        mean(vapply(idx[hasp], function(i) {
          o <- others[well[i, others]]; any(Z[i, o])
        }, logical(1))) else NA_real_
    } else conc <- NA_real_
    ## Only identifiable against a partner. With no well-seen partner -- a
    ## single-probe locus, or one whose partners this sample cannot see -- the
    ## probe's zeros ARE the deletions being looked for, and charging them to
    ## the probe makes a locus uncallable in exactly the cohorts where the
    ## event is present. There the curve rate stands alone.
    own <- if (is.na(zw)) 0
           else if (!is.na(conc)) zw * (1 - conc)
           ## Unidentifiable: no partner could confirm these zeros. Up to
           ## `max_unconfirmed_zero` they are taken at face value, as the
           ## deletions being looked for. Beyond it they are charged to the
           ## probe: a locus absent from more than that share of a cohort cannot
           ## be told from a probe that does not work, and calling it would
           ## report an `expected_fp` the data cannot support.
           else if (zw > max_unconfirmed_zero) zw else 0
    c(n_well = n, zero_well = zw, concordance = conc, own_rate = own)
  })
  st <- do.call(rbind, stats_j)
  P <- sweep(P, 2, st[, "own_rate"], pmax)

  co <- if (is.finite(cal$co_dropout) && cal$co_dropout > 1) cal$co_dropout else 1
  ## The worst informative probe, times each other's rate inflated by the
  ## measured co-dropout. A probe whose rate x co_dropout reaches 1 adds nothing
  ## and is left out of the product (the best probe always stays in).
  joint <- vapply(seq_len(nrow(P)), function(i) {
    p <- P[i, ]
    inf <- p * co < 1 | p == min(p)
    ps <- sort(p[inf])
    ps[length(ps)] * prod(pmin(1, ps[-length(ps)] * co))
  }, numeric(1))
  ## Every probe with data must be zero, informative or not.
  req <- P < 1
  k <- rowSums(req)
  n0 <- rowSums(req & Z)
  resolution <- 1 / max(1L, cal$n_samples)

  out <- dp
  out$n_usable_probes <- unname(k)
  out$n_zero_usable   <- unname(n0)
  out$joint_fpr       <- joint
  out$callable   <- okS & k > 0 & joint <= max_joint_fpr
  out$is_deleted <- out$callable & n0 == k
  pt$n_well      <- st[, "n_well"]
  pt$zero_well   <- st[, "zero_well"]
  pt$concordance <- st[, "concordance"]
  pt$own_rate    <- st[, "own_rate"]
  pt$usable      <- colSums(req) > 0
  ## Zeros no partner could confirm, at a rate the curve cannot explain. Named
  ## so a reader can see why a locus went uncallable, or why one that was called
  ## should be treated with care.
  unconf <- pt$probe[is.na(pt$concordance) & !is.na(pt$zero_well) &
                     pt$zero_well > max_unconfirmed_zero]
  if (length(unconf))
    warning(length(unconf), " probe(s) at this locus read zero in more than ",
            round(100 * max_unconfirmed_zero), "% of well-covered samples with no ",
            "partner probe to confirm it: ", paste(unconf, collapse = ", "),
            ". Those zeros are charged to the probe, not called as deletions. ",
            "Add a second probe at the locus, use reciprocal_signal(), or raise ",
            "max_unconfirmed_zero if the event really is that common.",
            call. = FALSE)
  if (!any(out$callable))
    warning("No sample reaches max_joint_fpr = ", signif(max_joint_fpr, 3),
            " at this locus. A zero here cannot be distinguished from failure ",
            "to amplify; report the locus as unassessable rather than calling it.",
            call. = FALSE)
  jc <- joint[out$callable]
  attr(out, "probes") <- pt
  attr(out, "fpr") <- tibble::tibble(
    rule = "joint",
    n_usable_probes = if (any(out$callable)) max(k[out$callable]) else 0L,
    max_joint_fpr = max_joint_fpr,
    co_dropout = co,
    joint_fpr = if (length(jc)) stats::median(jc) else NA_real_,
    joint_fpr_upper = if (length(jc)) max(jc) else NA_real_,
    resolution_limit = resolution,
    extrapolated = any(jc < resolution),
    n_chronic = length(cal$chronic),
    probes_unconfirmed = length(unconf),
    n_callable = sum(out$callable),
    n_called = sum(out$is_deleted),
    ## Summed per sample, each floored at what the calibration set can resolve.
    expected_fp = sum(pmax(jc, resolution)),
    excess_over_fp = sum(out$is_deleted) - sum(pmax(jc, resolution)))
  out
}
