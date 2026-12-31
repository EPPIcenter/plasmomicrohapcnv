#' Score a reciprocal copy-number event
#'
#' Some structural events raise coverage at one locus and remove it at another --
#' a segment of one chromosome replacing the end of a second. The two halves are
#' not equally informative, and the asymmetry is the point of testing them
#' together.
#'
#' The **gain** side is an ordinary duplication: bounded, measurable, and about
#' one log2 unit. It carries three things a deletion cannot. It is quantitative,
#' so its magnitude can be checked against what the copy change predicts. It is
#' positive evidence, so it cannot be produced by a sample failing to amplify.
#' And it therefore acts as a per-sample positive control: a sample showing the
#' expected gain demonstrably worked, which is exactly what a zero elsewhere
#' cannot demonstrate on its own.
#'
#' The **loss** side supplies specificity. A locus can be duplicated for reasons
#' unrelated to the event, so a gain alone is weak; requiring loss at the
#' partner locus removes most of that.
#'
#' On the panel this was developed against, the gain side alone flagged 124
#' samples and the loss side alone 85, of which 41 carried both -- a 33-fold
#' enrichment of loss given gain. Those 41 had a median gain of 1.056 log2,
#' against the 1.0 a single extra copy predicts, and a median panel-wide dropout
#' of zero at above-average depth. A quantitative match of that kind is worth
#' more than any threshold.
#'
#' Read `median_l2_up` with one caveat: it is measured among **called** samples,
#' so where the gain side is marginally powered it is biased upward -- only the
#' events that cleared the threshold are in it. A well-powered locus lands close
#' to `expected_up_l2`; a weak one reads high. Treat a large overshoot as a sign
#' the gain side is underpowered rather than as evidence of more copies.
#'
#' @param cov Sample x target count matrix.
#' @param up_probes Targets expected to gain copies.
#' @param down_probes Targets expected to be lost.
#' @param norm_targets Targets for the size factor. Must exclude both sides of
#'   the event and every other copy-number-variable locus.
#' @param batch Named vector of batch labels, or `NULL` to infer.
#' @param expected_up_l2 Log2 gain a single extra copy predicts.
#' @param z_up,z_down Thresholds in null SDs for the two sides. The scale is
#'   estimated one-sidedly -- from below the median for the gain, above it for
#'   the loss -- so that the events being sought do not inflate the null they
#'   are measured against.
#' @param n_svd Latent factors to remove.
#' @param ratios Optional pre-computed log2 ratio matrix. Supply this when the
#'   caller has already normalised, so the two do not disagree: recomputing here
#'   with different parameters would score the same samples differently from the
#'   rest of the analysis.
#' @return A tibble, one row per sample, with a `"summary"` attribute carrying
#'   the counts and the observed median gain among calls.
#' @seealso [dropout_power()] for the loss side alone, [deletion_blind_spot()]
#'   for what the panel cannot see.
#' @examples
#' # The fixture carries no reciprocal event; this shows the call and its output.
#' m  <- as.matrix(stats::xtabs(reads ~ specimen_name + target_name, cnv_example$counts))
#' pl <- cnv_example$panel
#' gain <- pl$target_name[pl$gene_id == "geneA"]
#' loss <- pl$target_name[pl$gene_id == "geneB"]
#' r <- reciprocal_signal(m, up_probes = gain, down_probes = loss,
#'                        norm_targets = setdiff(pl$target_name, c(gain, loss)),
#'                        batch = cnv_example$batch, n_svd = 4)
#' attr(r, "summary")
#' @export
reciprocal_signal <- function(cov, up_probes, down_probes, norm_targets,
                              batch = NULL, expected_up_l2 = 1,
                              z_up = 4, z_down = -4, n_svd = 10,
                              ratios = NULL) {
  up   <- intersect(up_probes, colnames(cov))
  down <- intersect(down_probes, colnames(cov))
  nt   <- setdiff(intersect(norm_targets, colnames(cov)), c(up, down))
  if (!length(up) || !length(down))
    stop("Both sides need at least one probe present in `cov`.", call. = FALSE)
  if (length(intersect(norm_targets, c(up, down))))
    warning("`norm_targets` overlapped the event and has been trimmed; the ",
            "event would otherwise have helped normalise itself.", call. = FALSE)

  if (is.null(ratios)) {
    sfn <- size_factor_normalize(cov, nt, rownames(cov))
    raw <- center_on_reference(sfn$C, rownames(cov))$R
    if (is.null(batch)) batch <- infer_batches(raw, nt)
    R <- svd_denoise(center_targets(sfn$C, rownames(cov), "batch", batch), n_svd, nt)
  } else {
    R <- ratios
    if (is.null(batch))
      batch <- stats::setNames(rep(NA_character_, nrow(R)), rownames(R))
  }
  up <- intersect(up, colnames(R)); down <- intersect(down, colnames(R))
  if (!length(up) || !length(down))
    stop("Both sides need at least one probe in the ratio matrix.", call. = FALSE)
  cov <- cov[rownames(R), , drop = FALSE]

  med <- function(tg) matrixStats::rowMedians(R[, tg, drop = FALSE], na.rm = TRUE)
  ## One-sided scale. A plain MAD over everyone is inflated by the very events
  ## being looked for -- at 9% prevalence a genuine one-copy gain scored z = 2.3
  ## and went uncalled. Events push only one tail, so estimate the scale from
  ## the other one: below the median for a gain, above it for a loss.
  zof <- function(v, side) {
    c0 <- stats::median(v, na.rm = TRUE)
    half <- if (side == "up") c0 - v[v <= c0] else v[v >= c0] - c0
    sc <- 1.4826 * stats::median(half, na.rm = TRUE)
    if (!is.finite(sc) || sc <= 0) sc <- stats::mad(v, na.rm = TRUE)
    (v - c0) / sc
  }
  lu <- med(up); ld <- med(down)
  ## Compute the flags before building the tibble. tibble() evaluates its
  ## arguments in order and lets later ones see earlier ones, so writing
  ## `gain = zu >= z_up` inside it would compare the new z_up *column* against
  ## itself rather than against the threshold, and call every sample.
  zu <- zof(lu, "up"); zd <- zof(ld, "down")
  is_gain <- zu >= z_up
  is_loss <- zd <= z_down
  n0 <- rowSums(cov[, down, drop = FALSE] == 0)
  ## Dropout propensity measured on probes that work, as in dropout_power()
  rel <- nt[colMeans(cov[, nt, drop = FALSE] == 0) <= 0.10]
  if (length(rel) < 10) rel <- nt

  out <- tibble::tibble(
    specimen_name = rownames(R),
    l2_up = unname(lu), z_up = unname(zu),
    l2_down = unname(ld), z_down = unname(zd),
    n_probes_down = length(down), n_zero_down = unname(n0),
    all_zero_down = unname(n0 == length(down)),
    sample_dropout = unname(rowMeans(cov[, rel, drop = FALSE] == 0)),
    gain = unname(is_gain), loss = unname(is_loss))
  out$is_event <- out$gain & out$loss
  ## The gain side is the positive control: a sample showing the expected gain
  ## amplified successfully, so its zeros mean something.
  out$verified_by_gain <- out$is_event &
    abs(out$l2_up - expected_up_l2) <= 0.5 * expected_up_l2
  out$batch <- unname(batch[out$specimen_name])

  attr(out, "summary") <- reciprocal_summary(out, expected_up_l2)
  out
}

## Counts over the rows of a reciprocal_signal() result.
reciprocal_summary <- function(out, expected_up_l2) {
  ## With no events these are undefined, not zero. Say NA rather than emitting
  ## NaN, so an empty result reads as "nothing found" rather than "found nothing
  ## with a gain of exactly zero".
  none <- sum(out$is_event) == 0L
  tibble::tibble(
    n_gain = sum(out$gain), n_loss = sum(out$loss), n_both = sum(out$is_event),
    enrichment = if (!any(out$gain) || !any(out$loss)) NA_real_
                 else mean(out$loss[out$gain]) / mean(out$loss),
    median_l2_up = if (none) NA_real_
                   else stats::median(out$l2_up[out$is_event], na.rm = TRUE),
    expected_up_l2 = expected_up_l2,
    frac_all_zero_down = if (none) NA_real_
                         else mean(out$all_zero_down[out$is_event]))
}

#' Where a one-sided deletion would be invisible
#'
#' A deletion that runs from a break to the end of a chromosome removes
#' everything distal to the break. Whether the panel notices depends entirely on
#' where its targets sit, and the answer is often that a wide window is
#' unobservable. This reports that window.
#'
#' It exists because the failure is silent. On one panel the usable probes for a
#' clinically important gene sat 24 kb centromere-side of it, with **no** targets
#' between them and the gene and **none** distal to it. Any break inside that
#' 24 kb window removed the gene while leaving every usable probe intact, so one
#' of the two known deletion mechanisms was undetectable -- and nothing in the
#' output said so. Prevalence from such a panel is a lower bound on one
#' mechanism, not an estimate of deletion frequency.
#'
#' @param panel A [cnv_panel()].
#' @param locus Gene id(s), target name(s) or region(s); see [resolve_locus()].
#' @param direction `"distal"` for breaks losing everything at higher
#'   coordinates, `"proximal"` for the reverse.
#' @param usable Targets that produce data, and so can witness where a deletion
#'   stops. Defaults to every target not failing hard QC; `$blind_spot()`
#'   passes the targets that survived QC in the analysis.
#' @return A one-row tibble: the flanking probes, the size of the blind window,
#'   and how many targets lie beyond the locus.
#' @examples
#' deletion_blind_spot(cnv_panel(cnv_example$panel), "geneB")
#' @export
deletion_blind_spot <- function(panel, locus,
                                direction = c("distal", "proximal"),
                                usable = NULL) {
  direction <- match.arg(direction)
  pr <- panel[panel$target_name %in% resolve_locus(panel, locus), ]
  ch <- pr$chrom[1]
  ## Only probes that produce data can witness a break: a hard-QC probe, or one
  ## that failed target QC, would report a retained edge that does not exist.
  if (is.null(usable)) usable <- panel$target_name[!panel$qc_hard]
  same <- panel[!is.na(panel$chrom) & panel$chrom == ch &
                !panel$target_name %in% pr$target_name &
                panel$target_name %in% usable, ]
  lo <- min(pr$start); hi <- max(pr$end)

  if (direction == "distal") {
    inner <- same[same$end <= lo, ]          # probes that survive the break
    beyond <- same[same$start >= hi, ]       # probes that would also be lost
    edge <- if (nrow(inner)) inner$target_name[which.max(inner$end)] else NA_character_
    gap  <- if (nrow(inner)) lo - max(inner$end) else NA_real_
  } else {
    inner <- same[same$start >= hi, ]
    beyond <- same[same$end <= lo, ]
    edge <- if (nrow(inner)) inner$target_name[which.min(inner$start)] else NA_character_
    gap  <- if (nrow(inner)) min(inner$start) - hi else NA_real_
  }
  tibble::tibble(
    locus = locus_label(locus),
    chrom = ch, direction = direction,
    nearest_retained_probe = edge,
    blind_window_bp = gap,
    n_probes_beyond = nrow(beyond),
    ## With nothing beyond the locus, its own probes are the only witnesses; if
    ## they do not amplify, the mechanism is undetectable at any depth.
    detectable_only_by_locus_probes = nrow(beyond) == 0)
}
