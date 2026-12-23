#' Plot log2 ratios by call
#'
#' A boxplot of the per-sample log2 ratio, split by the call, with the null
#' centre and the expected duplication level drawn in. This is the first plot to
#' look at after calling: it shows at a glance whether the two groups separate,
#' where the threshold fell, and how much of the spread is null width rather
#' than signal.
#'
#' Read it as a check on the *shape* of the result, not as the result:
#'
#' \describe{
#'   \item{Overlap between `dup` and `no_dup`}{expected when `dup_sep` is small.
#'     If they overlap badly at a large `dup_sep`, something upstream is wrong --
#'     usually probes at the locus left in the normalisation set.}
#'   \item{`dup` sitting well below `dup_l2r`}{the events are subclonal, mixed,
#'     or the locus is partly covered. A perfect duplication in a clonal sample
#'     lands near the dashed line.}
#'   \item{A long upper tail in `no_dup`}{the threshold may be too lax, or one
#'     probe is dragging the pooled score; check `profile_probes()`.}
#' }
#'
#' Points are overlaid for the called group only, which is usually small; at
#' high prevalence set `jitter = FALSE`.
#'
#' @param calls A tibble from `MicrohapCNV$call()` or `$call_segment()`.
#' @param l2r_col Column holding the log2 ratio. For a segment result, name the
#'   locus column you want, e.g. `"geneA_l2r"`.
#' @param group_col Column to split on. Defaults to `cov_call` when present,
#'   otherwise `is_dup`.
#' @param dup_l2r Expected log2 ratio of a duplication, drawn as a dashed line.
#' @param jitter Overlay individual points for the duplicated group.
#' @param title Plot title.
#' @return A `ggplot` object.
#' @examples
#' \dontrun{
#' calls <- cnv$call("geneA")
#' plot_log2(calls)
#' plot_log2(cnv$call_segment(c("geneA", "geneB")), l2r_col = "geneA_l2r")
#' }
#' @export
plot_log2 <- function(calls, l2r_col = "l2r", group_col = NULL,
                      dup_l2r = 0.9, jitter = TRUE, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("plot_log2() needs the 'ggplot2' package.", call. = FALSE)
  if (!l2r_col %in% names(calls))
    stop("No column '", l2r_col, "'. Available: ",
         paste(grep("l2r", names(calls), value = TRUE), collapse = ", "),
         call. = FALSE)
  if (is.null(group_col))
    group_col <- if ("cov_call" %in% names(calls)) "cov_call" else "is_dup"

  d <- data.frame(l2r = calls[[l2r_col]], grp = calls[[group_col]],
                  stringsAsFactors = FALSE)
  d <- d[is.finite(d$l2r), , drop = FALSE]
  ## Uncallable samples are a real category, not missing data: a sample the
  ## assay could not resolve belongs in neither the numerator nor the
  ## denominator, and hiding it here would misrepresent how much of the panel
  ## the call actually covers.
  d$grp <- ifelse(is.na(d$grp), "not_callable", as.character(d$grp))
  lv <- c("no_dup", "FALSE", "not_callable", "TRUE", "dup")
  d$grp <- factor(d$grp, levels = c(intersect(lv, unique(d$grp)),
                                    setdiff(unique(d$grp), lv)))
  n <- table(d$grp)
  levels(d$grp) <- paste0(levels(d$grp), "\n(n = ", n[levels(d$grp)], ")")
  is_pos <- grepl("^(dup|TRUE)", levels(d$grp))[as.integer(d$grp)]

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$grp, y = .data$l2r)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_hline(yintercept = dup_l2r, linetype = "dashed",
                        colour = "grey40") +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.55,
                          fill = "grey92", colour = "grey30")
  if (isTRUE(jitter) && any(is_pos))
    p <- p + ggplot2::geom_jitter(data = d[is_pos, , drop = FALSE],
                                  width = 0.15, height = 0, size = 0.9,
                                  alpha = 0.6, colour = "firebrick")
  if ("threshold" %in% names(calls)) {
    th <- stats::median(calls$threshold, na.rm = TRUE)
    if (is.finite(th))
      p <- p + ggplot2::geom_hline(yintercept = th, linetype = "dotted",
                                   colour = "firebrick")
  }
  p + ggplot2::labs(
        x = NULL, y = expression(log[2]~"ratio"),
        title = title %||% "Log2 ratio by call",
        subtitle = paste0("solid 0 = one copy   dashed = expected duplication",
                          if ("threshold" %in% names(calls))
                            "   dotted = threshold" else "")) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
}

#' Plot per-probe power at a locus
#'
#' `dup_sep` per probe with the callability bar drawn in, ordered as
#' [probe_summary()] returns it. Use it to decide which probes to pool: a probe
#' well below the bar contributes noise to a pooled score, and one with high
#' dispersion dominates it.
#'
#' @param profile A tibble from `MicrohapCNV$profile_probes()`.
#' @param min_sep The callability bar, drawn as a dashed line.
#' @param title Plot title.
#' @return A `ggplot` object.
#' @examples
#' \dontrun{
#' plot_probe_power(cnv$profile_probes("geneA"))
#' }
#' @export
plot_probe_power <- function(profile, min_sep = 4, title = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("plot_probe_power() needs the 'ggplot2' package.", call. = FALSE)
  d <- profile
  d$probe <- factor(d$probe, levels = rev(d$probe))
  ggplot2::ggplot(d, ggplot2::aes(x = .data$probe, y = .data$dup_sep,
                                  fill = .data$dispersion_vs_panel)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_hline(yintercept = min_sep, linetype = "dashed",
                        colour = "firebrick") +
    ggplot2::scale_fill_viridis_c(name = "dispersion\nvs panel", option = "magma",
                                  direction = -1, trans = "log10") +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = expression(dup_sep~"(null SDs between 1 and 2 copies)"),
                  title = title %||% "Per-probe power",
                  subtitle = "dashed = callability bar") +
    ggplot2::theme_minimal(base_size = 11)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
