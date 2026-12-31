#' Median-of-ratios size factors, in log2 space
#'
#' Removes per-sample depth so that targets are comparable across samples. A
#' log-space, median-based analogue of the DESeq2 median-of-ratios estimator,
#' and more robust to composition than dividing by a sample's total or median
#' count.
#'
#' @param cov_mat Numeric matrix of counts, samples in rows, targets in columns.
#' @param sf_targets Character vector of target names used to estimate the size
#'   factors. Must exclude every locus under test and every other
#'   copy-number-variable locus; see `vignette("getting-started")`.
#' @param ref_samples Character vector of sample names forming the reference set.
#' @param pseudo Pseudocount added before taking logs.
#'
#' @return A list with `C`, the size-factor-corrected log2 matrix, and `sf`, the
#'   per-sample log2 size factor.
#' @export
size_factor_normalize <- function(cov_mat, sf_targets, ref_samples, pseudo = 0.5) {
  L <- log2(cov_mat + pseudo)
  tgt_ref <- matrixStats::colMedians(L[ref_samples, sf_targets, drop = FALSE])
  ratios  <- sweep(L[, sf_targets, drop = FALSE], 2, tgt_ref, "-")
  sf      <- matrixStats::rowMedians(ratios)
  list(C = L - sf, sf = sf)
}

#' Centre each target on the reference samples
#'
#' Subtracts the per-target reference median, giving a log2 ratio relative to one
#' copy.
#'
#' @param C Size-factor-corrected log2 matrix.
#' @param ref_samples Reference sample names.
#' @return A list with `R` (log2 ratios), `mu` (per-target centre) and `mad`
#'   (per-target robust scale; `NA` for targets with no spread).
#' @export
center_on_reference <- function(C, ref_samples) {
  mu  <- matrixStats::colMedians(C[ref_samples, , drop = FALSE])
  sdv <- matrixStats::colMads(C[ref_samples, , drop = FALSE])
  sdv[!is.finite(sdv) | sdv < 1e-6] <- NA_real_
  list(R = sweep(C, 2, mu, "-"), mu = mu, mad = sdv)
}

#' Centre each target within its sequencing batch
#'
#' Library preparation introduces probe-specific amplification bias that differs
#' *between* batches, so the bias is a target x batch interaction rather than a
#' per-sample scalar. Global per-target centering removes only the average bias
#' and leaves each batch's own deviation intact; on the panels this package was
#' developed against that residual is 0.574 log2, more than half a duplication.
#'
#' Batches with fewer than `min_n` reference samples fall back to the global
#' median.
#'
#' @param C Size-factor-corrected log2 matrix.
#' @param ref_samples Reference sample names.
#' @param batch Named character vector of batch labels, names matching
#'   `rownames(C)`.
#' @param min_n Reference samples a batch needs to centre on itself.
#' @return The centred matrix.
#' @export
center_within_batch <- function(C, ref_samples, batch, min_n = 50) {
  b <- batch[rownames(C)]
  glob <- matrixStats::colMedians(C[rownames(C) %in% ref_samples, , drop = FALSE])
  out <- C
  for (bb in unique(b)) {
    idx  <- which(b == bb)
    ridx <- idx[rownames(C)[idx] %in% ref_samples]
    mu <- if (length(ridx) >= min_n)
      matrixStats::colMedians(C[ridx, , drop = FALSE]) else glob
    bad <- !is.finite(mu); mu[bad] <- glob[bad]
    out[idx, ] <- sweep(C[idx, , drop = FALSE], 2, mu, "-")
  }
  out
}

#' Centre targets, dispatching on the centering mode
#'
#' @param C Size-factor-corrected log2 matrix.
#' @param ref_samples Reference sample names.
#' @param mode One of `"batch"` (use `batch`), `"global"` (ignore batch).
#' @param batch Named vector of batch labels; required when `mode = "batch"`.
#' @param min_n Passed to [center_within_batch()].
#' @return The centred matrix.
#' @export
center_targets <- function(C, ref_samples, mode = c("batch", "global"),
                           batch = NULL, min_n = 50) {
  mode <- match.arg(mode)
  if (mode == "global" || is.null(batch)) return(center_on_reference(C, ref_samples)$R)
  center_within_batch(C, ref_samples, batch, min_n)
}

#' Remove latent sample factors
#'
#' Residual sample-level structure from capture efficiency and depth is removed
#' by singular value decomposition. Loadings are fitted on `fit_targets` only, so
#' a focal amplification cannot define a component that is then subtracted from
#' itself; the resulting basis is then removed from every target.
#'
#' @param R Matrix of log2 ratios.
#' @param k Number of components to remove. 0 disables.
#' @param fit_targets Targets used to fit the loadings; never include a locus
#'   under test.
#' @return `R` with the first `k` sample-space components removed.
#' @export
svd_denoise <- function(R, k, fit_targets) {
  if (k <= 0) return(R)
  X <- R[, fit_targets, drop = FALSE]
  X[!is.finite(X)] <- 0
  s <- svd(X, nu = k, nv = 0)
  U <- s$u[, seq_len(k), drop = FALSE]
  R0 <- R; R0[!is.finite(R0)] <- 0
  out <- R - U %*% crossprod(U, R0)
  ## Kept for [svd_confounding()], which needs the basis that was actually
  ## removed. Recomputing it from the returned matrix finds nothing -- these
  ## components are exactly what has been subtracted from it.
  rownames(U) <- rownames(R)
  attr(out, "svd_u") <- U
  out
}

#' Regress out probe GC content and insert length
#'
#' Fits `log2ratio ~ ns(GC, 3) + ns(length, 3)` per sample on the normalisation
#' targets and residualises every target. The design matrix is shared across
#' samples, so one solve gives all coefficients.
#'
#' In development this removed a systematic centering offset but did not improve
#' ranking, so it is off by default; keep it for unbiased effect sizes.
#'
#' @param R Matrix of log2 ratios.
#' @param panel Panel annotation with `target_name`, `insert_gc`, `insert_len`.
#' @param norm_targets Targets used to fit.
#' @return `R` with GC and length effects removed.
#' @export
gc_correct <- function(R, panel, norm_targets) {
  if (!requireNamespace("splines", quietly = TRUE))
    stop("gc_correct() needs the 'splines' package.", call. = FALSE)
  ann <- panel[match(colnames(R), panel$target_name), ]
  ok  <- !is.na(ann$insert_gc) & !is.na(ann$insert_len)
  X   <- cbind(1, splines::ns(ann$insert_gc[ok], 3), splines::ns(ann$insert_len[ok], 3))
  rownames(X) <- colnames(R)[ok]
  Xn  <- X[rownames(X) %in% norm_targets, , drop = FALSE]
  Yn  <- t(R[, rownames(Xn), drop = FALSE])
  B   <- qr.solve(crossprod(Xn), crossprod(Xn, Yn))
  Rc  <- R
  Rc[, rownames(X)] <- R[, rownames(X), drop = FALSE] - t(X %*% B)
  Rc
}
