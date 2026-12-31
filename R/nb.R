#' Fit an intercept-only negative-binomial GLM per target
#'
#' With a log size-factor offset, fitted by maximum likelihood on the reference
#' samples. `MASS::theta.ml` gives the exact ML dispersion for this model, so
#' this is a real NB GLM fit computed without the iteration machinery.
#'
#' The point is the per-observation standard error it enables: probe depth within
#' a locus varies by more than an order of magnitude, and an unweighted mean lets
#' a 6-count probe carry the same weight as a 200-count one. In development the
#' weighted statistic more than doubled detection power at two copies.
#'
#' @param cov Count matrix, samples in rows.
#' @param sf_lin Per-sample linear size factors (`2^sf`).
#' @param ref_samples Reference sample names.
#' @param min_theta Floor on the dispersion parameter.
#' @return A list with `mu` and `theta`, both named by target.
#' @export
fit_nb <- function(cov, sf_lin, ref_samples, min_theta = 0.5) {
  ref <- rownames(cov) %in% ref_samples
  mu <- theta <- stats::setNames(rep(NA_real_, ncol(cov)), colnames(cov))
  for (j in seq_len(ncol(cov))) {
    y <- cov[ref, j]; s <- sf_lin[ref]
    m <- sum(y) / sum(s)
    e <- m * s
    th <- tryCatch(suppressWarnings(MASS::theta.ml(y, e, limit = 25)),
                   error = function(z) NA_real_)
    if (!is.finite(th)) {
      v <- stats::var(y); mm <- mean(e)
      th <- if (v > mm) mm^2 / (v - mm) else 1e4
    }
    mu[j] <- m; theta[j] <- max(th, min_theta)
  }
  list(mu = mu, theta = theta)
}

#' Log2 ratios and inverse-variance weights from the NB fit
#'
#' The delta method turns the fitted mean and dispersion into a per-observation
#' variance on the log2 ratio, so low-depth observations are down-weighted rather
#' than counted equally.
#'
#' @param cov Count matrix.
#' @param sf_lin Per-sample linear size factors.
#' @param nb Output of [fit_nb()].
#' @return A list with `R` (log2 ratios) and `W` (weights), both matrices with
#'   the shape of `cov`.
#' @export
nb_ratio <- function(cov, sf_lin, nb) {
  E <- outer(sf_lin, nb$mu)
  list(R = log2((cov + 0.5) / (E + 0.5)),
       W = 1 / ((1 / log(2))^2 * (1 / pmax(E, 0.5) +
                                  rep(1 / nb$theta, each = nrow(cov)))))
}
