#' Area under the ROC curve
#'
#' Rank-based, so it is threshold-free. At low prevalence this is a far more
#' informative comparison than a correlation across all samples, which is
#' dominated by the undoubled majority where every method is measuring noise.
#'
#' @param pos,neg Numeric vectors of scores for positives and negatives.
#' @return A numeric scalar.
#' @export
auc <- function(pos, neg) {
  r <- rank(c(pos, neg)); n1 <- length(pos)
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * length(neg))
}

#' In-silico spike-in
#'
#' Poisson-resamples a locus's counts at `cn` copies in a sample of reference
#' samples. Pushing the result back through the identical pipeline measures
#' sensitivity, the attenuation of the recovered ratio, and a matched
#' false-positive operating point, without needing any external truth.
#'
#' @param cov_mat Count matrix.
#' @param probes Probes belonging to the locus.
#' @param ref_samples Reference sample names.
#' @param cn Copy number to simulate.
#' @param n_spike Number of samples to spike.
#' @param seed Random seed.
#' @return A list with the modified count matrix and the spiked sample names.
#'   The caller re-runs normalisation with the spiked samples excluded from the
#'   reference set.
#' @export
spike_in <- function(cov_mat, probes, ref_samples, cn = 2, n_spike = 250,
                     seed = 1) {
  set.seed(seed)
  spiked <- sample(ref_samples, min(n_spike, length(ref_samples)))
  cov2 <- cov_mat
  sub  <- cov2[spiked, probes, drop = FALSE]
  cov2[spiked, probes] <- matrix(
    stats::rpois(length(sub), lambda = as.numeric(sub) * cn),
    nrow = nrow(sub), dimnames = dimnames(sub))
  list(cov = cov2, spiked = spiked, ref = setdiff(ref_samples, spiked))
}
