## A small synthetic cohort with a planted duplication at a known prevalence.
##
## The bundled fixture cannot exercise the prevalence machinery: its dup_sep is
## about 2.9, below the callability bar, so a contaminated null is
## indistinguishable from its ordinary state. This builds a panel with enough
## power to have something to lose (dup_sep ~6, as on the real panels), small
## enough to fit a test suite.
##
## Everything is seeded: the calls asserted below depend on the draw.
planted_cohort <- function(prevalence, n_samp = 400L, n_norm = 80L,
                           n_test = 4L, n_batch = 4L, seed = 42) {
  set.seed(seed)
  tgt   <- c(sprintf("nt%03d", seq_len(n_norm)), sprintf("tt%02d", seq_len(n_test)))
  samp  <- sprintf("S%04d", seq_len(n_samp))
  batch <- stats::setNames(paste0("B", sample(n_batch, n_samp, TRUE)), samp)
  test  <- sprintf("tt%02d", seq_len(n_test))

  mu    <- exp(stats::rnorm(length(tgt), log(500), 0.4))
  theta <- exp(stats::rnorm(length(tgt), log(25), 0.4))
  sf    <- exp(stats::rnorm(n_samp, 0, 0.5))
  boff  <- matrix(stats::rnorm(n_batch * length(tgt), 0, 0.12), n_batch,
                  length(tgt), dimnames = list(paste0("B", seq_len(n_batch)), tgt))

  n_pl    <- round(prevalence * n_samp)
  planted <- if (n_pl) sample(samp, n_pl) else character(0)

  cov <- matrix(0L, n_samp, length(tgt), dimnames = list(samp, tgt))
  for (j in seq_along(tgt)) {
    lam <- sf * mu[j] * 2^boff[batch, j]
    if (tgt[j] %in% test) lam <- lam * ifelse(samp %in% planted, 2, 1)
    cov[, j] <- stats::rnbinom(n_samp, size = theta[j], mu = lam)
  }

  panel <- data.frame(
    target_name = tgt,
    gene_id   = ifelse(tgt %in% test, "GOI", paste0("bg_", tgt)),
    chrom = "chr1", start = seq_along(tgt) * 1000L,
    end = seq_along(tgt) * 1000L + 200L,
    qc_soft = FALSE, qc_reason = NA_character_)

  list(cov = cov, panel = panel, batch = batch, test = test,
       planted = planted, negatives = setdiff(samp, planted))
}

planted_cnv <- function(x, ref_neg = NULL, ...) {
  microhap_cnv(x$cov, x$panel, batch = x$batch, exclude_loci = "GOI",
               ref_neg = ref_neg, n_svd = 4,
               min_targets_per_sample = 40, min_counts_per_sample = 500, ...)
}

## Carriers concentrated in one batch. The cohort rate stays low while `hot_p`
## of batch B1 carries the event -- the configuration where per-batch centering
## subtracts the signal from the samples that have it, and where the
## cohort-level guard stays silent because the cohort rate never rises.
clustered_cohort <- function(hot_p, bg_p = 0.05, n_batch = 4L, per_batch = 100L,
                             n_norm = 80L, n_test = 4L, seed = 42) {
  set.seed(seed)
  tgt <- c(sprintf("nt%03d", seq_len(n_norm)), sprintf("tt%02d", seq_len(n_test)))
  n_samp <- n_batch * per_batch
  samp  <- sprintf("S%04d", seq_len(n_samp))
  batch <- stats::setNames(rep(paste0("B", seq_len(n_batch)), each = per_batch), samp)
  test  <- sprintf("tt%02d", seq_len(n_test))

  mu    <- exp(stats::rnorm(length(tgt), log(500), 0.4))
  theta <- exp(stats::rnorm(length(tgt), log(25), 0.4))
  sf    <- exp(stats::rnorm(n_samp, 0, 0.5))
  boff  <- matrix(stats::rnorm(n_batch * length(tgt), 0, 0.12), n_batch,
                  length(tgt), dimnames = list(paste0("B", seq_len(n_batch)), tgt))

  carriers <- unlist(lapply(paste0("B", seq_len(n_batch)), function(b) {
    s <- names(batch)[batch == b]
    p <- if (b == "B1") hot_p else bg_p
    if (p <= 0) character(0) else sample(s, round(p * length(s)))
  }), use.names = FALSE)

  cov <- matrix(0L, n_samp, length(tgt), dimnames = list(samp, tgt))
  cn  <- ifelse(samp %in% carriers, 2, 1)
  for (j in seq_along(tgt)) {
    lam <- sf * mu[j] * 2^boff[batch, j]
    if (tgt[j] %in% test) lam <- lam * cn
    cov[, j] <- stats::rnbinom(n_samp, size = theta[j], mu = lam)
  }
  panel <- data.frame(
    target_name = tgt, gene_id = ifelse(tgt %in% test, "GOI", paste0("bg_", tgt)),
    chrom = "chr1", start = seq_along(tgt) * 1000L,
    end = seq_along(tgt) * 1000L + 200L, qc_soft = FALSE, qc_reason = NA_character_)

  list(cov = cov, panel = panel, batch = batch, test = test,
       planted = carriers, negatives = setdiff(samp, carriers),
       hot = names(batch)[batch == "B1"], cohort_rate = length(carriers) / n_samp)
}
