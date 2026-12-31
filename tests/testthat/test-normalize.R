make_mat <- function(n = 60, p = 40, seed = 1) {
  set.seed(seed)
  m <- matrix(stats::rnbinom(n * p, mu = 300, size = 8), n, p)
  dimnames(m) <- list(sprintf("s%02d", seq_len(n)), sprintf("t%02d", seq_len(p)))
  m
}

test_that("size factors absorb a per-sample depth multiplier", {
  m <- make_mat()
  mult <- rep(c(1, 4), length.out = nrow(m))
  m2 <- round(m * mult)
  sf <- size_factor_normalize(m2, colnames(m2), rownames(m2))
  # the log2 size factor should track the multiplier, up to a common offset
  d <- sf$sf - log2(mult)
  expect_lt(stats::sd(d), 0.1)
})

test_that("centering on the reference puts the reference median at zero", {
  m <- make_mat()
  sf <- size_factor_normalize(m, colnames(m), rownames(m))
  R <- center_on_reference(sf$C, rownames(m))$R
  expect_lt(max(abs(matrixStats::colMedians(R))), 1e-8)
})

test_that("within-batch centering removes a target x batch interaction", {
  m <- make_mat(n = 200, p = 40)
  batch <- stats::setNames(rep(c("B1", "B2"), each = 100), rownames(m))
  # B2 over-amplifies the first ten targets by 2x: a target x batch effect,
  # which a per-sample size factor cannot touch
  m[batch == "B2", 1:10] <- round(m[batch == "B2", 1:10] * 2)
  sf <- size_factor_normalize(m, colnames(m), rownames(m))
  C  <- sf$C
  before <- interaction_size(center_on_reference(C, rownames(m))$R,
                             rownames(m), batch)$interaction_sd
  after  <- interaction_size(center_within_batch(C, rownames(m), batch, min_n = 20),
                             rownames(m), batch)$interaction_sd
  expect_lt(after, before / 2)
})

test_that("center_targets dispatches on mode and tolerates a missing batch", {
  m <- make_mat()
  sf <- size_factor_normalize(m, colnames(m), rownames(m))
  g <- center_targets(sf$C, rownames(m), mode = "global")
  expect_equal(dim(g), dim(sf$C))
  # asking for batch centering without batches falls back rather than failing
  expect_equal(center_targets(sf$C, rownames(m), mode = "batch", batch = NULL), g)
})

test_that("svd_denoise removes a shared latent factor and keeps dimensions", {
  m <- make_mat(n = 120, p = 60)
  sf <- size_factor_normalize(m, colnames(m), rownames(m))
  R  <- center_on_reference(sf$C, rownames(m))$R
  load <- stats::rnorm(ncol(R), sd = 0.5)
  score <- stats::rnorm(nrow(R))
  R2 <- R + outer(score, load)
  D <- svd_denoise(R2, 3, colnames(R2))
  expect_equal(dim(D), dim(R2))
  # the injected factor should be largely gone
  expect_lt(stats::sd(D - R), stats::sd(R2 - R))
})

test_that("the NB fit gives higher weight to less dispersed targets", {
  m <- make_mat(n = 200, p = 20)
  m[, 1] <- stats::rnbinom(nrow(m), mu = 300, size = 0.5)   # very overdispersed
  sf <- size_factor_normalize(m, colnames(m), rownames(m))
  nb <- fit_nb(m, 2^sf$sf, rownames(m))
  w  <- nb_ratio(m, 2^sf$sf, nb)$W
  expect_lt(stats::median(w[, 1]), stats::median(w[, -1]))
})
