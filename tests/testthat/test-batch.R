test_that("infer_batches recovers planted clusters", {
  set.seed(2)
  n <- 300; p <- 60
  truth <- rep(c("A", "B", "C"), each = 100)
  # A real batch effect is a small offset on *every* target, differing by
  # batch -- not a large shift on a few. That distinction matters here: the
  # clustering deliberately runs on the least-dispersed probes, so a batch
  # effect concentrated in the noisiest targets is one it is designed to ignore.
  off <- sapply(unique(truth), function(b) stats::rnorm(p, sd = 0.25))
  R <- matrix(stats::rnorm(n * p, sd = 0.15), n, p) + t(off[, truth])
  dimnames(R) <- list(sprintf("s%03d", seq_len(n)), sprintf("t%02d", seq_len(p)))
  g <- infer_batches(R, colnames(R), n_pc = 10, min_n = 30, k_max = 6,
                     stable_frac = 1)
  expect_length(g, n)
  ## Purity, not agreement. The scan takes the largest k that clears the size
  ## floor, so it splits three real batches into more clusters than there are --
  ## deliberately, because over-splitting still centres correctly while
  ## merging two batches into one cluster does not. What must hold is that no
  ## cluster mixes batches.
  purity <- mean(vapply(split(truth, g), function(x) max(table(x)) / length(x),
                        numeric(1)))
  expect_gt(purity, 0.95)
  ## and given the true k it recovers the partition outright
  g3 <- infer_batches(R, colnames(R), n_pc = 10, min_n = 80, k_max = 3,
                      stable_frac = 1)
  expect_gt(adj_rand(g3, truth), 0.9)
})

test_that("infer_batches clusters on the least-dispersed probes by default", {
  # stable_frac is not a detail: a handful of very noisy probes dominate the
  # principal components without carrying batch information
  set.seed(9)
  n <- 300; p <- 60
  truth <- rep(c("A", "B", "C"), each = 100)
  off <- sapply(unique(truth), function(b) stats::rnorm(p, sd = 0.25))
  R <- matrix(stats::rnorm(n * p, sd = 0.1), n, p) + t(off[, truth])
  R[, 1:5] <- R[, 1:5] + stats::rnorm(n * 5, sd = 3)      # junk probes
  dimnames(R) <- list(sprintf("s%03d", seq_len(n)), sprintf("t%02d", seq_len(p)))
  with_screen <- adj_rand(infer_batches(R, colnames(R), n_pc = 10, min_n = 30,
                                        k_max = 6, stable_frac = 0.25), truth)
  without     <- adj_rand(infer_batches(R, colnames(R), n_pc = 10, min_n = 30,
                                        k_max = 6, stable_frac = 1), truth)
  expect_gt(with_screen, without)
})

test_that("infer_batches returns one cluster when there is no structure", {
  set.seed(3)
  R <- matrix(stats::rnorm(200 * 40, sd = 0.15), 200, 40,
              dimnames = list(sprintf("s%03d", 1:200), sprintf("t%02d", 1:40)))
  g <- infer_batches(R, colnames(R), n_pc = 5, min_n = 150, k_max = 4)
  expect_equal(length(unique(g)), 1L)
})

test_that("infer_batches handles fewer samples than k_max", {
  # regression: a 52-sample run with the amplicon k_max of 60 errored in kmeans()
  set.seed(6)
  R <- matrix(stats::rnorm(52 * 30, sd = 0.15), 52, 30,
              dimnames = list(sprintf("s%02d", 1:52), sprintf("t%02d", 1:30)))
  g <- infer_batches(R, colnames(R), n_pc = 5, min_n = 30, k_max = 60)
  expect_equal(length(unique(g)), 1L)
  expect_named(g, rownames(R))
})

test_that("infer_batches scans the whole range rather than stopping early", {
  # regression: an early break capped k at 2 because minimum cluster size is
  # not monotone in k, leaving batch effectively uncorrected
  set.seed(4)
  n <- 400; p <- 40
  R <- matrix(stats::rnorm(n * p, sd = 0.1), n, p,
              dimnames = list(sprintf("s%03d", seq_len(n)), sprintf("t%02d", seq_len(p))))
  truth <- rep(letters[1:5], each = 80)
  off <- sapply(letters[1:5], function(b) stats::rnorm(p, sd = 0.4))
  R <- R + t(off[, truth])
  g <- infer_batches(R, colnames(R), n_pc = 10, min_n = 40, k_max = 8,
                     stable_frac = 1)
  expect_gte(length(unique(g)), 4L)
})

test_that("infer_batches is reproducible for a given seed", {
  set.seed(5)
  R <- matrix(stats::rnorm(200 * 30), 200, 30,
              dimnames = list(sprintf("s%03d", 1:200), sprintf("t%02d", 1:30)))
  expect_equal(infer_batches(R, colnames(R), n_pc = 5, min_n = 40, k_max = 5, seed = 7),
               infer_batches(R, colnames(R), n_pc = 5, min_n = 40, k_max = 5, seed = 7))
})

test_that("adj_rand is 1 for identical partitions and near 0 for unrelated ones", {
  a <- rep(1:4, each = 25)
  expect_equal(adj_rand(a, a), 1)
  set.seed(6)
  expect_lt(abs(adj_rand(a, sample(a))), 0.1)
})

test_that("check_inferred_batches flags a cluster that is mostly positive", {
  groups <- stats::setNames(rep(c("C1", "C2"), each = 50), sprintf("s%03d", 1:100))
  calls <- tibble::tibble(
    specimen_name = names(groups),
    is_dup = c(rep(TRUE, 40), rep(FALSE, 10), rep(FALSE, 50)),
    callable = TRUE)
  out <- check_inferred_batches(groups, calls, max_prev = 0.20)
  expect_true(out$FLAG[out$cluster == "C1"])
  expect_false(out$FLAG[out$cluster == "C2"])
})
