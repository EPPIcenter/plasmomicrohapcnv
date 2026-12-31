sim_del <- function(n = 900, p = 50, seed = 1) {
  set.seed(seed)
  sf <- stats::rlnorm(n, 0, 0.3)
  # a strong probe, a marginal one, a hopeless one, then the background
  eff <- c(900, 250, 20, stats::runif(p - 3, 300, 1200))
  m <- vapply(seq_len(p), function(j)
    stats::rnbinom(n, mu = sf * eff[j], size = 30), numeric(n))
  dimnames(m) <- list(sprintf("s%03d", seq_len(n)), sprintf("t%02d", seq_len(p)))
  m
}

test_that("deletion_calibration finds that efficiency governs the error rate", {
  m <- sim_del()
  cal <- deletion_calibration(m, colnames(m))
  b <- cal$by_efficiency
  expect_true(nrow(b) >= 2)
  # the weakest bin must be the worst
  expect_equal(which.max(b$fpr), 1L)
})

test_that("call_deletion refuses a probe below the efficiency floor", {
  m <- sim_del()
  expect_warning(call_deletion(m, "t03", colnames(m)[-3]), "unassessable")
  d <- suppressWarnings(call_deletion(m, "t03", colnames(m)[-3]))
  expect_equal(sum(d$callable), 0L)
  expect_equal(sum(d$is_deleted), 0L)
})

test_that("call_deletion finds a planted deletion and reports few expected FPs", {
  m <- sim_del()
  set.seed(31)
  del <- sample(rownames(m), 40)
  m[del, "t01"] <- 0L
  d <- call_deletion(m, "t01", colnames(m)[-1])
  f <- attr(d, "fpr")
  expect_gt(length(intersect(d$specimen_name[d$is_deleted], del)) / length(del), 0.9)
  expect_gt(f$excess_over_fp, 20)
})

test_that("a locus with nothing deleted shows no excess over the expected FPs", {
  m <- sim_del(seed = 4)
  f <- attr(call_deletion(m, "t01", colnames(m)[-1]), "fpr")
  expect_lt(f$excess_over_fp, 5)
})

test_that("the joint rate accounts for correlated dropout, not independence", {
  m <- sim_del()
  # make two probes fail together in the same samples
  set.seed(37)
  co <- sample(rownames(m), 30)
  m[co, c("t01", "t02")] <- 0L
  # a loose gate on purpose: this panel has only 50 targets, so zeroing two of
  # them is 4% dropout and the default gate would discard the very samples the
  # co-dropout factor is measured from. On a real panel a locus is a far smaller
  # share of the whole.
  cal <- deletion_calibration(m, colnames(m), max_sample_dropout = 0.10,
                              panel =
                              cnv_panel(data.frame(
                                target_name = colnames(m),
                                # pair adjacent probes into loci, so t01 and
                                # t02 -- the pair made to fail together -- share one
                                gene_id = rep(sprintf("g%02d", seq_len(ncol(m) / 2)),
                                              each = 2),
                                chrom = "c1",
                                start = seq_len(ncol(m)) * 100L,
                                end = seq_len(ncol(m)) * 100L + 50L)))
  expect_gt(cal$co_dropout, 1)
})

test_that("a joint rate below the calibration set's resolution is flagged", {
  m <- sim_del()
  d <- call_deletion(m, c("t01", "t04", "t05"), setdiff(colnames(m), c("t01","t04","t05")))
  f <- attr(d, "fpr")
  expect_equal(f$resolution_limit, 1 / f$n_callable, tolerance = 0.05)
  if (f$joint_fpr < f$resolution_limit) expect_true(f$extrapolated)
})

test_that("only usable probes are required to be zero", {
  m <- sim_del()
  set.seed(31)
  del <- sample(rownames(m), 30)
  m[del, "t01"] <- 0L                      # strong probe deleted
  # t03 is hopeless and is zero at random; it must not veto the call
  d <- call_deletion(m, c("t01", "t03"), setdiff(colnames(m), c("t01", "t03")))
  expect_equal(attr(d, "fpr")$n_usable_probes, 1L)
  expect_gt(length(intersect(d$specimen_name[d$is_deleted], del)) / length(del), 0.85)
})

test_that("the expected-count curve falls with expected count", {
  m <- sim_del()
  cal <- deletion_calibration(m, colnames(m))
  b <- cal$by_expected
  expect_true(all(c("lower", "n_obs", "fpr", "fpr_upper") %in% names(b)))
  expect_true(nrow(b) >= 3)
  expect_false(any(is.na(b$fpr_upper)))
  # the bound never rises with depth, and the weakest bin is the worst
  expect_equal(b$fpr_upper, cummin(b$fpr_upper))
  expect_equal(which.max(b$fpr_upper), 1L)
  expect_true(all(b$n_obs[-nrow(b)] >= 500))
})

test_that("chronic targets are named and kept out of the expected-count curve", {
  m <- sim_del()
  set.seed(5)
  # a target that fails for its own reasons, at full depth
  m[sample(rownames(m), 300), "t10"] <- 0L
  cal <- deletion_calibration(m, colnames(m))
  expect_true("t10" %in% cal$chronic)
  expect_false("t01" %in% cal$chronic)
})

test_that("the joint rule is the default and says so", {
  m <- sim_del()
  set.seed(31); del <- sample(rownames(m), 40); m[del, "t01"] <- 0L
  d <- call_deletion(m, "t01", colnames(m)[-1])
  expect_identical(attr(d, "fpr")$rule, "joint")
  expect_identical(attr(call_deletion(m, "t01", colnames(m)[-1],
                                     rule = "efficiency"), "fpr")$rule, "efficiency")
  # supplying min_efficiency selects the efficiency rule
  expect_identical(attr(suppressWarnings(call_deletion(m, "t01", colnames(m)[-1],
                        min_efficiency = 200)), "fpr")$rule, "efficiency")
})

test_that("the joint rule calls a weak probe its own depth can carry", {
  # t02 (efficiency 250) is below the efficiency rule's derived floor on this
  # panel, but its expected count is high enough for the curve to speak for it.
  m <- sim_del()
  set.seed(19); del <- sample(rownames(m), 40)
  m[del, c("t01", "t02")] <- 0L
  j <- call_deletion(m, c("t01", "t02"), colnames(m)[-(1:2)])
  expect_gt(length(intersect(j$specimen_name[j$is_deleted], del)) / length(del), 0.8)
  expect_length(setdiff(j$specimen_name[j$is_deleted], del), 0L)
})

test_that("a lone probe failing more than it can explain is charged, not called", {
  # One probe, zero in 25% of samples with no partner to confirm it: that is
  # indistinguishable from a quarter of the cohort carrying the deletion, so it
  # must not be called silently.
  m <- sim_del()
  set.seed(23)
  m[sample(rownames(m), 225), "t01"] <- 0L
  expect_warning(call_deletion(m, "t01", colnames(m)[-1]), "no .*partner probe")
  d <- suppressWarnings(call_deletion(m, "t01", colnames(m)[-1]))
  expect_equal(sum(d$is_deleted), 0L)
  expect_equal(attr(d, "fpr")$probes_unconfirmed, 1L)
  # taken at face value when the user says the event really is that common
  d2 <- call_deletion(m, "t01", colnames(m)[-1], max_unconfirmed_zero = 0.5)
  expect_gt(sum(d2$is_deleted), 150L)
})

test_that("a partner tells a failing probe from a deleted one", {
  # the same 25% of zeros, now with a partner that is NOT zero in them: the
  # concordance is nil, so the probe is charged rather than believed
  m <- sim_del()
  set.seed(23); bad <- sample(rownames(m), 225)
  m[bad, "t01"] <- 0L
  d <- suppressWarnings(call_deletion(m, c("t01", "t04"), colnames(m)[-c(1, 4)]))
  pt <- attr(d, "probes")
  expect_equal(pt$concordance[pt$probe == "t01"], 0, tolerance = 0.05)
  expect_gt(pt$own_rate[pt$probe == "t01"], 0.2)
  expect_equal(sum(d$is_deleted), 0L)
})
