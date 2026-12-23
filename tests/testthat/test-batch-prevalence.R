test_that("batch_prevalence recovers a per-batch rate and flags the hot batch", {
  x <- clustered_cohort(hot_p = 0.60)
  expect_lt(x$cohort_rate, 0.25)          # the cohort-level guard stays silent
  r <- suppressWarnings(planted_cnv(x)$call("GOI"))
  bp <- batch_prevalence(r)
  b1 <- bp[bp$batch == "B1", ]
  expect_equal(b1$est_prev, 0.60, tolerance = 0.05)
  expect_true(b1$FLAG_mixed)
  # and no false flag on the background batches
  expect_false(any(bp$FLAG[bp$batch != "B1"]))
})

test_that("batch_prevalence is silent when prevalence is uniform and low", {
  x <- clustered_cohort(hot_p = 0.05, bg_p = 0.05)
  r <- suppressWarnings(planted_cnv(x)$call("GOI"))
  expect_false(any(batch_prevalence(r)$FLAG))
})

test_that("an all-carrier batch is measured but NOT flagged", {
  # A documented limitation, not an oversight. The level shift is real and shows
  # in low_offset, but on real panels probe-by-batch amplification bias is
  # several times one copy, so no threshold on that statistic separates the two.
  # See ?batch_prevalence. This test pins the limitation so it cannot regress
  # into a flag by accident.
  x <- clustered_cohort(hot_p = 1.00)
  bp <- suppressWarnings(planted_cnv(x)$batch_prevalence("GOI"))
  b1 <- bp[bp$batch == "B1", ]
  expect_false(b1$bimodal)          # one clean component
  expect_gt(abs(b1$low_offset), 0.45)   # the shift is visible
  expect_false(b1$FLAG)                 # and deliberately not acted on
  expect_false("FLAG_shifted" %in% names(bp))
})

test_that("low_offset is NA without a pre-centering score, and flags nothing", {
  x <- clustered_cohort(hot_p = 1.00)
  r <- suppressWarnings(planted_cnv(x)$call("GOI"))
  bp <- batch_prevalence(r)                       # no raw_l2r
  expect_true(all(is.na(bp$low_offset)))
  expect_false(any(bp$FLAG))
})

test_that("call() warns about a batch that biases its own centre", {
  x <- clustered_cohort(hot_p = 0.60)
  expect_warning(planted_cnv(x)$call("GOI"), "biases their own centre")
})

test_that("call() does not warn when carriers are spread across batches", {
  x <- clustered_cohort(hot_p = 0.05, bg_p = 0.05)
  w <- character(0)
  withCallingHandlers(planted_cnv(x)$call("GOI"),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") })
  expect_false(any(grepl("biases their own centre", w)))
})

test_that("the batch method carries the svd and centering diagnostics", {
  x <- clustered_cohort(hot_p = 0.05)
  bp <- suppressWarnings(planted_cnv(x)$batch_prevalence("GOI"))
  expect_s3_class(attr(bp, "svd"), "tbl_df")
  expect_s3_class(attr(bp, "centering"), "tbl_df")
  expect_true(all(c("captured", "FLAG") %in% names(attr(bp, "svd"))))
})

test_that("batch_centering_status counts samples, not batch labels", {
  # Regression: `batch = bs` as the first tibble column shadowed the function's
  # own `batch` argument, so every batch reported n = 1 and no reference samples.
  b <- stats::setNames(rep(c("B1", "B2", "B3"), each = 100), sprintf("S%03d", 1:300))
  s <- batch_centering_status(b, names(b), min_n = 50)
  expect_equal(sort(s$n), c(100L, 100L, 100L))
  expect_equal(sort(s$n_ref), c(100L, 100L, 100L))
  expect_false(any(s$FLAG))
})

test_that("batch_centering_status flags a batch with too few negatives", {
  b <- stats::setNames(rep(c("B1", "B2"), each = 100), sprintf("S%03d", 1:200))
  rn <- c(names(b)[b == "B1"][1:20], names(b)[b == "B2"])
  s <- batch_centering_status(b, rn, min_n = 50)
  expect_true(s$FLAG[s$batch == "B1"])
  expect_false(s$FLAG[s$batch == "B2"])
  expect_equal(s$centred_on[s$batch == "B1"], "global (fallback)")
})

test_that("svd_confounding reads low when every batch centred on itself", {
  x <- clustered_cohort(hot_p = 0.05)
  cnv <- planted_cnv(x); cnv$normalize()
  R <- cnv$get_ratios()
  s <- svd_confounding(R, cnv$get_batches()$batch, cnv$params$n_svd,
                       cnv$get_norm_targets(), U = attr(R, "svd_u"))
  expect_lt(max(s$captured), 0.25)
  expect_false(any(s$FLAG))
})

test_that("svd_confounding needs the basis that was removed, not the result", {
  # Recomputing the SVD from the denoised matrix finds nothing: those components
  # are exactly what has been subtracted from it.
  x <- clustered_cohort(hot_p = 0.05)
  cnv <- planted_cnv(x); cnv$normalize()
  R <- cnv$get_ratios()
  expect_false(is.null(attr(R, "svd_u")))
  expect_equal(nrow(attr(R, "svd_u")), nrow(R))
  expect_equal(ncol(attr(R, "svd_u")), cnv$params$n_svd)
})

test_that("svd_confounding returns a row per batch with k = 0", {
  b <- stats::setNames(rep(c("B1", "B2"), each = 10), sprintf("S%02d", 1:20))
  s <- svd_confounding(matrix(0, 20, 5), b, 0, character())
  expect_equal(nrow(s), 2L)
  expect_false(any(s$FLAG))
})


test_that("a zero-coverage tail is not read as the one-copy component", {
  # The failure this fixes, reproduced from real data: a handful of samples with
  # no reads at the locus sit far below everything else, 2-means cuts them off as
  # the LOW component, and the entire rest of the cohort is reported as carriers.
  x <- clustered_cohort(hot_p = 0.05)
  set.seed(77)
  drop <- sample(rownames(x$cov), 8)          # 8 of 400 = 2%, over min_frac
  x$cov[drop, x$test] <- 0L

  r  <- suppressWarnings(planted_cnv(x)$call("GOI"))
  mx <- attr(r, "mixture")
  # the dropout samples must not define a component
  expect_false(isTRUE(mx$separated) && mx$prevalence > 0.5)
  bp <- suppressWarnings(planted_cnv(x)$batch_prevalence("GOI"))
  expect_false(any(bp$est_prev > 0.5))
  expect_false(any(bp$FLAG))
})

test_that("call() does not warn because of dropout alone", {
  x <- clustered_cohort(hot_p = 0.05)
  set.seed(78)
  x$cov[sample(rownames(x$cov), 8), x$test] <- 0L
  w <- character(0)
  withCallingHandlers(planted_cnv(x)$call("GOI"),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") })
  expect_false(any(grepl("UPPER|biases their own centre", w)))
})

test_that("batch_centering_status ignores batches with no rows in the matrix", {
  # `batch` is commonly built from a QC table covering every sample ever
  # sequenced; center_within_batch() only ever sees batch[rownames(C)].
  b <- stats::setNames(rep(c("B1", "B2", "GHOST"), each = 100),
                       sprintf("S%03d", 1:300))
  present <- names(b)[b != "GHOST"]
  s <- batch_centering_status(b, present, min_n = 50, samples = present)
  expect_false("GHOST" %in% s$batch)
  expect_equal(nrow(s), 2L)
  expect_false(any(s$FLAG))
  # without `samples` the phantom batch reports as a fallback
  s2 <- batch_centering_status(b, present, min_n = 50)
  expect_true("GHOST" %in% s2$batch)
  expect_true(s2$FLAG[s2$batch == "GHOST"])
})

test_that("the method reports centering over the matrix rows only", {
  x <- clustered_cohort(hot_p = 0.05)
  ghost <- stats::setNames(rep("GHOST", 5), paste0("never_sequenced_", 1:5))
  x$batch <- c(x$batch, ghost)
  bp <- suppressWarnings(planted_cnv(x)$batch_prevalence("GOI"))
  ce <- attr(bp, "centering")
  expect_false("GHOST" %in% ce$batch)
  expect_setequal(ce$batch, bp$batch)
})

test_that("the batch warning is withheld when nothing at the locus is callable", {
  # A locus that cannot be called has no calls to distrust. Reproduced from a
  # real panel: pooling a probe at 10x the panel dispersion gave zero callable
  # samples and still flagged six batches.
  x <- clustered_cohort(hot_p = 0.60)
  set.seed(91)
  # wreck one probe so the pooled score cannot resolve one copy from two
  x$cov[, x$test[1]] <- as.integer(x$cov[, x$test[1]] *
                                     stats::rlnorm(nrow(x$cov), 0, 1.6))
  w <- character(0)
  r <- withCallingHandlers(planted_cnv(x)$call("GOI"),
    warning = function(c) { w <<- c(w, conditionMessage(c))
                            invokeRestart("muffleWarning") })
  if (!any(r$callable))
    expect_false(any(grepl("biases their own centre", w)))
  else succeed("locus stayed callable; the gate is not exercised by this draw")
})

test_that("a merely depressed subgroup is not reported as a carrier majority", {
  # Reproduces a real false positive: 20% of one batch under-amplified at the
  # locus, no carriers at all. Every relative gate passes -- gap ~0.7, ratio
  # over 3, both fractions comfortable -- and the ordinary majority is reported
  # as ~80% carriers. Only the absolute elevation of the upper component, taken
  # on the PRE-centering score, tells the two apart.
  x <- clustered_cohort(hot_p = 0.05)
  set.seed(5)
  dep <- sample(x$hot, round(0.20 * length(x$hot)))
  x$cov[dep, x$test] <- as.integer(x$cov[dep, x$test] * 0.58)

  cnv <- planted_cnv(x)
  bp  <- suppressWarnings(cnv$batch_prevalence("GOI"))
  b1  <- bp[bp$batch == "B1", ]
  expect_gt(b1$est_prev, 0.5)             # every relative gate passes
  # KNOWN LIMITATION, pinned deliberately: with min_elevation off -- the default,
  # because on real panels probe-by-batch bias corrupts the only score that could
  # carry the test -- this is still flagged. See ?batch_prevalence.
  expect_true(b1$FLAG)
  # the elevation itself is measured and is the thing that would catch it, if
  # the reference frame could be trusted
  expect_lt(b1$hi_elevation, 0.45)
})

test_that("min_elevation rejects the depressed subgroup when switched on", {
  # The machinery is correct; only its reference frame is unreliable on panels
  # with large probe-by-batch bias. Where that bias is small it does the job.
  x <- clustered_cohort(hot_p = 0.05)
  set.seed(5)
  dep <- sample(x$hot, round(0.20 * length(x$hot)))
  x$cov[dep, x$test] <- as.integer(x$cov[dep, x$test] * 0.58)
  bp <- suppressWarnings(
    planted_cnv(x, batch_min_elevation = 0.45)$batch_prevalence("GOI"))
  expect_false(any(bp$FLAG))
})

test_that("elevation is measured pre-centering, where it survives", {
  # Per-batch centering puts a majority-carrier batch's carriers at zero, so the
  # centred score cannot carry this test; the raw score can, at any prevalence.
  for (hp in c(0.40, 0.60, 0.80)) {     # 0.30 sits exactly on max_batch_prev
    x <- clustered_cohort(hot_p = hp)
    bp <- suppressWarnings(planted_cnv(x)$batch_prevalence("GOI"))
    b1 <- bp[bp$batch == "B1", ]
    expect_gt(b1$hi_elevation, 0.45)   # real carriers do raise it, at any rate
    expect_true(b1$FLAG)
    expect_equal(b1$est_prev, hp, tolerance = 0.06)
  }
})

test_that("without a pre-centering score the elevation test is skipped", {
  x <- clustered_cohort(hot_p = 0.60)
  r <- suppressWarnings(planted_cnv(x)$call("GOI"))
  bp <- batch_prevalence(r)                     # no raw_l2r
  expect_true(all(is.na(bp$hi_elevation)))
  expect_true(bp$FLAG[bp$batch == "B1"])        # prevalence alone still flags
})
