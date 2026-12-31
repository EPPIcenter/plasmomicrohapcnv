test_that("locus_mixture recovers a planted prevalence", {
  set.seed(1)
  for (p in c(0.05, 0.20, 0.50, 0.80)) {
    n  <- 1000L; k <- round(p * n)
    v  <- stats::setNames(c(stats::rnorm(n - k, 0, 0.14),
                            stats::rnorm(k, 0.9, 0.14)), sprintf("s%04d", 1:n))
    mx <- locus_mixture(v)
    expect_true(mx$separated)
    expect_equal(mx$prevalence, p, tolerance = 0.02)
  }
})

test_that("locus_mixture refuses to split a single component", {
  set.seed(2)
  v <- stats::setNames(stats::rnorm(800, 0, 0.15), sprintf("s%03d", 1:800))
  mx <- locus_mixture(v)
  # 2-means still cuts it; the gap check is what rejects the cut
  expect_false(mx$separated)
  expect_true(is.na(mx$prevalence))
  expect_lt(mx$gap, 0.45)
})

test_that("locus_mixture assigns members consistently with the split", {
  set.seed(3)
  v <- stats::setNames(c(stats::rnorm(700, 0, 0.12), stats::rnorm(300, 0.9, 0.12)),
                       sprintf("s%04d", 1:1000))
  mx <- locus_mixture(v)
  expect_equal(length(mx$low) + length(mx$high), length(v))
  expect_length(intersect(mx$low, mx$high), 0)
  expect_lt(max(v[mx$low]), min(v[mx$high]))
})

test_that("locus_mixture is deterministic", {
  set.seed(4)
  v <- stats::setNames(c(stats::rnorm(500, 0, 0.15), stats::rnorm(200, 0.9, 0.15)),
                       sprintf("s%03d", 1:700))
  expect_identical(locus_mixture(v), locus_mixture(v))
})

test_that("locus_mixture treats a tiny component as a tail, not a mixture", {
  set.seed(5)
  v <- stats::setNames(c(stats::rnorm(998, 0, 0.15), stats::rnorm(2, 0.9, 0.15)),
                       sprintf("s%04d", 1:1000))
  expect_false(locus_mixture(v, min_frac = 0.02)$separated)
})

test_that("depth_null degrades to a constant null on a small reference set", {
  set.seed(6)
  n <- 25L                       # under 2 x min_bin, so it cannot stratify
  depth <- stats::setNames(round(10^stats::runif(n, 2.5, 4.5)), sprintf("s%03d", 1:n))
  score <- tibble::tibble(specimen_name = names(depth), l2r = stats::rnorm(n, 0, 0.2))
  dn <- depth_null(score, depth, names(depth), n_bin = 15)
  expect_equal(dn$n_bin, 1L)
  # still usable: finite, and flat rather than an error
  expect_true(is.finite(dn$med(3)))
  expect_equal(dn$sd(2.5), dn$sd(4.5))
})

test_that("depth_null takes as many bins as the reference set can fill", {
  set.seed(61)
  n <- 100L                      # 100 / 20 = 5, not the requested 15
  depth <- stats::setNames(round(10^stats::runif(n, 2.5, 4.5)), sprintf("s%03d", 1:n))
  score <- tibble::tibble(specimen_name = names(depth), l2r = stats::rnorm(n, 0, 0.2))
  expect_equal(depth_null(score, depth, names(depth), n_bin = 15)$n_bin, 5L)
})

test_that("depth_null still uses the full bin count on a cohort-sized set", {
  set.seed(7)
  n <- 2000L
  depth <- stats::setNames(round(10^stats::runif(n, 2.5, 4.5)), sprintf("s%04d", 1:n))
  score <- tibble::tibble(specimen_name = names(depth),
                          l2r = stats::rnorm(n, 0, 1 / sqrt(depth / 100)))
  expect_equal(depth_null(score, depth, names(depth), n_bin = 15)$n_bin, 15L)
})

test_that("locus_mixture rejects a gap too wide to be a copy change", {
  # A dropout tail is cleanly separated -- the resolution gate cannot fault it --
  # so the ceiling is what stops it. One extra copy is ~0.9; six is ~2.6.
  set.seed(21)
  v <- stats::setNames(c(stats::rnorm(3, -4.1, 0.05), stats::rnorm(124, 0, 0.15)),
                       sprintf("s%03d", 1:127))
  m <- locus_mixture(v)
  expect_false(m$separated)
  expect_equal(m$reason, "gap too wide for a copy change")
  # and without the ceiling it is exactly the reported failure
  m2 <- locus_mixture(v, max_gap_mult = Inf)
  expect_true(m2$separated)
  expect_gt(m2$prevalence, 0.9)
})

test_that("locus_mixture still admits a multi-copy amplification", {
  set.seed(22)
  v <- stats::setNames(c(stats::rnorm(900, 0, 0.15), stats::rnorm(100, 2.0, 0.15)),
                       sprintf("s%04d", 1:1000))
  m <- locus_mixture(v)                       # 4 copies, gap 2.0 < 3 * 0.9
  expect_true(m$separated)
  expect_equal(m$prevalence, 0.10, tolerance = 0.02)
})

test_that("locus_mixture says why it refused", {
  set.seed(23)
  # too few samples to try at all
  expect_equal(locus_mixture(stats::setNames(stats::rnorm(10), letters[1:10]))$reason,
               "too few samples")
  # tight unimodal noise: the cut is real but the gap is nowhere near a copy
  expect_equal(locus_mixture(stats::setNames(stats::rnorm(500, 0, 0.15),
                                             sprintf("s%03d", 1:500)))$reason,
               "gap too small")
  # wide unimodal noise: gap clears the floor, resolution does not
  expect_equal(locus_mixture(stats::setNames(stats::rnorm(2000, 0, 0.5),
                                             sprintf("s%04d", 1:2000)))$reason,
               "components not resolved")
  # a clean 10% mixture, refused only because min_frac is set above it
  v <- stats::setNames(c(stats::rnorm(900, 0, 0.12), stats::rnorm(100, 0.9, 0.12)),
                       sprintf("s%04d", 1:1000))
  expect_true(locus_mixture(v)$separated)
  expect_equal(locus_mixture(v, min_frac = 0.15)$reason, "upper component too small")
})
