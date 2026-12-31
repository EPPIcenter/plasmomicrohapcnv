test_that("cn_resolution reproduces the log2 spacing between adjacent states", {
  r <- cn_resolution(null_sd = 0.1, slope = 1, max_cn = 5)
  expect_equal(r$delta_l2r, c(1, log2(3 / 2), log2(4 / 3), log2(5 / 4)))
  # dup_sep is the first row of this table
  expect_equal(r$sep_sd[1], 10)
})

test_that("separation shrinks with copy number so the cap is finite", {
  r <- cn_resolution(null_sd = 0.1, slope = 1, max_cn = 8)
  expect_true(all(diff(r$sep_sd) < 0))
  expect_lt(cn_cap(0.1, min_sep = 4, max_cn = 12), 12)
})

test_that("cn_cap tracks the assay: a quieter null resolves further", {
  expect_gt(cn_cap(0.05, min_sep = 4), cn_cap(0.2, min_sep = 4))
})

test_that("a locus that cannot separate one from two copies caps at one", {
  # null_sd 0.5 puts dup_sep at 2, below min_sep
  expect_equal(cn_cap(0.5, min_sep = 4), 1L)
})

test_that("copy_number inverts the centred score back onto the copy scale", {
  calls <- tibble::tibble(
    specimen_name = c("a", "b", "c"),
    l2r = c(0, 1, log2(3)), null_centre = 0, null_sd = 0.05)
  cn <- copy_number(calls, monoclonal = c("a", "b", "c"))
  expect_equal(cn$cn_est, c(1, 2, 3))
  expect_equal(cn$cn_integer, c(1L, 2L, 3L))
  expect_false(any(cn$cn_ambiguous))
})

test_that("a sample between two states is left ambiguous rather than rounded", {
  calls <- tibble::tibble(
    specimen_name = "a", l2r = mean(c(1, log2(3))), null_centre = 0,
    null_sd = 0.05)
  cn <- copy_number(calls, monoclonal = "a")
  expect_true(cn$cn_ambiguous)
  expect_true(is.na(cn$cn_integer))
})

test_that("states above the cap are all ambiguous, and the cap is reported", {
  # null_sd 0.1: 1->2 separates at 10 SDs, 5->6 at 2.6
  calls <- tibble::tibble(
    specimen_name = c("lo", "hi"), l2r = c(1, log2(6)), null_centre = 0,
    null_sd = 0.1)
  cn <- copy_number(calls, monoclonal = c("lo", "hi"), max_cn = 8)
  expect_equal(cn$cn_integer[1], 2L)
  expect_true(cn$cn_ambiguous[2])
  expect_equal(attr(cn, "cap"), cn_cap(0.1, min_sep = 4, max_cn = 8))
})

test_that("the estimate is still reported above the cap, only the integer is withheld", {
  calls <- tibble::tibble(specimen_name = "a", l2r = log2(6),
                          null_centre = 0, null_sd = 0.1)
  cn <- copy_number(calls, monoclonal = "a", max_cn = 8)
  expect_equal(cn$cn_est, 6)
  expect_true(cn$cn_lo < 6 && cn$cn_hi > 6)
})

test_that("copy_number warns when no monoclonal set is given", {
  calls <- tibble::tibble(specimen_name = "a", l2r = 1, null_centre = 0,
                          null_sd = 0.05)
  expect_warning(copy_number(calls), "monoclonal")
})

test_that("copy_number keeps only the monoclonal samples", {
  calls <- tibble::tibble(specimen_name = c("a", "b"), l2r = c(1, 1),
                          null_centre = 0, null_sd = 0.05)
  expect_equal(nrow(copy_number(calls, monoclonal = "a")), 1L)
})

test_that("calibrate_cn_slope recovers a slope of one from clean controls", {
  set.seed(1)
  cn <- rep(c(1, 2, 3, 4), each = 10)
  cal <- calibrate_cn_slope(log2(cn) + stats::rnorm(length(cn), sd = 0.02), cn)
  expect_equal(cal$slope, 1, tolerance = 0.02)
  expect_equal(cal$n, 40L)
})

test_that("calibrate_cn_slope recovers a compressed slope", {
  set.seed(2)
  cn <- rep(c(1, 2, 3, 4), each = 10)
  cal <- calibrate_cn_slope(0.8 * log2(cn) + stats::rnorm(length(cn), sd = 0.02),
                            cn)
  expect_equal(cal$slope, 0.8, tolerance = 0.02)
})

test_that("a slope below one raises the estimate, which is why dup_l2r is not it", {
  calls <- tibble::tibble(specimen_name = "a", l2r = 0.9, null_centre = 0,
                          null_sd = 0.05)
  expect_equal(copy_number(calls, slope = 1, monoclonal = "a")$cn_est,
               2^0.9)
  # feeding dup_l2r in as the slope reads a true 1.87 copies as a clean 2
  expect_equal(copy_number(calls, slope = 0.9, monoclonal = "a")$cn_est, 2)
})

test_that("the class method runs on the fixture and reports a cap", {
  cnv <- example_cnv()
  cn <- suppressWarnings(
    cnv$copy_number("geneB", monoclonal = rownames(cnv$get_coverage())))
  expect_true(all(c("cn_est", "cn_integer", "cn_ambiguous") %in% names(cn)))
  expect_true(is.finite(attr(cn, "cap")))
  expect_true(all(cn$cn_est > 0))
})

test_that("a sample no state describes is not handed the least bad one", {
  # a quarter of one copy: nearest state is 1, and the runner-up is further
  # still, so the margin rule alone would assign it confidently
  calls <- tibble::tibble(specimen_name = "a", l2r = log2(0.25),
                          null_centre = 0, null_sd = 0.05)
  cn <- copy_number(calls, monoclonal = "a")
  expect_true(cn$cn_margin_sd > 4)     # the margin is satisfied ...
  expect_gt(cn$cn_fit_sd, 4)           # ... but nothing fits
  expect_true(cn$cn_ambiguous)
  expect_true(is.na(cn$cn_integer))
})

test_that("the fit guard does not reject samples sitting on a state", {
  calls <- tibble::tibble(specimen_name = c("a", "b"), l2r = c(0, 1),
                          null_centre = 0, null_sd = 0.05)
  cn <- copy_number(calls, monoclonal = c("a", "b"))
  expect_equal(cn$cn_integer, c(1L, 2L))
  expect_true(all(cn$cn_fit_sd < 1))
})
