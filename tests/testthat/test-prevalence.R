test_that("the default null is unchanged at low prevalence", {
  x <- planted_cohort(0.05)
  r <- suppressWarnings(planted_cnv(x)$call("GOI"))
  expect_identical(attr(r, "null_mode"), "cohort")
  expect_equal(attr(r, "n_null"), nrow(x$cov))
  ca <- r[r$callable, ]
  expect_gt(mean(ca$is_dup[ca$specimen_name %in% x$planted]), 0.9)
  expect_lt(mean(ca$is_dup[!ca$specimen_name %in% x$planted]), 0.02)
})

test_that("a cohort null loses callability, not correctness, at 30%", {
  x <- planted_cohort(0.30)
  r <- suppressWarnings(planted_cnv(x)$call("GOI"))
  ca <- r[r$callable, ]
  # whatever survives the callability gate is still called correctly
  expect_lt(mean(ca$is_dup[!ca$specimen_name %in% x$planted]), 0.05)
})

test_that("call() warns that prevalence is contaminating the null", {
  x <- planted_cohort(0.30)
  expect_warning(planted_cnv(x)$call("GOI"), "[Pp]revalence at this locus")
})

test_that("call() warns about inversion when carriers are the majority", {
  x <- planted_cohort(0.70)
  expect_warning(planted_cnv(x)$call("GOI"), "UPPER")
})

test_that("mixture anchoring recovers calls a cohort null cannot make", {
  x  <- planted_cohort(0.60)
  co <- suppressWarnings(planted_cnv(x)$call("GOI"))
  mx <- suppressWarnings(planted_cnv(x)$call("GOI", null_mode = "mixture"))

  sens <- function(r) {
    ca <- r[r$callable, ]
    if (!nrow(ca)) return(0)
    p <- ca$specimen_name %in% x$planted
    if (!sum(p)) 0 else mean(ca$is_dup[p])
  }
  expect_gt(sens(mx), sens(co))
  expect_gt(sens(mx), 0.8)
  expect_identical(attr(mx, "null_mode"), "mixture")
  # and the estimate it re-anchored on is close to the truth
  expect_equal(attr(mx, "mixture")$prevalence, 0.60, tolerance = 0.05)
})

test_that("mixture mode leaves a low-prevalence locus alone", {
  x  <- planted_cohort(0.05)
  co <- suppressWarnings(planted_cnv(x)$call("GOI"))
  mx <- suppressWarnings(planted_cnv(x)$call("GOI", null_mode = "mixture"))
  expect_equal(sum(mx$is_dup), sum(co$is_dup), tolerance = 2)
})

test_that("known negatives restore calling at high prevalence", {
  x  <- planted_cohort(0.60)
  r  <- suppressWarnings(planted_cnv(x, ref_neg = x$negatives)$call("GOI"))
  expect_equal(attr(r, "n_null"), length(x$negatives))
  ca <- r[r$callable, ]
  expect_gt(mean(ca$is_dup[ca$specimen_name %in% x$planted]), 0.8)
  expect_lt(mean(ca$is_dup[!ca$specimen_name %in% x$planted]), 0.05)
})

test_that("a contaminated ref_neg set is reported rather than trusted", {
  x <- planted_cohort(0.30)
  # controls that are 40% carriers: exactly the mistake worth catching
  set.seed(9)
  bad <- c(sample(x$negatives, 120), sample(x$planted, 80))
  expect_warning(planted_cnv(x, ref_neg = bad)$call("GOI", null_mode = "negatives"),
                 "not all negative")
})

test_that("a thin per-batch negative set is warned about", {
  x <- planted_cohort(0.10)
  set.seed(10)
  few <- sample(x$negatives, 60)          # 60 across 4 batches, under batch_min_n
  expect_warning(planted_cnv(x, ref_neg = few)$normalize(), "per batch")
})

test_that("negatives mode refuses to run without negatives", {
  x <- planted_cohort(0.10)
  expect_error(planted_cnv(x)$call("GOI", null_mode = "negatives"),
               "needs `ref_neg`")
})

test_that("unknown ref_neg samples are reported and dropped", {
  x <- planted_cohort(0.10)
  expect_warning(planted_cnv(x, ref_neg = c(x$negatives[1:100], "nope1", "nope2"))$normalize(),
                 "not in the coverage matrix")
})

test_that("a weak locus with no event is not mistaken for a mixture", {
  # geneA on the fixture is wide and low-powered: 2-means cuts it, the gap even
  # clears gap_tol, and only the resolution check rejects it. Regression for a
  # false inversion warning on exactly this locus.
  r  <- quiet_call(example_cnv(), "geneA")
  mx <- attr(r, "mixture")
  expect_false(mx$separated)
  expect_lt(mx$ratio, 3)
  expect_silent(suppressWarnings(example_cnv()$call("geneA")))
})

test_that("a real duplication in the fixture is still detected as a mixture", {
  r  <- quiet_call(example_cnv(), "geneB")
  mx <- attr(r, "mixture")
  expect_true(mx$separated)
  expect_gt(mx$ratio, 3)
  expect_lt(mx$prevalence, 0.25)      # below prev_warn, so no warning either
})

test_that("in cohort mode the calls do not depend on the mixture at all", {
  # The mixture drives warnings and the reported attribute; it must not touch a
  # single called value unless null_mode asks it to. This is what makes every
  # prevalence addition safe to have shipped on top of existing results.
  x <- planted_cohort(0.10)
  a <- suppressWarnings(planted_cnv(x)$call("GOI"))
  b <- suppressWarnings(planted_cnv(x, mixture_min_prev = 0.49,
                                    mixture_min_ratio = 99,
                                    mixture_max_gap = 0.01)$call("GOI"))
  for (col in c("l2r", "z", "null_centre", "null_sd", "dup_sep", "threshold"))
    expect_equal(unname(a[[col]]), unname(b[[col]]), info = col)
  expect_identical(unname(a$is_dup), unname(b$is_dup))
  expect_identical(unname(a$callable), unname(b$callable))
})

test_that("profile_probes screens against the same null as call()", {
  # At 35% the cohort null carries the carriers, which inflates every probe's
  # dispersion together; a screen on it would drop the probes measuring the
  # event. Under the mixture null the profile must use the call's own null.
  x <- planted_cohort(0.35); cnv <- planted_cnv(x)
  co <- cnv$profile_probes("GOI")
  mx <- suppressWarnings(cnv$profile_probes("GOI", null_mode = "mixture"))
  cl <- suppressWarnings(cnv$call("GOI", null_mode = "mixture"))
  expect_identical(attr(mx, "null_mode"), "mixture")
  expect_identical(attr(co, "null_mode"), "cohort")
  expect_equal(attr(mx, "n_null"), attr(cl, "n_null"))
  expect_true(all(co$dispersion_vs_panel > 1.8))
  expect_true(all(mx$dispersion_vs_panel < co$dispersion_vs_panel))
  expect_true(median(mx$dispersion_vs_panel) < 1.2)
})

test_that("profile_probes is unchanged in cohort mode", {
  x <- planted_cohort(0.05); cnv <- planted_cnv(x)
  a <- cnv$profile_probes("GOI")
  b <- cnv$profile_probes("GOI", null_mode = "cohort")
  expect_equal(a$null_sd, b$null_sd)
  expect_equal(attr(a, "n_null"), length(rownames(cnv$get_coverage())))
})
