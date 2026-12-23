test_that("plot_log2 returns a ggplot and keeps uncallable samples visible", {
  skip_if_not_installed("ggplot2")
  cnv <- example_cnv()
  out <- quiet_call(cnv, "geneB")
  p <- plot_log2(out)
  expect_s3_class(p, "ggplot")
  # uncallable samples become their own group rather than disappearing
  expect_true(any(grepl("not_callable", levels(p$data$grp))))
  expect_equal(sum(as.integer(table(p$data$grp))), sum(is.finite(out$l2r)))
})

test_that("plot_log2 can address one locus of a segment result", {
  skip_if_not_installed("ggplot2")
  cnv <- example_cnv()
  seg <- suppressWarnings(cnv$call_segment(c("geneA", "geneB")))
  expect_s3_class(plot_log2(seg, l2r_col = "geneA_l2r"), "ggplot")
})

test_that("plot_log2 names the available columns when given a bad one", {
  skip_if_not_installed("ggplot2")
  cnv <- example_cnv()
  seg <- suppressWarnings(cnv$call_segment(c("geneA", "geneB")))
  expect_error(plot_log2(seg, l2r_col = "nope"), "geneA_l2r")
})

test_that("plot_probe_power returns a ggplot", {
  skip_if_not_installed("ggplot2")
  cnv <- example_cnv()
  expect_s3_class(plot_probe_power(cnv$profile_probes("geneA")), "ggplot")
})
