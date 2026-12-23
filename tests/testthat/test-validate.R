test_that("auc is 1 for perfect separation and 0.5 for none", {
  expect_equal(auc(c(3, 4, 5), c(0, 1, 2)), 1)
  set.seed(1)
  x <- stats::rnorm(500); y <- stats::rnorm(500)
  expect_equal(auc(x, y), 0.5, tolerance = 0.06)
})

test_that("spike_in doubles coverage at the given probes for the chosen samples", {
  cnv <- example_cnv()
  m <- cnv$get_coverage()
  pr <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneA"],
                  colnames(m))
  sp <- spike_in(m, pr, rownames(m), cn = 2, n_spike = 50, seed = 1)
  expect_length(sp$spiked, 50L)
  expect_length(intersect(sp$spiked, sp$ref), 0L)   # spiked samples leave the reference
  ratio <- sum(sp$cov[sp$spiked, pr]) / sum(m[sp$spiked, pr])
  expect_equal(ratio, 2, tolerance = 0.05)
  # everything else is untouched
  expect_equal(sp$cov[setdiff(rownames(m), sp$spiked), ],
               m[setdiff(rownames(m), sp$spiked), ])
})

test_that("a spiked duplication is recovered by the caller", {
  cnv <- example_cnv()
  m <- cnv$get_coverage()
  pr <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneB"],
                  colnames(m))
  sp <- spike_in(m, pr, rownames(m), cn = 2, n_spike = 60, seed = 3)
  cnv2 <- microhap_cnv(sp$cov, cnv_example$panel, batch = cnv_example$batch,
                       exclude_loci = c("geneA", "geneB"),
                       min_targets_per_sample = 40, min_counts_per_sample = 500,
                       n_svd = 4)
  out <- suppressWarnings(cnv2$call("geneB"))
  spiked <- out$specimen_name %in% sp$spiked
  expect_gt(stats::median(out$l2r[spiked]), stats::median(out$l2r[!spiked]) + 0.5)
  expect_gt(auc(out$l2r[spiked], out$l2r[!spiked]), 0.9)
})
