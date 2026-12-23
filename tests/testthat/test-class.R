test_that("the pipeline runs end to end and reports its shape", {
  cnv <- example_cnv()
  m <- cnv$get_coverage()
  expect_true(nrow(m) > 300 && ncol(m) > 50)
  expect_equal(dim(cnv$get_ratios()), dim(m))
  expect_output(print(cnv), "MicrohapCNV")
})

test_that("normalisation targets exclude the loci under test and both QC tiers", {
  cnv <- example_cnv()
  nt <- cnv$get_norm_targets()
  pn <- cnv_example$panel
  goi <- pn$target_name[pn$gene_id %in% c("geneA", "geneB")]
  expect_length(intersect(nt, goi), 0L)
  expect_length(intersect(nt, pn$target_name[pn$qc_soft]), 0L)
})

test_that("soft-QC targets are excluded from normalisation but stay callable", {
  # the point of the soft tier: a tandem-repeat probe is a poor reference and a
  # usable measurement. Dropping it from calling too is the costly mistake.
  soft <- cnv_example$panel$target_name[cnv_example$panel$qc_soft]
  pl <- cnv_example$panel
  pl$gene_id[pl$target_name %in% soft] <- "geneC"
  cnv <- microhap_cnv(cnv_example$counts, pl, counts_col = "reads",
                      sample_col = "specimen_name", target_col = "target_name",
                      batch = cnv_example$batch,
                      exclude_loci = c("geneA", "geneB", "geneC"),
                      min_targets_per_sample = 40, min_counts_per_sample = 500,
                      n_svd = 4)
  expect_length(intersect(cnv$get_norm_targets(), soft), 0L)
  out <- suppressWarnings(cnv$call("geneC"))
  expect_gt(nrow(out), 0L)
})

test_that("hard-QC targets are dropped everywhere", {
  pl <- cnv_panel(cnv_example$panel,
                  hard_qc = cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneA"][1])
  dropped <- pl$target_name[pl$qc_hard]
  cnv <- microhap_cnv(cnv_example$counts, pl, counts_col = "reads",
                      sample_col = "specimen_name", target_col = "target_name",
                      batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"),
                      min_targets_per_sample = 40, min_counts_per_sample = 500,
                      n_svd = 4)
  expect_false(dropped %in% colnames(cnv$get_coverage()))
  expect_false(dropped %in% suppressWarnings(cnv$profile_probes("geneA"))$probe)
})

test_that("a single-probe locus can be callable", {
  # regression: a probe-coverage floor of max(3, ...) can never be met by a
  # one-probe locus, which silently made every such locus uncallable
  cnv <- example_cnv()
  out <- quiet_call(cnv, "geneB")
  expect_equal(unique(out$n_probes), 1L)
  expect_gt(sum(out$callable), 0L)
})

test_that("call() warns about an unstable probe but still returns calls", {
  cnv <- example_cnv()
  expect_warning(cnv$call("geneA"), "panel dispersion")
  expect_gt(nrow(quiet_call(cnv, "geneA")), 0L)
})

test_that("call() warns when the locus is still in the normalisation set", {
  cnv <- microhap_cnv(cnv_example$counts, cnv_example$panel, counts_col = "reads",
                      sample_col = "specimen_name", target_col = "target_name",
                      batch = cnv_example$batch,
                      exclude_loci = character(),      # the mistake
                      min_targets_per_sample = 40, min_counts_per_sample = 500,
                      n_svd = 4)
  expect_warning(cnv$call("geneB"), "normalisation set")
})

test_that("uncallable samples are neither positive nor negative", {
  cnv <- example_cnv()
  out <- quiet_call(cnv, "geneB")
  expect_true(all(is.na(out$cov_call[!out$callable]) | out$ambiguous[!out$callable]))
  expect_false(any(out$is_dup & !out$callable))
})

test_that("above_threshold is reported ungated, so a weak locus can still join a conjunction", {
  cnv <- example_cnv()
  a <- quiet_call(cnv, "geneA")
  expect_true(any(a$above_threshold))
  # geneA does not clear the standalone bar in this fixture, yet it still
  # contributes thresholded evidence
  expect_true(any(a$above_threshold & !a$callable))
})

test_that("requiring both loci is more precise than either alone", {
  cnv <- example_cnv()
  seg <- suppressWarnings(cnv$call_segment(c("geneA", "geneB")))
  truth <- cnv_example$truth[seg$specimen_name]
  ppv <- function(p) sum(p & truth) / max(1L, sum(p))
  expect_gt(ppv(seg$is_dup), ppv(seg$geneA_above))
  expect_gt(ppv(seg$is_dup), ppv(seg$geneB_above))
})

test_that("call_segment attaches the geometry of the loci", {
  cnv <- example_cnv()
  seg <- suppressWarnings(cnv$call_segment(c("geneA", "geneB")))
  g <- attr(seg, "geometry")
  expect_equal(nrow(g), 2L)
  expect_true(is.finite(g$gap_to_next[1]))
})

test_that("a joint negative is trusted when any locus could have carried it", {
  cnv <- example_cnv()
  seg <- suppressWarnings(cnv$call_segment(c("geneA", "geneB")))
  a <- quiet_call(cnv, "geneA"); b <- quiet_call(cnv, "geneB")
  expect_equal(seg$callable, (a$callable | b$callable) | seg$is_dup)
})

test_that("inferred batches are used when none are supplied", {
  cnv <- microhap_cnv(cnv_example$counts, cnv_example$panel, counts_col = "reads",
                      sample_col = "specimen_name", target_col = "target_name",
                      batch = NULL, exclude_loci = c("geneA", "geneB"),
                      min_targets_per_sample = 40, min_counts_per_sample = 500,
                      n_svd = 4, auto_min_n = 30, auto_k_max = 10)
  b <- cnv$get_batches()
  expect_true(b$inferred)
  expect_length(b$batch, nrow(cnv$get_coverage()))
})

test_that("a prebuilt matrix is accepted in place of an allele table", {
  cnv <- example_cnv()
  m <- cnv$get_coverage()
  cnv2 <- microhap_cnv(m, cnv_example$panel, batch = cnv_example$batch,
                       exclude_loci = c("geneA", "geneB"),
                       min_targets_per_sample = 40, min_counts_per_sample = 500,
                       n_svd = 4)
  expect_equal(dim(cnv2$get_coverage()), dim(m))
})

test_that("prevalence uses the callable denominator", {
  cnv <- example_cnv()
  out <- quiet_call(cnv, "geneB")
  pv <- prevalence(out)
  expect_equal(pv$n_callable, sum(out$callable))
  expect_equal(pv$n_dup, sum(out$is_dup[out$callable]))
  expect_true(pv$lo <= pv$prev && pv$prev <= pv$hi)
})
