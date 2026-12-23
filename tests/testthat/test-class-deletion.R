del_cnv <- function(m = NULL, panel = cnv_example$panel) {
  microhap_cnv(if (is.null(m)) cnv_example$counts else m, panel,
               counts_col = "reads", sample_col = "specimen_name",
               target_col = "target_name", batch = cnv_example$batch,
               exclude_loci = c("geneA", "geneB"),
               min_targets_per_sample = 40, min_counts_per_sample = 500,
               n_svd = 4)
}

test_that("$call_deletion finds nothing when nothing is deleted", {
  d <- del_cnv()$call_deletion("geneB")
  expect_equal(sum(d$is_deleted), 0L)
  expect_lt(attr(d, "fpr")$excess_over_fp, 1)
})

test_that("$call_deletion recovers a planted deletion", {
  cnv <- del_cnv()
  m <- cnv$get_coverage()
  pr <- cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneB"]
  set.seed(11)
  del <- sample(rownames(m), 30)
  m[del, intersect(pr, colnames(m))] <- 0L
  d <- del_cnv(m)$call_deletion("geneB")
  called <- d$specimen_name[d$is_deleted]
  ## Not every planted sample comes back: a few are rejected by the sample gate,
  ## which is the point of the gate. What must hold is that nothing else is
  ## called, and that most of them are.
  expect_length(setdiff(called, del), 0L)
  expect_gt(length(intersect(called, del)) / length(del), 0.85)
})

test_that("$call_deletion resolves probes without needing normalisation first", {
  # the deletion path runs on counts; requiring normalize() first would be a
  # needless dependency and would resolve probes against the wrong matrix
  cnv <- del_cnv()
  expect_silent(invisible(cnv$call_deletion("geneB")))
})

test_that("$call_deletion refuses a locus with no probe above the floor", {
  cnv <- del_cnv()
  pr <- attr(cnv$call_deletion("geneA"), "probes")
  best <- max(pr$mu_per_sf)
  expect_warning(cnv$call_deletion("geneA", min_efficiency = best + 1),
                 "unassessable")
  d <- suppressWarnings(cnv$call_deletion("geneA", min_efficiency = best + 1))
  expect_equal(sum(d$callable), 0L)
})

test_that("$call_deletion drops hard-QC probes", {
  pl <- cnv_panel(cnv_example$panel,
                  hard_qc = cnv_example$panel$target_name[
                    cnv_example$panel$gene_id == "geneA"][1])
  d <- suppressWarnings(del_cnv(panel = pl)$call_deletion("geneA"))
  expect_false(pl$target_name[pl$qc_hard] %in% attr(d, "probes")$probe)
})

test_that("$reciprocal reuses the object's own ratios", {
  cnv <- del_cnv()
  r <- cnv$reciprocal("geneA", "geneB")
  expect_equal(nrow(r), nrow(cnv$get_ratios()))
  # scores must agree with the ratio matrix the object already computed
  pr <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneB"],
                  colnames(cnv$get_ratios()))
  expect_equal(r$l2_down, unname(cnv$get_ratios()[r$specimen_name, pr]))
})

test_that("$reciprocal finds a planted reciprocal event", {
  cnv <- del_cnv()
  m <- cnv$get_coverage()
  up   <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneA"],
                    colnames(m))
  down <- intersect(cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneB"],
                    colnames(m))
  set.seed(23)
  ev <- sample(rownames(m), 25)
  m[ev, up]   <- round(m[ev, up] * 2)
  m[ev, down] <- 0L
  r <- del_cnv(m)$reciprocal("geneA", "geneB")
  found <- intersect(r$specimen_name[r$is_event], ev)
  ## Recovery is modest and that is the fixture, not the method: geneA is its
  ## deliberately weak locus, and the gain side is what gates the conjunction.
  ## What must hold is that the calls are right and the gain is the right size.
  expect_gt(length(found) / length(ev), 0.2)
  expect_setequal(r$specimen_name[r$is_event], found)      # no false positives
  ## Biased upward here for the same reason: conditioning on a call selects the
  ## larger gains when the gain side is only marginally powered.
  expect_equal(attr(r, "summary")$median_l2_up, 1, tolerance = 0.45)
  expect_gt(attr(r, "summary")$enrichment, 5)
})

test_that("an empty reciprocal result reports NA rather than NaN", {
  s <- attr(del_cnv()$reciprocal("geneA", "geneB"), "summary")
  expect_equal(s$n_both, 0L)
  expect_true(is.na(s$median_l2_up))
  expect_true(is.na(s$frac_all_zero_down))
})

test_that("$blind_spot and $deletion_calibration reach the panel and coverage", {
  cnv <- del_cnv()
  bs <- cnv$blind_spot("geneB")
  expect_equal(bs$locus, "geneB")
  cal <- cnv$deletion_calibration()
  expect_true(all(c("efficiency", "fpr", "fpr_upper") %in% names(cal$by_efficiency)))
  expect_gt(cal$n_samples, 300)
})
