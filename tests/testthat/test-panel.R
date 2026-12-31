test_that("cnv_panel standardises columns and defaults both QC tiers to FALSE", {
  p <- cnv_panel(data.frame(target_name = c("a", "b"), gene_id = "g",
                            chrom = "c1", start = c(1L, 100L), end = c(50L, 150L)))
  expect_s3_class(p, "cnv_panel")
  expect_true(all(c("qc_hard", "qc_soft", "qc_reason") %in% names(p)))
  expect_false(any(p$qc_hard))
  expect_false(any(p$qc_soft))
})

test_that("cnv_panel renames from the caller's column names", {
  p <- cnv_panel(data.frame(probe = "a", gene = "g", seqnames = "c1",
                            from = 1L, to = 10L),
                 target_col = "probe", gene_col = "gene",
                 chrom_col = "seqnames", start_col = "from", end_col = "to")
  expect_equal(p$target_name, "a")
  expect_equal(p$chrom, "c1")
})

test_that("cnv_panel rejects duplicate targets", {
  expect_error(
    cnv_panel(data.frame(target_name = c("a", "a"), gene_id = "g",
                         chrom = "c1", start = 1L, end = 2L)),
    "duplicate", ignore.case = TRUE)
})

test_that("QC tiers are recorded as given", {
  p <- cnv_panel(data.frame(target_name = c("a", "b", "c"), gene_id = "g",
                            chrom = "c1", start = c(1L, 10L, 20L),
                            end = c(5L, 15L, 25L)),
                 hard_qc = "a", soft_qc = "b")
  expect_equal(p$qc_hard, c(TRUE, FALSE, FALSE))
  expect_equal(p$qc_soft, c(FALSE, TRUE, FALSE))
})

test_that("locus_span reports probe spacing and the gap between loci", {
  p <- cnv_panel(cnv_example$panel)
  s <- locus_span(p, c("geneA", "geneB"))
  expect_equal(nrow(s), 2L)
  expect_equal(s$locus, c("geneA", "geneB"))
  expect_true(s$n_probes[s$locus == "geneA"] > 1L)
  expect_equal(s$n_probes[s$locus == "geneB"], 1L)
  # the loci are on the same contig and tens of kb apart
  expect_true(is.finite(s$gap_to_next[1]))
  expect_gt(s$gap_to_next[1], 1000)
})

test_that("locus_span treats a vector of gene ids as separate loci", {
  # regression: c("geneA","geneB") used to be read as one locus given by
  # target ids, matching nothing, so call_segment() got empty geometry
  p <- cnv_panel(cnv_example$panel)
  expect_equal(nrow(locus_span(p, c("geneA", "geneB"))), 2L)
  expect_equal(nrow(locus_span(p, list("geneA", "geneB"))), 2L)
})

test_that("locus_span treats a vector of target ids as one locus", {
  p <- cnv_panel(cnv_example$panel)
  tg <- p$target_name[p$gene_id == "geneA"]
  s <- locus_span(p, tg)
  expect_equal(nrow(s), 1L)
  expect_equal(s$n_probes, length(tg))
})
