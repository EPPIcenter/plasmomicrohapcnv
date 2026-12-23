## How a locus is read, and how exclude_loci reaches targets. Panels are
## annotated in more than one way: unannotated flank probes, loci given by
## region, several genes pooled into one side of a reciprocal event.

fixture_matrix <- function() {
  m <- as.matrix(stats::xtabs(reads ~ specimen_name + target_name, cnv_example$counts))
  unclass(m)[, , drop = FALSE]
}

test_that("resolve_locus reads gene ids, target names and regions alike", {
  p  <- cnv_panel(cnv_example$panel)
  ga <- p$target_name[p$gene_id == "geneA"]
  expect_setequal(resolve_locus(p, "geneA"), ga)
  expect_setequal(resolve_locus(p, ga), ga)
  expect_setequal(resolve_locus(p, "chr3:398000-401000"), ga)
  expect_setequal(resolve_locus(p, "chr3:398,000-401,000"), ga)
  expect_setequal(resolve_locus(p, data.frame(chrom = "chr3", start = 398000, end = 401000)), ga)
  expect_setequal(resolve_locus(p, c("geneA", "geneB")),
                  p$target_name[p$gene_id %in% c("geneA", "geneB")])
  expect_setequal(resolve_locus(p, c("geneA", "t025")), c(ga, "t025"))
})

test_that("resolve_locus names what it cannot find instead of dropping it", {
  p <- cnv_panel(cnv_example$panel)
  expect_error(resolve_locus(p, c("geneA", "genA")), "genA")
  expect_error(resolve_locus(p, "chr3:1-10"), "chr3:1-10")
  expect_error(resolve_locus(p, NA_character_), "Not found")
})

test_that("resolve_locus labels loci for output columns", {
  p <- cnv_panel(cnv_example$panel)
  expect_identical(attr(resolve_locus(p, "geneA"), "label"), "geneA")
  expect_identical(attr(resolve_locus(p, c("geneA", "geneB")), "label"), "geneA+geneB")
  expect_identical(attr(resolve_locus(p, sprintf("t%03d", 19:24)), "label"), "t019+5_more")
})

test_that("unannotated targets can be excluded by region and keep the relaxed QC", {
  # Strip geneB's annotation and drop its coverage in 30% of samples -- a flank
  # probe in a deletion-rich cohort. By gene id nothing can reach it; by region
  # it is excluded from normalisation and survives target QC at 70%.
  m  <- fixture_matrix(); pl <- cnv_example$panel
  pl$gene_id[pl$target_name == "t025"] <- NA_character_
  set.seed(7); m[sample(nrow(m), round(0.3 * nrow(m))), "t025"] <- 0
  fit <- function(ex) microhap_cnv(m, pl, batch = cnv_example$batch, exclude_loci = ex,
                                   min_targets_per_sample = 40, min_counts_per_sample = 500, n_svd = 4)
  by_gene <- fit(c("geneA"))
  expect_false("t025" %in% colnames(by_gene$get_coverage()))
  by_region <- fit(list("geneA", "chr3:427000-428000"))
  expect_true("t025" %in% colnames(by_region$get_coverage()))
  expect_false("t025" %in% by_region$get_norm_targets())
  by_name <- fit(c("geneA", "t025"))
  expect_false("t025" %in% by_name$get_norm_targets())
})

test_that("exclude_loci warns about entries that match nothing", {
  x <- microhap_cnv(cnv_example$counts, cnv_example$panel, counts_col = "reads",
                    sample_col = "specimen_name", target_col = "target_name",
                    batch = cnv_example$batch, exclude_loci = c("geneA", "geneB", "gene_typo"),
                    min_targets_per_sample = 40, min_counts_per_sample = 500, n_svd = 4)
  expect_warning(x$build_coverage(), "gene_typo")
})

test_that("several gene ids given to call() pool into one locus", {
  cnv <- example_cnv()
  pooled <- quiet_call(cnv, c("geneA", "geneB"))
  by_tg  <- quiet_call(cnv, resolve_locus(cnv_panel(cnv_example$panel), c("geneA", "geneB")))
  expect_equal(pooled$l2r, by_tg$l2r)
  expect_identical(pooled$locus[1], "geneA+geneB")
  expect_error(quiet_call(cnv, "geneZ"), "geneZ")
})

test_that("reciprocal() accepts several gene ids on a side", {
  cnv <- example_cnv()
  r <- suppressWarnings(cnv$reciprocal(c("geneA", "geneB"), "bg01"))
  expect_equal(nrow(r), nrow(cnv$get_coverage()))
})

test_that("call_segment names columns from the loci and refuses repeats", {
  cnv <- example_cnv()
  pl <- cnv_example$panel
  seg <- suppressWarnings(cnv$call_segment(list(
    left = pl$target_name[pl$gene_id == "geneA"], right = "geneB")))
  expect_true(all(c("left_l2r", "right_l2r", "left_above", "right_above") %in% names(seg)))
  # two unnamed target vectors used to share one set of columns, the second
  # silently overwriting the first
  a <- pl$target_name[pl$gene_id == "geneA"]
  expect_error(suppressWarnings(cnv$call_segment(list(a, a))), "distinct name")
  seg2 <- suppressWarnings(cnv$call_segment(list(a[1:3], a[4:6])))
  expect_true(all(c("t019+t020+t021_l2r", "t022+t023+t024_l2r") %in% names(seg2)))
})

test_that("deletion_blind_spot reads a locus the same way", {
  p <- cnv_panel(cnv_example$panel)
  expect_equal(deletion_blind_spot(p, "chr3:427000-428000")$nearest_retained_probe,
               deletion_blind_spot(p, "geneB")$nearest_retained_probe)
  expect_error(deletion_blind_spot(p, "geneZ"), "geneZ")
})

test_that("a target with no gene id becomes its own locus", {
  pl <- cnv_example$panel
  pl$gene_id[pl$target_name == "t025"] <- ""
  pl$gene_id[pl$target_name == "t001"] <- NA
  expect_message(p <- cnv_panel(pl), "2 of")
  expect_identical(p$gene_id[p$target_name %in% c("t001", "t025")], c("t001", "t025"))
  expect_identical(p$gene_annotated[p$target_name %in% c("t001", "t025")], c(FALSE, FALSE))
  expect_output(print(p), "2 unannotated")
  expect_identical(as.vector(resolve_locus(p, "t025")), "t025")
})

test_that("a panel without a gene column is accepted, one locus per target", {
  pl <- cnv_example$panel[, c("target_name", "chrom", "start", "end")]
  expect_message(p <- cnv_panel(pl), "no gene column")
  expect_identical(p$gene_id, p$target_name)
  expect_false(any(p$gene_annotated))
})

test_that("locus_span keeps unannotated target names as one locus", {
  pl <- cnv_example$panel[, c("target_name", "chrom", "start", "end")]
  p <- suppressMessages(cnv_panel(pl))
  s <- locus_span(p, c("t019", "t020", "t021"))
  expect_equal(nrow(s), 1L); expect_equal(s$n_probes, 3L)
})

test_that("set_gene_ids assigns, pools and resets gene ids from a table", {
  p <- cnv_panel(cnv_example$panel)
  # pool geneB's probe into geneA
  p2 <- set_gene_ids(p, data.frame(target_name = "t025", gene_id = "geneA"))
  expect_true("t025" %in% resolve_locus(p2, "geneA"))
  expect_error(resolve_locus(p2, "geneB"), "geneB")
  expect_s3_class(p2, "cnv_panel")
  # a target listed twice belongs to both genes
  p3 <- set_gene_ids(p, data.frame(target_name = c("t025", "t025"), gene_id = c("geneB", "flank")))
  expect_identical(p3$gene_id[p3$target_name == "t025"], "geneB;flank")
  expect_identical(as.vector(resolve_locus(p3, "flank")), "t025")
  # a missing gene reverts the target to its own name
  p4 <- set_gene_ids(p, data.frame(target_name = "t025", gene_id = NA))
  expect_identical(p4$gene_id[p4$target_name == "t025"], "t025")
  expect_false(p4$gene_annotated[p4$target_name == "t025"])
  # reset: the table becomes the whole annotation
  p5 <- set_gene_ids(p, data.frame(target_name = "t025", gene_id = "geneB"), unlisted = "reset")
  expect_equal(sum(p5$gene_annotated), 1L)
  expect_identical(p5$gene_id[p5$target_name == "t019"], "t019")
  # unknown targets are reported
  expect_warning(set_gene_ids(p, data.frame(target_name = "nope", gene_id = "g")), "nope")
  # opaque gene ids cannot take two genes
  p0 <- cnv_panel(cnv_example$panel, gene_sep = NULL)
  expect_error(set_gene_ids(p0, data.frame(target_name = c("t025", "t025"), gene_id = c("a", "b"))), "opaque")
})

test_that("cnv_panel applies a gene_map on load", {
  p <- cnv_panel(cnv_example$panel,
                 gene_map = data.frame(target_name = c("t019", "t020"), gene_id = "geneQ"))
  expect_setequal(resolve_locus(p, "geneQ"), c("t019", "t020"))
})

test_that("a target in two genes belongs to both", {
  pl <- cnv_example$panel
  pl$gene_id[pl$target_name == "t024"] <- "geneA; geneX"
  p <- cnv_panel(pl)
  expect_identical(p$gene_id[p$target_name == "t024"], "geneA;geneX")
  expect_true("t024" %in% resolve_locus(p, "geneA"))
  expect_identical(as.vector(resolve_locus(p, "geneX")), "t024")
  # opaque when asked
  p0 <- cnv_panel(pl, gene_sep = NULL)
  expect_false("t024" %in% resolve_locus(p0, "geneA"))
})

test_that("read_panel_bed keeps the first ID= and reads ID=NA and no ID= as missing", {
  f <- tempfile(fileext = ".bed")
  writeLines(c("#chrom\tstart\tend\tname\tlen\tstrand\tgeneInfo",
               "c1\t100\t300\tt1\t200\t+\t[ID=g1;description=x;]",
               "c1\t400\t600\tt2\t200\t+\t[ID=g2::sub;note=ID=other;]",
               "c1\t700\t900\tt3\t200\t+\t[ID=NA;NA;]",
               "c1\t950\t990\tt4\t40\t+\t[description=none;]"), f)
  b <- read_panel_bed(f)
  expect_identical(b$target_name, c("t1", "t2", "t3", "t4"))
  expect_identical(b$gene_id, c("g1", "g2", NA, NA))
})

test_that("read_panel_bed keeps the first record of a headerless BED", {
  f <- tempfile(fileext = ".bed")
  writeLines(c("c1\t100\t300\tt1", "c1\t400\t600\tt2"), f)
  b <- read_panel_bed(f)
  expect_identical(b$target_name, c("t1", "t2"))
  expect_equal(b$start, c(100, 400))
})

test_that("blind_spot only counts probes that produce data", {
  pl <- cnv_example$panel
  p  <- cnv_panel(pl)
  edge <- deletion_blind_spot(p, "geneB")$nearest_retained_probe
  p2 <- cnv_panel(pl, hard_qc = edge)
  expect_false(identical(deletion_blind_spot(p2, "geneB")$nearest_retained_probe, edge))
  expect_false(identical(deletion_blind_spot(p, "geneB", usable = setdiff(p$target_name, edge))$nearest_retained_probe, edge))
})

test_that("coverage targets missing from the panel stay out of normalisation", {
  m  <- fixture_matrix()
  pl <- cnv_example$panel[cnv_example$panel$target_name != "t003", ]
  x <- microhap_cnv(m, pl, batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"),
                    min_targets_per_sample = 40, min_counts_per_sample = 500, n_svd = 4)
  expect_warning(x$build_coverage(), "not in the panel: t003")
  expect_false("t003" %in% suppressWarnings(x$get_norm_targets()))
  expect_true("t003" %in% colnames(x$get_coverage()))
})
