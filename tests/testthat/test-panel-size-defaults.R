## The first n background targets of the fixture plus geneB: a panel too small
## for the fixed cutoff of 100 targets that these defaults replaced.
small_panel <- function(n_bg) {
  pl <- cnv_example$panel
  bg <- pl$target_name[!pl$gene_id %in% c("geneA", "geneB") & !pl$qc_soft]
  keep <- c(utils::head(bg, n_bg), pl$target_name[pl$gene_id == "geneB"])
  list(counts = cnv_example$counts[cnv_example$counts$target_name %in% keep, ],
       panel  = pl[pl$target_name %in% keep, ])
}
fit_small <- function(x, ...) {
  microhap_cnv(x$counts, x$panel, sample_col = "specimen_name",
               batch = cnv_example$batch, exclude_loci = "geneB", ...)
}

test_that("the scaled defaults reach their caps on a large panel and not before", {
  expect_equal(auto_min_targets(239), 100)
  expect_equal(auto_min_targets(167), 100)
  expect_equal(auto_min_targets(50), 30)
  expect_equal(auto_n_svd(400), 10)
  expect_equal(auto_n_svd(95), 10)
  expect_equal(auto_n_svd(29), 3)
  expect_equal(auto_n_svd(3), 0)
})

test_that("a 50-target panel runs on the defaults", {
  x <- small_panel(49)
  expect_message(cnv <- fit_small(x), "min_targets_per_sample set to 30")
  expect_gt(nrow(cnv$get_coverage()), 350)
  expect_message(cnv$normalize(), "n_svd set to 5")
  expect_equal(cnv$params$n_svd, 5)
  expect_equal(ncol(attr(cnv$get_ratios(), "svd_u")), 5L)
  out <- cnv$call("geneB")
  expect_gt(sum(out$callable), 0L)
})

test_that("values given explicitly are used unchanged, and NULL means scaled", {
  x <- small_panel(49)
  cnv <- fit_small(x, min_targets_per_sample = 45, n_svd = 2)
  expect_silent(cnv$normalize())
  expect_equal(cnv$params$min_targets_per_sample, 45)
  expect_equal(cnv$params$n_svd, 2)
  auto <- suppressMessages(
    fit_small(x, min_targets_per_sample = NULL, n_svd = NULL)$normalize())
  expect_equal(auto$params$min_targets_per_sample, 30)
  expect_equal(auto$params$n_svd, 5)
})

test_that("panel rows never seen in the data do not raise the target cutoff", {
  x <- small_panel(49)
  extra <- x$panel[rep(1, 300), ]
  extra$target_name <- sprintf("unseen%03d", seq_len(300))
  extra$gene_id <- extra$target_name
  x$panel <- rbind(x$panel, extra)
  cnv <- suppressMessages(fit_small(x))
  expect_equal(cnv$params$min_targets_per_sample, 30)
})

test_that("losing every sample to QC warns at construction and stops a call", {
  x <- small_panel(49)
  expect_warning(cnv <- fit_small(x, min_targets_per_sample = 100),
                 "No sample passes QC.*min_targets_per_sample = 100")
  expect_error(cnv$call("geneB"), "No sample passes QC")
  expect_error(cnv$get_coverage(), "No sample passes QC")
  ## still inspectable, and recoverable without starting again
  expect_output(print(cnv), "0 of 400 pass \\(400 below 100 targets")
  q <- cnv$get_qc()
  expect_false(any(q$samples$pass))
  expect_true(all(is.na(q$targets$pass)))
  cnv$set_qc(min_targets_per_sample = 30)
  expect_gt(nrow(cnv$get_coverage()), 350)
  expect_warning(suppressMessages(fit_small(x, min_counts_per_sample = 1e9)),
                 "min_counts_per_sample = 1e")
})

test_that("having no normalisation targets is reported as that", {
  x <- small_panel(49)
  cnv <- suppressMessages(
    microhap_cnv(x$counts, x$panel, sample_col = "specimen_name",
                 exclude_loci = x$panel$target_name))
  expect_error(suppressMessages(cnv$normalize()), "No normalisation targets remain")
})

test_that("print reports what QC dropped", {
  cnv <- suppressMessages(fit_small(small_panel(49)))
  m <- cnv$get_coverage()
  expect_output(print(cnv), paste0("sample QC: ", nrow(m), " of 400 pass"))
  expect_output(print(cnv), paste0("target QC: ", ncol(m), " of 50 pass"))
})
