## 400 samples x 67 targets on the scaled defaults
fresh <- function(...) suppressMessages(
  microhap_cnv(cnv_example$counts, cnv_example$panel, sample_col = "specimen_name",
               batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"), ...))

test_that("QC is available at construction and matches the coverage matrix", {
  cnv <- fresh()
  q <- cnv$get_qc()
  m <- cnv$get_coverage()
  expect_equal(nrow(q$samples), 400L)
  expect_equal(nrow(q$targets), 67L)
  expect_equal(q$samples$specimen_name[q$samples$pass], rownames(m))
  expect_equal(q$targets$target_name[q$targets$pass], colnames(m))
  expect_equal(q$samples$pass, q$samples$pass_targets & q$samples$pass_counts)
  expect_true(all(q$targets$min_frac[q$targets$excluded] == 0.40))
  expect_true(all(q$targets$min_frac[!q$targets$excluded] == 0.85))
  tot <- tapply(cnv_example$counts$reads, cnv_example$counts$specimen_name, sum)
  expect_equal(q$samples$total_counts, as.numeric(tot[q$samples$specimen_name]))
})

test_that("min_counts_per_target decides coverage and leaves the counts alone", {
  a <- fresh(); b <- fresh(min_counts_per_target = 50)
  qa <- a$get_qc(); qb <- b$get_qc()
  full <- tapply(cnv_example$counts$reads,
                 list(cnv_example$counts$specimen_name, cnv_example$counts$target_name), sum)
  full[is.na(full)] <- 0
  expect_equal(qa$samples$n_targets, unname(rowSums(full >= 1)))
  expect_equal(qb$samples$n_targets, unname(rowSums(full >= 50)))
  expect_equal(qb$samples$total_counts, qa$samples$total_counts)
  ## counts under the minimum survive in samples and targets that pass
  mb <- b$get_coverage()
  expect_true(any(mb > 0 & mb < 50))
  expect_equal(mb, full[rownames(mb), colnames(mb)])
})

test_that("a minimum of 1 is the default and gives the same calls", {
  expect_equal(default_cnv_params()$min_counts_per_target, 1)
  a <- suppressMessages(fresh()$call("geneB"))
  b <- suppressMessages(fresh(min_counts_per_target = 1)$call("geneB"))
  expect_equal(a, b)
})

test_that("set_qc gives the object construction would have, and can be undone", {
  cnv <- fresh()
  first <- suppressMessages(cnv$call("geneB"))
  strict <- list(min_counts_per_target = 50, min_counts_per_sample = 30000)
  suppressMessages(do.call(cnv$set_qc, strict))
  other <- do.call(fresh, strict)
  expect_lt(nrow(cnv$get_coverage()), nrow(first))
  expect_equal(cnv$get_coverage(), other$get_coverage())
  expect_equal(suppressMessages(cnv$call("geneB")), suppressMessages(other$call("geneB")))
  suppressMessages(cnv$set_qc(min_counts_per_target = 1, min_counts_per_sample = 2000))
  expect_equal(suppressMessages(cnv$call("geneB")), first)
})

test_that("a threshold edited in params is honoured, even after a fit", {
  cnv <- fresh()
  suppressMessages(cnv$normalize())
  cnv$params$min_counts_per_sample <- 30000
  out <- suppressMessages(cnv$call("geneB"))
  expect_true(all(out$depth >= 30000))
  expect_equal(nrow(out), sum(cnv$get_qc()$samples$pass))
})

test_that("changing QC re-scales scaled values and keeps chosen ones", {
  cnv <- fresh(n_svd = 2)
  suppressMessages(cnv$normalize())
  expect_equal(cnv$params$min_targets_per_sample, 41)
  cnv$set_qc(min_targets_per_sample = 60)
  suppressMessages(cnv$set_qc(min_counts_per_sample = 5000))
  expect_equal(cnv$params$min_targets_per_sample, 60)
  expect_equal(cnv$params$n_svd, 2)
  suppressMessages(cnv$set_qc(min_targets_per_sample = NA))
  expect_equal(cnv$params$min_targets_per_sample, 41)
})

test_that("unusable thresholds and columns are refused by name", {
  cnv <- fresh()
  before <- cnv$get_coverage()
  expect_error(cnv$set_qc(n_svd = 3), "Not a QC threshold: n_svd")
  expect_error(cnv$set_qc(min_counts_per_target = 0), "at least 1")
  expect_equal(cnv$params$min_counts_per_target, 1)
  expect_equal(cnv$get_coverage(), before)
  expect_error(fresh(min_counts_per_sample = "many"), "single number")
  expect_error(microhap_cnv(cnv_example$counts, cnv_example$panel),
               "no column library_sample_name")
})
