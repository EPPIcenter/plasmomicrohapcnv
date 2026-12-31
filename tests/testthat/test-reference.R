## One planted cohort cut in two: batch B1 stands in for a small run and the
## other batches for a larger cohort on the same panel. Every batch has its own
## per-target offsets, so the two differ the way two laboratories do.
two_sets <- function(n_own = Inf) {
  x <- planted_cohort(0.05)
  own <- utils::head(names(x$batch)[x$batch == "B1"], n_own)
  ref <- names(x$batch)[x$batch != "B1"]
  list(own = x$cov[own, ], ref = x$cov[ref, ], panel = x$panel,
       planted = x$planted)
}
fit_ref <- function(s, ..., exclude_loci = "GOI", data = s$own, reference = s$ref)
  suppressMessages(microhap_cnv(data, s$panel, reference = reference,
                                exclude_loci = exclude_loci, ...))
quietly <- function(x) suppressMessages(suppressWarnings(x))
as_table <- function(m) data.frame(
  library_sample_name = rep(rownames(m), ncol(m)),
  target_name = rep(colnames(m), each = nrow(m)), reads = as.vector(m))

test_that("a reference gives the fit that stacking by hand gives", {
  s <- two_sets()
  lab <- stats::setNames(rep(c("mine", "theirs"), c(nrow(s$own), nrow(s$ref))),
                         c(rownames(s$own), rownames(s$ref)))
  hand <- quietly(microhap_cnv(rbind(s$own, s$ref), s$panel, batch = lab,
                               exclude_loci = "GOI")$call("GOI"))
  cnv  <- fit_ref(s)
  out  <- quietly(cnv$call("GOI"))
  hand <- hand[hand$specimen_name %in% rownames(s$own), ]
  cols <- setdiff(names(out), "batch")
  expect_equal(as.data.frame(out[cols]), as.data.frame(hand[cols]))
  expect_false(cnv$get_batches()$inferred)
})

test_that("results cover your samples unless the reference is asked for", {
  s <- two_sets(); cnv <- fit_ref(s); mine <- rownames(s$own)
  expect_setequal(quietly(cnv$call("GOI"))$specimen_name, mine)
  expect_equal(rownames(cnv$get_coverage()), mine)
  expect_equal(rownames(cnv$get_ratios()), mine)
  expect_equal(names(cnv$get_batches()$batch), mine)
  expect_equal(cnv$get_qc()$samples$specimen_name, mine)
  seg <- quietly(cnv$call_segment(c("tt01", "tt02")))
  expect_setequal(seg$specimen_name, mine)

  every <- quietly(cnv$call("GOI", include_reference = TRUE))
  expect_equal(nrow(every), nrow(s$own) + nrow(s$ref))
  expect_setequal(every$specimen_name[every$set == "samples"], mine)
  expect_equal(nrow(cnv$get_coverage(include_reference = TRUE)), nrow(every))
  expect_equal(table(cnv$get_qc(include_reference = TRUE)$samples$set)[["reference"]],
               nrow(s$ref))
  seg <- quietly(cnv$call_segment(c("tt01", "tt02"), include_reference = TRUE))
  expect_setequal(seg$specimen_name[seg$set == "samples"], mine)
  expect_output(print(cnv), paste0("coverage: ", nrow(s$own), " samples"))
  expect_output(print(cnv), paste0("reference samples: ", nrow(s$ref), " of"))
})

test_that("an allele table and a matrix are the same reference", {
  s <- two_sets()
  a <- quietly(fit_ref(s)$call("GOI"))
  b <- quietly(fit_ref(s, data = as_table(s$own), reference = as_table(s$ref))$call("GOI"))
  expect_equal(a, b[match(a$specimen_name, b$specimen_name), ])
})

test_that("a set too small to centre on itself is warned about", {
  s <- two_sets(20)
  expect_warning(cnv <- fit_ref(s), "samples \\(20\\).*mostly the reference")
  expect_no_warning(fit_ref(s, batch_min_n = 20))
  expect_no_warning(fit_ref(two_sets()))
  ## the samples are centred on everyone, as the warning says
  expect_true(all(is.finite(cnv$get_ratios())))
  ## and re-thresholding can bring it about
  big <- fit_ref(two_sets())
  floor <- sort(rowSums(two_sets()$own), decreasing = TRUE)[30]
  expect_warning(suppressMessages(
    big$set_qc(min_counts_per_sample = unname(floor))), "samples \\(30\\)")
})

test_that("batch labels are completed, and small ones are named", {
  s <- two_sets()
  b <- stats::setNames(rep(c("run1", "reference"), c(80, nrow(s$own) - 80)),
                       rownames(s$own))
  expect_warning(cnv <- fit_ref(s, batch = b), "reference \\([0-9]+\\).*Leave out `batch`")
  got <- cnv$get_batches(include_reference = TRUE)$batch
  expect_equal(got[rownames(s$own)], b)
  ## the reference keeps a label of its own even when one of yours takes the name
  expect_equal(unique(unname(got[rownames(s$ref)])), "reference.1")
  expect_error(fit_ref(s, batch = b[-(1:3)]), "no label for 3 of your")
  both <- c(b, stats::setNames(rep(c("r1", "r2"), length.out = nrow(s$ref)), rownames(s$ref)))
  cnv <- suppressWarnings(fit_ref(s, batch = both))
  expect_setequal(unique(cnv$get_batches(include_reference = TRUE)$batch),
                  c("run1", "reference", "r1", "r2"))
})

test_that("a target failing only in your samples is dropped, not hidden", {
  s <- two_sets()
  s$own[1:60, "nt001"] <- 0
  expect_gt(mean(rbind(s$own, s$ref)[, "nt001"] > 0), 0.80)
  s$own[, "nt002"] <- s$own[, "nt002"] * rep(c(0, 1, 1, 1), length.out = nrow(s$own))
  ## 75% of yours but over 90% of everyone: passes only if judged together
  expect_gt(mean(rbind(s$own, s$ref)[, "nt002"] > 0), 0.90)
  cnv <- fit_ref(s)
  q <- cnv$get_qc()$targets
  expect_false(any(c("nt001", "nt002") %in% colnames(cnv$get_coverage())))
  expect_lt(q$frac_samples[q$target_name == "nt002"], 0.85)
  expect_gt(q$frac_reference[q$target_name == "nt002"], 0.95)
  expect_false("frac_reference" %in% names(example_cnv()$get_qc()$targets))
})

test_that("deletions are judged on your samples alone", {
  s <- two_sets()
  cnv <- fit_ref(s)
  nt <- cnv$get_norm_targets()
  d <- quietly(cnv$call_deletion("tt01"))
  alone <- quietly(call_deletion(s$own, "tt01", nt, panel = cnv_panel(s$panel)))
  expect_equal(d$specimen_name, rownames(s$own))
  expect_equal(d$expected_at_worst, alone$expected_at_worst)
  expect_equal(attr(d, "fpr"), attr(alone, "fpr"))
})

test_that("a reciprocal summary counts your samples only", {
  s <- two_sets()
  hit <- rownames(s$ref)[1:20]
  s$ref[hit, "tt01"] <- s$ref[hit, "tt01"] * 3; s$ref[hit, "tt02"] <- 0
  mine <- rownames(s$own)[1:4]
  s$own[mine, "tt01"] <- s$own[mine, "tt01"] * 3; s$own[mine, "tt02"] <- 0
  r <- quietly(fit_ref(s)$reciprocal("tt01", "tt02"))
  expect_equal(nrow(r), nrow(s$own))
  expect_equal(attr(r, "summary")$n_both, sum(r$is_event))
  ## 4 losses planted here against 20 in the reference
  expect_equal(attr(r, "summary")$n_loss, 4L)
  expect_setequal(r$specimen_name[r$loss], mine)
})

test_that("sets that cannot be stacked are refused, and losses are named", {
  s <- two_sets()
  expect_error(fit_ref(s, reference = rbind(s$ref, s$own[1:2, ])), "2 sample name")
  other <- s$ref; colnames(other) <- paste0("x", colnames(other))
  expect_error(fit_ref(s, reference = other), "no target in common")
  expect_warning(cnv <- fit_ref(s, reference = s$ref[, colnames(s$ref) != "tt01"]),
                 "not in `reference`.*tt01")
  expect_error(suppressMessages(cnv$call("tt01")), "missing from `reference`")
  expect_warning(cnv <- fit_ref(s, reference = s$ref * 0), "No reference sample passes QC")
  expect_error(cnv$call("GOI"), "No reference sample passes QC")
})

test_that("a cnv object as reference brings its batches and its sample QC", {
  s <- two_sets()
  rb  <- planted_cohort(0.05)$batch[rownames(s$ref)]
  bad <- rownames(s$ref)[1:3]
  ref <- s$ref; ref[bad, ] <- round(ref[bad, ] / 500)      # too shallow for QC
  big <- suppressMessages(microhap_cnv(ref, s$panel, batch = rb, exclude_loci = "GOI"))
  cnv <- fit_ref(s, reference = big)
  got <- cnv$get_batches(include_reference = TRUE)$batch
  ok  <- setdiff(rownames(ref), bad)
  expect_setequal(names(got), c(rownames(s$own), ok))
  expect_equal(got[ok], stats::setNames(paste0("reference:", rb[ok]), ok))
  expect_equal(unique(unname(cnv$get_batches()$batch)), "samples")

  ## the same fit as labelling the table by hand
  both <- c(stats::setNames(rep("samples", nrow(s$own)), rownames(s$own)), rb[ok])
  hand <- quietly(fit_ref(s, reference = ref[ok, ], batch = both)$call("GOI"))
  expect_equal(quietly(cnv$call("GOI")), hand)
})

test_that("a cnv object without recorded batches brings the ones it infers", {
  s <- two_sets()
  big <- suppressMessages(microhap_cnv(s$ref, s$panel, exclude_loci = "GOI", auto_k_max = 5))
  cnv <- fit_ref(s, reference = big)
  own <- big$get_batches()
  expect_true(own$inferred)
  got <- cnv$get_batches(include_reference = TRUE)$batch[names(own$batch)]
  expect_equal(unname(got), unname(paste0("reference:", own$batch)))
})

test_that("a cnv object restores targets its own exclude_loci lost", {
  ## 60% coverage fails the panel's bar and passes the one for exclude_loci
  s <- two_sets()
  s$ref[seq_len(round(0.4 * nrow(s$ref))), "tt01"] <- 0
  big <- quietly(microhap_cnv(s$ref, s$panel, exclude_loci = "nt001",
                              batch = stats::setNames(rep("a", nrow(s$ref)), rownames(s$ref))))
  expect_false("tt01" %in% colnames(big$get_coverage()))
  expect_true("tt01" %in% colnames(fit_ref(s, reference = big)$get_coverage()))
})
