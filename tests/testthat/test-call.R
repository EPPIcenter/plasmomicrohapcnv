test_that("z_for_locus keeps z_call when there is headroom", {
  expect_equal(z_for_locus(dup_sep = 8, z_call = 4, min_headroom = 1.5), 4)
})

test_that("z_for_locus falls back to the midpoint when there is not", {
  # 4 is not <= 5 - 1.5, so it cannot be used coherently
  expect_equal(z_for_locus(dup_sep = 5, z_call = 4, min_headroom = 1.5), 2.5)
})

test_that("z_for_locus never returns a threshold at or above dup_sep", {
  ds <- seq(1, 10, by = 0.25)
  z <- z_for_locus(ds, z_call = 4)
  expect_true(all(z < ds))
})

test_that("the default rule is the midpoint, capped at z_call", {
  expect_equal(z_for_locus(c(4, 6, 7.9, 8, 12), z_call = 4), c(2, 3, 3.95, 4, 4))
})

test_that("the default rule has no jump where the headroom rule switches", {
  # The headroom rule jumps from the midpoint to z_call at z_call + min_headroom.
  # There a locus whose null tightens got a *higher* threshold in log2 units.
  ds <- seq(3, 12, by = 0.01)
  z <- z_for_locus(ds, z_call = 4)
  expect_lt(max(abs(diff(z))), 0.01)                  # continuous
  expect_true(all(diff(z) >= 0))                      # never falls as dup_sep rises
  expect_true(all(diff(z / ds) <= 1e-12))             # threshold / dup_l2r never rises
  zh <- z_for_locus(ds, z_call = 4, min_headroom = 1.5, rule = "headroom")
  expect_gt(max(diff(zh / ds)), 0.1)                  # the old rule does jump
})

test_that("rule = 'headroom' reproduces the development rule exactly", {
  ds <- c(3, 5, 5.49, 5.5, 5.51, 7, 8, 10)
  expect_equal(z_for_locus(ds, z_call = 4, min_headroom = 1.5, rule = "headroom"),
               ifelse(4 <= ds - 1.5, 4, ds / 2))
})

test_that("threshold_rule reaches the locus threshold through $call()", {
  # z_call 2.5 with no headroom requirement separates the two rules on the
  # fixture, whose pooled dup_sep is about 2.8: the headroom rule can use 2.5,
  # the midpoint rule cannot exceed dup_sep / 2.
  fit <- function(rule) quiet_call(microhap_cnv(
    cnv_example$counts, cnv_example$panel,
    counts_col = "reads", sample_col = "specimen_name", target_col = "target_name",
    batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"),
    min_targets_per_sample = 40, min_counts_per_sample = 500, n_svd = 4,
    z_call = 2.5, min_headroom = 0, threshold_rule = rule), "geneA")
  mid <- fit("midpoint"); hdr <- fit("headroom")
  ds <- 0.9 / stats::mad(mid$l2r)
  expect_equal(mid$z_used[1], min(2.5, ds / 2))
  expect_equal(hdr$z_used[1], 2.5)
  expect_equal(mid$l2r, hdr$l2r)                      # only the threshold differs
})

test_that("call_threshold applies the fallback rather than the raw z_call", {
  set.seed(1)
  v <- stats::setNames(stats::rnorm(500, sd = 0.3), sprintf("s%03d", 1:500))
  # null sd 0.3 against dup_l2r 0.9 gives dup_sep 3, far too little headroom
  th <- call_threshold(v, names(v), z_call = 4, dup_l2r = 0.9)
  expect_lt(th$z_used, 4)
  expect_lt(th$threshold, 0.9)
  expect_true(grepl("midpoint", th$status))
})

test_that("call_threshold reports an empirical false-positive rate", {
  set.seed(1)
  v <- stats::setNames(stats::rnorm(2000, sd = 0.1), sprintf("s%04d", 1:2000))
  th <- call_threshold(v, names(v), z_call = 4, dup_l2r = 0.9)
  expect_equal(th$z_used, 4)          # dup_sep is ~9 here, plenty of headroom
  expect_lt(th$empirical_fpr, 0.01)
})

test_that("depth_null interpolates and is monotone in the right direction", {
  set.seed(2)
  n <- 2000
  depth <- stats::setNames(round(10^stats::runif(n, 2.5, 4.5)), sprintf("s%04d", 1:n))
  # noise shrinks with depth, which is the whole point of stratifying
  score <- tibble::tibble(specimen_name = names(depth),
                          l2r = stats::rnorm(n, 0, 1 / sqrt(depth / 100)))
  dn <- depth_null(score, depth, names(depth), n_bin = 10)
  expect_gt(dn$sd(2.5), dn$sd(4.5))
  expect_true(is.finite(dn$med(3.5)))
})

test_that("probe_summary orders probes by power and flags dispersion", {
  cnv <- example_cnv()
  ps <- cnv$profile_probes("geneA")
  expect_true(all(diff(ps$dup_sep) <= 0))            # sorted, best first
  expect_true(max(ps$dispersion_vs_panel) > 3)       # the planted bad probe
  expect_true(all(ps$z_used < ps$dup_sep))           # thresholds stay coherent
})

test_that("flag_unstable_probes finds the outlier and not the rest", {
  cnv <- example_cnv()
  pr <- cnv_example$panel$target_name[cnv_example$panel$gene_id == "geneA"]
  fl <- flag_unstable_probes(cnv$get_ratios(), intersect(pr, colnames(cnv$get_ratios())),
                             rownames(cnv$get_ratios()), cnv$get_norm_targets(),
                             max_ratio = 5)
  expect_equal(sum(fl$FLAG_unstable), 1L)
})
