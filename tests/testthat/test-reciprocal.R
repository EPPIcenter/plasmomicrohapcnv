## size = 50 matches the well-behaved probes on a real panel. At size = 8 the
## per-probe log2 SD is ~0.5, so even a correct one-copy gain sits only 2.5 SDs
## out and is rightly uncallable -- an under-powered simulation, not a bug.
sim_recip <- function(n = 800, p = 60, n_event = 40, seed = 1) {
  set.seed(seed)
  sf  <- stats::rlnorm(n, 0, 0.3)
  eff <- stats::runif(p, 400, 1200)
  m <- vapply(seq_len(p), function(j)
    stats::rnbinom(n, mu = sf * eff[j], size = 50), numeric(n))
  dimnames(m) <- list(sprintf("s%03d", seq_len(n)), sprintf("t%02d", seq_len(p)))
  up <- c("t01", "t02", "t03"); down <- c("t04", "t05", "t06")
  ev <- sample(rownames(m), n_event)
  m[ev, up]   <- round(m[ev, up] * 2)     # one extra copy
  m[ev, down] <- 0L                       # lost
  list(m = m, up = up, down = down, event = ev,
       nt = setdiff(colnames(m), c(up, down)))
}

test_that("reciprocal_signal recovers a planted event", {
  d <- sim_recip()
  r <- reciprocal_signal(d$m, d$up, d$down, d$nt, n_svd = 3,
                         batch = stats::setNames(rep("B1", nrow(d$m)), rownames(d$m)))
  found <- r$specimen_name[r$is_event]
  expect_gt(length(intersect(found, d$event)) / length(d$event), 0.9)
  expect_lt(length(setdiff(found, d$event)), 5L)
})

test_that("the gain side lands where an extra copy predicts", {
  d <- sim_recip()
  r <- reciprocal_signal(d$m, d$up, d$down, d$nt, n_svd = 3,
                         batch = stats::setNames(rep("B1", nrow(d$m)), rownames(d$m)))
  s <- attr(r, "summary")
  expect_equal(s$median_l2_up, 1, tolerance = 0.15)
  expect_gt(mean(r$verified_by_gain[r$is_event]), 0.85)
})

test_that("the null is not inflated by the events being sought", {
  # regression: a plain MAD over all samples let 9% prevalence push a genuine
  # one-copy gain down to z = 2.3, so nothing was called
  d <- sim_recip(n_event = 70, seed = 7)
  r <- reciprocal_signal(d$m, d$up, d$down, d$nt, n_svd = 3,
                         batch = stats::setNames(rep("B1", nrow(d$m)), rownames(d$m)))
  expect_gt(sum(r$is_event) / length(d$event), 0.85)
  expect_gt(stats::median(r$z_up[r$specimen_name %in% d$event]), 4)
})

test_that("requiring both sides beats either alone", {
  # gain without loss: an unrelated duplication at the up locus
  d <- sim_recip(n_event = 30, seed = 3)
  set.seed(43)
  extra <- sample(setdiff(rownames(d$m), d$event), 40)
  d$m[extra, d$up] <- round(d$m[extra, d$up] * 2)
  r <- reciprocal_signal(d$m, d$up, d$down, d$nt, n_svd = 3,
                         batch = stats::setNames(rep("B1", nrow(d$m)), rownames(d$m)))
  ppv <- function(f) sum(r$specimen_name[f] %in% d$event) / max(1L, sum(f))
  expect_gt(ppv(r$is_event), ppv(r$gain))
  expect_gt(attr(r, "summary")$enrichment, 5)
})

test_that("a globally failed sample is not called from the loss side alone", {
  d <- sim_recip(n_event = 20, seed = 5)
  set.seed(41)
  bad <- sample(setdiff(rownames(d$m), d$event), 30)
  d$m[bad, ] <- 0L                       # nothing amplified at all
  r <- reciprocal_signal(d$m, d$up, d$down, d$nt, n_svd = 3,
                         batch = stats::setNames(rep("B1", nrow(d$m)), rownames(d$m)))
  expect_length(intersect(r$specimen_name[r$is_event], bad), 0L)
  expect_true(all(r$sample_dropout[r$specimen_name %in% bad] > 0.5))
})

test_that("reciprocal_signal will not let the event normalise itself", {
  d <- sim_recip()
  expect_warning(reciprocal_signal(d$m, d$up, d$down, colnames(d$m),
                                   batch = stats::setNames(rep("B1", nrow(d$m)),
                                                           rownames(d$m))),
                 "normalise itself")
})

test_that("the thresholds are compared against the arguments, not the columns", {
  # regression: tibble() evaluates in order, so `gain = z >= z_up` inside it
  # compared the new z_up column with itself and called every sample
  d <- sim_recip()
  r <- reciprocal_signal(d$m, d$up, d$down, d$nt, n_svd = 3,
                         batch = stats::setNames(rep("B1", nrow(d$m)), rownames(d$m)))
  expect_lt(sum(r$is_event), nrow(r) / 2)
  expect_equal(r$gain, r$z_up >= 4)
})

test_that("deletion_blind_spot finds the window a one-sided deletion hides in", {
  p <- cnv_panel(cnv_example$panel)
  bs <- deletion_blind_spot(p, "geneB")
  expect_equal(nrow(bs), 1L)
  expect_gt(bs$blind_window_bp, 0)
  expect_type(bs$detectable_only_by_locus_probes, "logical")
})

test_that("deletion_blind_spot reports probes beyond the locus when there are some", {
  p <- cnv_panel(cnv_example$panel)
  # geneA has the rest of its contig distal to it
  expect_gt(deletion_blind_spot(p, "geneA")$n_probes_beyond, 0)
  expect_false(deletion_blind_spot(p, "geneA")$detectable_only_by_locus_probes)
})
