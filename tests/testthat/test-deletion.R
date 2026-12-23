## A weak probe is not just a low-yield one: real ones are low yield *and*
## heavily overdispersed, and it is the combination that makes a zero
## uninformative. t01 is the probe under test.
sim_counts <- function(n = 600, p = 40, seed = 1, weak = TRUE) {
  set.seed(seed)
  sf  <- stats::rlnorm(n, 0, 0.4)
  eff <- c(if (weak) 12 else 400, 500, 800, stats::runif(p - 3, 200, 900))
  sz  <- c(if (weak) 0.4 else 4, rep(4, p - 1))
  m <- vapply(seq_len(p), function(j)
    stats::rnbinom(n, mu = sf * eff[j], size = sz[j]), numeric(n))
  dimnames(m) <- list(sprintf("s%03d", seq_len(n)), sprintf("t%02d", seq_len(p)))
  m
}

test_that("dropout_power gates on expected counts, not on the fitted model", {
  m <- sim_counts(weak = TRUE)
  # left to itself it does not second-guess the probe: the gate is the caller's
  # to set, because only a calibration curve knows what "enough" is here
  expect_gt(mean(dropout_power(m, "t01", setdiff(colnames(m), "t01"))$callable), 0.9)
  # given a floor, a probe yielding ~12 counts cannot clear it at any depth
  dp <- dropout_power(m, "t01", setdiff(colnames(m), "t01"), min_expected = 200)
  expect_equal(sum(dp$callable), 0L)
  expect_lt(attr(dp, "probes")$mu_per_sf, 50)
})

test_that("dropout_power calls a strong probe callable for nearly every sample", {
  m <- sim_counts(weak = FALSE)
  dp <- dropout_power(m, "t01", setdiff(colnames(m), "t01"))
  expect_gt(mean(dp$callable), 0.9)
  expect_equal(sum(dp$is_deleted), 0L)     # nothing was deleted
})

test_that("dropout_power finds a planted deletion", {
  m <- sim_counts(weak = FALSE)
  set.seed(31)
  del <- sample(rownames(m), 60)
  m[del, "t01"] <- 0L
  dp <- dropout_power(m, "t01", setdiff(colnames(m), "t01"))
  found <- dp$specimen_name[dp$is_deleted]
  expect_gt(length(intersect(found, del)) / length(del), 0.8)
  expect_length(setdiff(found, del), 0L)
})

test_that("the sample-dropout gate rejects globally poor samples", {
  m <- sim_counts(weak = FALSE)
  bad <- rownames(m)[1:50]
  m[bad, ] <- 0L                            # failed wells
  m[bad, 2:5] <- 5L                         # a few stray counts
  dp <- dropout_power(m, "t01", setdiff(colnames(m), "t01"))
  expect_false(any(dp$callable[dp$specimen_name %in% bad]))
  expect_length(intersect(dp$specimen_name[dp$is_deleted], bad), 0L)
})

test_that("every probe has a veto over the locus", {
  m <- sim_counts(weak = TRUE)
  strong <- dropout_power(m, c("t02", "t03"), setdiff(colnames(m), c("t02", "t03")),
                          min_expected = 100)
  mixed  <- dropout_power(m, c("t01", "t02", "t03"),
                          setdiff(colnames(m), c("t01", "t02", "t03")),
                          min_expected = 100)
  expect_gt(mean(strong$callable), 0.9)
  expect_lt(mean(mixed$callable), mean(strong$callable))
})

test_that("dropout_power reports the excess of observed zeros over the model", {
  m <- sim_counts(weak = FALSE)
  m[sample(nrow(m), 100), "t01"] <- 0L      # dropout the model cannot predict
  pt <- attr(dropout_power(m, "t01", setdiff(colnames(m), "t01")), "probes")
  expect_gt(pt$excess, 10)
})

test_that("dropout_power will not let the locus normalise itself", {
  m <- sim_counts()
  expect_error(dropout_power(m, "t01", colnames(m)), "normalise itself")
})

test_that("deletion_floor reports a rate per control locus", {
  m <- sim_counts(weak = FALSE)
  fl <- deletion_floor(m, list(a = "t02", b = "t03"), setdiff(colnames(m), c("t02", "t03")))
  expect_equal(nrow(fl), 2L)
  expect_true(all(fl$zero_rate >= 0 & fl$zero_rate <= 1))
})

test_that("dropout_sensitivity separates a real deletion from dropout", {
  nt <- function(m, p) setdiff(colnames(m), p)
  # (a) a real deletion: independent of sample quality
  m1 <- sim_counts(weak = FALSE, seed = 2)
  m1[sample(rownames(m1), 60), "t01"] <- 0L
  s1 <- dropout_sensitivity(m1, "t01", list(c = "t02"), nt(m1, c("t01", "t02")))
  # (b) dropout: concentrated in samples that are poor across the panel
  m2 <- sim_counts(weak = FALSE, seed = 2)
  poor <- order(rowSums(m2))[1:60]
  m2[poor, ] <- matrix(stats::rbinom(60 * ncol(m2), 1, 0.5), 60) * m2[poor, ]
  m2[poor, "t01"] <- 0L
  s2 <- dropout_sensitivity(m2, "t01", list(c = "t02"), nt(m2, c("t01", "t02")))
  # the real deletion survives tightening; the artefact does not
  hold <- s1$rate[s1$gate == 0.01] / s1$rate[s1$gate == 0.5]
  fall <- s2$rate[s2$gate == 0.01] / s2$rate[s2$gate == 0.5]
  expect_gt(hold, fall)
})
