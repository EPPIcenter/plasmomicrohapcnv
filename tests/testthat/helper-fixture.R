## One fitted object for the whole suite. Normalising is the slow part and it is
## deterministic, so building it once per session is safe.
##
## The panel is small, so the per-sample QC defaults would reject everything;
## the overrides here are the same ones ?cnv_example documents.
example_cnv <- local({
  cached <- NULL
  function() {
    if (is.null(cached))
      cached <<- microhap_cnv(
        cnv_example$counts, cnv_example$panel,
        counts_col = "reads", sample_col = "specimen_name", target_col = "target_name",
        batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"),
        min_targets_per_sample = 40, min_counts_per_sample = 500, n_svd = 4)
    cached
  }
})

## geneA carries a deliberately unstable probe, so calling it warns. Tests that
## are not about the warning should not have to care.
quiet_call <- function(cnv, ...) suppressWarnings(cnv$call(...))
