#' Example microhaplotype panel coverage
#'
#' A small, anonymised coverage dataset for trying the package out and for its
#' tests. It is a heavily reduced amplicon panel run: 400 samples over 67
#' targets, with two adjacent loci that a duplication spans.
#'
#' @format A list of four elements.
#' \describe{
#'   \item{counts}{Tibble, one row per sample x target: `specimen_name`,
#'     `target_name`, `reads`.}
#'   \item{panel}{Tibble of target annotation ready for [cnv_panel()]:
#'     `target_name`, `gene_id`, `chrom`, `start`, `end`, `qc_soft`, `qc_reason`.
#'     Four targets carry a tandem repeat and are marked soft-QC.}
#'   \item{batch}{Named character vector of batch labels, one per sample.}
#'   \item{truth}{Named logical vector, one per sample: whether independent
#'     evidence supports a duplication. Use it to score a rule, not to build
#'     one.}
#' }
#'
#' @section The two loci:
#' `geneA` is densely tiled (6 probes over ~2.3 kb) and `geneB` is a single
#' probe ~27 kb away. Both sit inside the same amplified segment, so both must
#' be given to `exclude_loci`. This is the configuration the package is built
#' for, and the fixture reproduces its central lesson: neither locus is
#' convincing alone -- `geneA` because its probes vary in quality, `geneB`
#' because one probe cannot corroborate itself -- while requiring both raises
#' precision substantially.
#'
#' One `geneA` probe has roughly seven times the panel's typical dispersion. It
#' is left in deliberately, so that `$profile_probes()` and the unstable-probe
#' warning have something to find.
#'
#' @section What this data is not:
#' A downsampled fixture, not a study. Specific things not to read into it:
#'
#' \itemize{
#'   \item **Prevalence is inflated by construction** (~8%). Positives were
#'     kept preferentially so that a conjunction has something to work on.
#'   \item **Power is lower than the source data.** 60 normalisation targets
#'     instead of several hundred leaves `dup_sep` around 4 rather than 6, so
#'     `geneA` does not clear the callability bar here. That makes it a better
#'     teaching example and a worse panel.
#'   \item **Nothing is identifiable.** Sample and target names are generated,
#'     coordinates are shifted onto a fictional contig, counts are thinned, and
#'     no metadata beyond batch is carried. Distances, dispersion and depth
#'     structure are preserved because the method depends on them; provenance is
#'     not.
#' }
#'
#' Because the panel is small, the default per-sample QC thresholds are too
#' strict for it -- pass `min_targets_per_sample = 40` and
#' `min_counts_per_sample = 500`, and a smaller `n_svd`.
#'
#' @examples
#' cnv <- microhap_cnv(
#'   cnv_example$counts, cnv_example$panel,
#'   counts_col = "reads", sample_col = "specimen_name", target_col = "target_name",
#'   batch = cnv_example$batch, exclude_loci = c("geneA", "geneB"),
#'   min_targets_per_sample = 40, min_counts_per_sample = 500, n_svd = 4)
#' cnv$profile_probes("geneB")
"cnv_example"
