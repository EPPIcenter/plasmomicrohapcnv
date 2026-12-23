#' MicrohapCNV
#'
#' An R6 class for calling gene-level copy number from microhaplotype panel
#' coverage. The class carries the mapping of your data columns and the panel
#' annotation, so they only have to be supplied once.
#'
#' The pipeline is: build a sample x target coverage matrix from an allele table,
#' normalise it (size factors, per-target centering within batch, latent-factor
#' removal, negative-binomial weights), then score and call a locus against a
#' depth-stratified null.
#'
#' Methods that transform state (`build_coverage()`, `normalize()`) mutate the
#' object and return it invisibly, so they can be chained; `get_*()` and `call()`
#' return data. Each stage runs the one before it if needed, so `$call()` on a
#' fresh object does the whole pipeline.
#'
#' Three things about this method are easy to get wrong and are worth stating
#' plainly:
#'
#' \describe{
#'   \item{The exclusion set}{`norm_targets` must exclude the locus under test,
#'     **the entire amplified segment it sits in**, and any other
#'     copy-number-variable locus in the population. Probes inside a duplication
#'     that are left in the normalisation set help normalise away the signal
#'     being measured.}
#'   \item{Screen probes before pooling}{Per-probe dispersion spans a large
#'     range. Averaging an outlier probe into a locus score does not dilute it,
#'     it dominates. `$profile_probes()` reports this; `$call()` warns.}
#'   \item{Callability}{A locus the assay cannot resolve is reported as
#'     `not_callable` rather than called either way, and such samples belong in
#'     neither the numerator nor the denominator of a prevalence.}
#' }
#'
#' @section Prevalence:
#' By default every QC-passing sample defines one copy. That is right while the
#' event is rare and degrades as it stops being rare, because the carriers are
#' inside the null they are being measured against. On simulations matched to
#' the panels this package was developed against (`dup_sep` 6.4 at baseline):
#'
#' \tabular{ll}{
#'   prevalence \tab what happens \cr
#'   up to 20%  \tab no material effect; callability above 95% \cr
#'   25 to 45%  \tab the null widens, `dup_sep` falls below `min_sep`, and
#'                   callability collapses -- **calls that survive stay correct** \cr
#'   45 to 70%  \tab essentially nothing is callable \cr
#'   above 70%  \tab the null anchors on the carriers and calls **invert**:
#'                   callability returns and every carrier reads `no_dup`
#' }
#'
#' Only the last regime is dangerous, and `$call()` warns on it: the ranking of
#' samples is undamaged at every prevalence (AUC stayed at 1.00 throughout), so
#' what fails is the calibration of the null, not the measurement. Two ways out,
#' both of which restore calling well past 50%:
#'
#' \describe{
#'   \item{`ref_neg`}{Known negatives, given at construction. Size the set **per
#'     batch**: fewer than `batch_min_n` negatives in a batch silently drops that
#'     batch's target-by-batch correction, which costs more than the small sample
#'     size does.}
#'   \item{`null_mode = "mixture"`}{No external information needed.
#'     [locus_mixture()] splits the locus score in two and the fit is re-anchored
#'     on the lower component. On the same simulations this recovered planted
#'     prevalence to within 0.01 from 5% to 80%.}
#' }
#'
#' Column defaults follow the [Portable Microhaplotype Object
#' (PMO)](https://plasmogenepi.github.io/PMO_Docs/) convention.
#'
#' @examples
#' \dontrun{
#' cnv <- microhap_cnv(allele_table, panel, counts_col = "reads",
#'                     exclude_loci = c("my_gene", "neighbouring_gene"))
#' cnv$profile_probes("my_gene")          # always look before calling
#' cnv$call("my_gene")
#' cnv$call_segment(c("my_gene", "neighbouring_gene"))
#' }
#'
# The Rd topic is named -class so its file does not collide with
# microhap_cnv()'s on case-insensitive filesystems.
#' @rdname MicrohapCNV-class
#' @export
MicrohapCNV <- R6::R6Class(
  "MicrohapCNV",
  public = list(

    #' @field params Named list of tuning parameters; see [microhap_cnv()].
    params = NULL,

    #' @description Create a new MicrohapCNV.
    #' @param data Allele table, one row per (sample, target, haplotype), or a
    #'   pre-built sample x target count matrix.
    #' @param panel A [cnv_panel()], or anything it accepts. Targets failing
    #'   hard QC are dropped everywhere; targets failing soft QC are dropped from
    #'   normalisation and batch clustering but remain callable.
    #' @param counts_col Column holding the counts (`"reads"`, or a UMI column).
    #' @param sample_col,target_col Column names for sample and target.
    #' @param batch Named vector of batch labels, or `NULL` to infer them.
    #' @param exclude_loci Loci that must never contribute to normalisation,
    #'   beyond the locus under test. Give the **whole segment** and every other
    #'   known copy-number-variable locus. Any mix of gene ids, target names and
    #'   regions (`"chrom:start-end"`, or a data frame of `chrom`/`start`/`end`)
    #'   is accepted; see [resolve_locus()]. An unannotated target is named by
    #'   its target name. Excluded targets also get the relaxed
    #'   `goi_min_sample_frac` target QC. Entries matching nothing are warned
    #'   about.
    #' @param ref_neg Sample names known **not** to carry the event: the samples
    #'   that define one copy. `NULL` (the default) uses every QC-passing
    #'   sample, which is right at low prevalence and wrong once a sizeable
    #'   fraction of the cohort carries the event. See the *Prevalence* section.
    #' @param ... Tuning parameters overriding the defaults.
    initialize = function(data, panel,
                          counts_col = "reads",
                          sample_col = "library_sample_name",
                          target_col = "target_name",
                          batch = NULL,
                          exclude_loci = character(),
                          ref_neg = NULL,
                          ...) {
      private$panel <- if (inherits(panel, "cnv_panel")) panel else cnv_panel(panel)
      private$cols       <- list(sample = sample_col, target = target_col,
                                 counts = counts_col)
      private$batch_in   <- batch
      private$exclude    <- exclude_loci
      private$ref_neg_in <- ref_neg
      self$params <- utils::modifyList(default_cnv_params(), list(...))
      if (is.matrix(data)) private$cov <- data else private$raw <- data
      invisible(self)
    },

    #' @description Build the sample x target coverage matrix.
    #' @return The object, invisibly.
    build_coverage = function() {
      if (private$built) return(invisible(self))
      if (!is.null(private$cov)) {          # a matrix was supplied directly
        private$built <- TRUE; private$qc(); return(invisible(self))
      }
      d <- private$raw; cl <- private$cols
      key <- paste(d[[cl$sample]], d[[cl$target]], sep = "\r")
      # counts are per sample x target; de-duplicate rather than sum when the
      # column is already a per-target total, otherwise sum over haplotypes
      agg <- stats::aggregate(list(n = d[[cl$counts]]),
                              by = list(s = d[[cl$sample]], t = d[[cl$target]]),
                              FUN = if (isTRUE(self$params$counts_are_totals))
                                function(x) x[1] else sum)
      m <- tapply(agg$n, list(agg$s, agg$t), identity)
      m[is.na(m)] <- 0                      # absent means dropout, not missing
      private$cov <- m
      private$built <- TRUE
      ## Sample and target QC is part of building the analysis matrix, not part
      ## of normalising it. Doing it here keeps get_coverage() the same matrix
      ## whether or not normalize() has run.
      private$qc()
      invisible(self)
    },

    #' @description Normalise coverage and fit the dispersion model.
    #' @return The object, invisibly.
    normalize = function() {
      if (!is.null(private$fit)) return(invisible(self))
      self$build_coverage()             # includes QC
      p <- self$params
      m   <- private$cov
      nt  <- private$norm_targets()
      ref <- private$ref_samples
      ## Size factors and the SVD basis are fitted on normalisation targets,
      ## which exclude the locus under test, so they are unaffected by how
      ## prevalent the event is and are best estimated on every sample. Only
      ## the quantities that define one copy take the negative set.
      private$sfn <- size_factor_normalize(m, nt, ref, p$pseudocount)
      raw <- center_on_reference(private$sfn$C, ref)$R
      b <- private$batch_in
      if (is.null(b)) {
        b <- infer_batches(raw, nt, p$auto_n_pc, p$auto_min_n, p$auto_k_max,
                           p$auto_stable_frac)
        private$inferred <- TRUE
      }
      private$batch <- b
      private$check_ref_neg()
      private$fit <- c(private$compute_fit(private$ref_neg()),
                       list(R_raw = raw))
      invisible(self)
    },

    #' @description Per-probe power and stability for one locus.
    #'
    #'   The summary is computed against the same null `$call()` would use, so
    #'   a probe screen built on it agrees with the call. Under a cohort null at
    #'   high prevalence the carriers inflate every probe's dispersion together,
    #'   and a screen on that null drops the probes that measure the event;
    #'   `null_mode = "mixture"` or known negatives avoid it here as they do in
    #'   the call.
    #' @param locus Gene id(s), target name(s) or region(s); see [resolve_locus()].
    #' @param null_mode As in `$call()`. Defaults to the parameter set.
    #' @param dup_l2r As in `$call()`. Defaults to the parameter set.
    #' @return A tibble; see [probe_summary()]. Carries `"null_mode"` and
    #'   `"n_null"` attributes, as `$call()` does.
    profile_probes = function(locus, null_mode = NULL, dup_l2r = NULL) {
      self$normalize()
      p  <- self$params
      dl <- if (is.null(dup_l2r)) p$dup_l2r else dup_l2r
      nm <- private$null_mode(null_mode)
      nl <- private$locus_null(private$probes(locus), nm, dl)
      out <- probe_summary(nl$fit$R, nl$pr, nl$rn, private$cov,
                           nl$fit$norm_targets, dl, p$z_call, p$min_sep,
                           p$min_headroom, p$threshold_rule)
      attr(out, "null_mode") <- nm
      attr(out, "n_null")    <- length(nl$rn)
      out
    },

    #' @description Call copy number at one locus.
    #'
    #'   Each sample is tested against both hypotheses rather than split at a
    #'   midpoint. Two distances are computed in null standard deviations at
    #'   the sample's own depth: `z`, how far it sits above one copy, and
    #'   `z_vs_dup`, how far it sits from the level one extra copy would
    #'   produce (`dup_l2r`). Then, for a callable sample:
    #'
    #'   * `dup` if `z >= z_call_lo` and `z_vs_dup > -z_below_dup`;
    #'   * `no_dup` if `z < z_call_lo` and `z_vs_dup <= -z_below_dup`;
    #'   * otherwise ambiguous, and left uncalled.
    #'
    #'   With the defaults (`z_call_lo = 3`, `z_below_dup = 2`) the two rules
    #'   meet exactly when `dup_sep` is 5. Below that a band of scores is
    #'   compatible with both one copy and two; above it a band is clear of one
    #'   copy but short of two. A sample in either band is ambiguous.
    #'
    #'   A sample is callable when `dup_sep >= min_sep` at its depth and at
    #'   least `min_probe_frac` of the locus's probes are covered. Samples that
    #'   are not callable, and ambiguous ones, have `cov_call = NA` and
    #'   `callable = FALSE`; `ambiguous` tells the two apart.
    #'
    #'   `above_threshold` is a separate test and uses a different parameter.
    #'   It compares the score with one cohort-wide threshold from
    #'   [call_threshold()], set by `z_call` and `threshold_rule`, and is
    #'   reported for every sample whether callable or not. It does not enter
    #'   `cov_call` or `is_dup`; `$call_segment()` is what combines it across
    #'   loci. See *Calling parameters* in [default_cnv_params()].
    #' @param locus Gene id(s), target name(s) or region(s); see [resolve_locus()].
    #' @param dup_l2r Log2 ratio a duplication produces; defaults to the
    #'   parameter set.
    #' @param null_mode Which samples define one copy at this locus.
    #'   `"cohort"` uses the whole reference set, `"negatives"` the `ref_neg`
    #'   given to the constructor, `"mixture"` splits the locus score and
    #'   re-anchors on the lower component. Defaults to the parameter set.
    #' @return A tibble, one row per sample, carrying a `"mixture"` attribute
    #'   with the prevalence estimate and a `"null_mode"` attribute recording
    #'   which null was used.
    call = function(locus, dup_l2r = NULL, null_mode = NULL) {
      self$normalize()
      p  <- self$params
      dl <- if (is.null(dup_l2r)) p$dup_l2r else dup_l2r
      nm <- private$null_mode(null_mode)
      nl <- private$locus_null(private$probes(locus), nm, dl)
      pr <- nl$pr; fit <- nl$fit; rn <- nl$rn; sc <- nl$sc; mx <- nl$mx
      elig <- nl$elig; n_up <- nl$n_up; n_req <- nl$n_req
      ## Screened against the fit that is actually used. Run before the mixture
      ## re-anchoring it fires on every probe at a high-prevalence locus, because
      ## a contaminated null inflates the dispersion of all of them at once --
      ## which is a statement about the null, not about the probes.
      bad <- flag_unstable_probes(fit$R, pr, rn, fit$norm_targets,
                                  p$max_dispersion_ratio)
      if (any(bad$FLAG_unstable))
        warning(sum(bad$FLAG_unstable), " probe(s) at this locus exceed ",
                p$max_dispersion_ratio, "x the panel dispersion: ",
                paste(bad$probe[bad$FLAG_unstable], collapse = ", "),
                ". They are included; consider dropping them.", call. = FALSE)
      private$warn_prevalence(mx, nm, sc, rn, dl, elig)

      dep <- stats::setNames(rowSums(private$cov), rownames(private$cov))
      dn  <- depth_null(sc, dep, rn, p$depth_bins)
      ld  <- log10(pmax(dep[sc$specimen_name], 1))
      nc  <- dn$med(ld); ns <- dn$sd(ld)
      z    <- (sc$l2r - nc) / ns
      zvd  <- (sc$l2r - dl) / ns
      dsep <- (dl - nc) / ns
      callable <- is.finite(dsep) & dsep >= p$min_sep & n_up >= n_req
      ## Only once callability is known: the batch warning says calls in those
      ## batches cannot be trusted, and where nothing is callable there are no
      ## calls to distrust. On a real panel a locus pooled over a probe at 10x
      ## the panel dispersion flagged six batches while reporting zero callable
      ## samples -- three warnings for one problem, and the batch one was the
      ## least informative of them.
      if (any(callable))
        private$warn_batch_prevalence(sc, fit, pr, dl, elig, n_up)
      ## Threshold applied to every sample, regardless of callability. A locus
      ## below the standalone bar can still contribute to a conjunction, where
      ## the specificity comes from agreement rather than from the threshold —
      ## so `above_threshold` is reported separately from the gated `is_dup`.
      thr <- call_threshold(stats::setNames(sc$l2r, sc$specimen_name),
                            rn, p$z_call, dl, p$min_headroom,
                            p$threshold_rule)
      above <- sc$l2r > thr$threshold
      cc <- ifelse(!callable, NA_character_,
             ifelse(z >= p$z_call_lo & zvd > -p$z_below_dup, "dup",
             ifelse(z <  p$z_call_lo & zvd <= -p$z_below_dup, "no_dup", NA_character_)))
      out <- tibble::tibble(
        specimen_name = sc$specimen_name, locus = private$locus_name(locus),
        depth = unname(dep[sc$specimen_name]), n_probes = length(pr),
        n_probes_covered = unname(n_up),
        l2r = sc$l2r, null_centre = nc, null_sd = ns,
        z = z, z_vs_dup = zvd, dup_sep = dsep,
        above_threshold = above,
        threshold = thr$threshold, z_used = thr$z_used,
        ambiguous = callable & is.na(cc),
        cov_call = cc,
        is_dup = cc %in% "dup",
        callable = callable & !is.na(cc),
        batch = unname(private$batch[sc$specimen_name]))
      attr(out, "mixture")   <- mx
      attr(out, "null_mode") <- nm
      attr(out, "n_null")    <- length(rn)
      out
    },

    #' @description Call a segment, requiring agreement across its loci.
    #'
    #'   The single most effective specificity gain available: on the panels this
    #'   package was developed against, requiring two loci raised positive
    #'   predictive value roughly threefold at essentially unchanged
    #'   sensitivity. Because the conjunction supplies the specificity, each
    #'   locus may sit near its most sensitive setting.
    #' @param loci Two or more loci, as accepted by `call()`: a character
    #'   vector (one locus per element) or a list (each element one locus, in
    #'   any form [resolve_locus()] accepts). Names, where given, label the
    #'   per-locus columns; otherwise each locus's own label is used. Labels
    #'   must be distinct.
    #' @param dup_l2r Optional vector of per-locus duplication levels.
    #' @return A tibble with one column per locus plus the joint call.
    call_segment = function(loci, dup_l2r = NULL) {
      stopifnot(length(loci) >= 2)
      if (is.data.frame(loci))
        stop("Give call_segment() a list of loci, not a single region table.",
             call. = FALSE)
      nm <- vapply(loci, private$locus_name, character(1))
      if (!is.null(names(loci))) nm[nzchar(names(loci))] <- names(loci)[nzchar(names(loci))]
      ## Per-locus columns are named from these; a repeat would silently
      ## overwrite one locus's columns with another's.
      if (anyDuplicated(nm))
        stop("call_segment() needs a distinct name per locus; got ",
             paste(nm, collapse = ", "),
             ". Name them, e.g. list(left = c(...), right = c(...)).", call. = FALSE)
      cs <- lapply(seq_along(loci), function(i)
        self$call(loci[[i]], if (is.null(dup_l2r)) NULL else dup_l2r[[i]]))
      out <- cs[[1]][, "specimen_name", drop = FALSE]
      for (i in seq_along(cs)) {
        out[[paste0(nm[i], "_l2r")]]   <- cs[[i]]$l2r
        out[[paste0(nm[i], "_above")]] <- cs[[i]]$above_threshold
        out[[paste0(nm[i], "_call")]]  <- cs[[i]]$callable
      }
      ## the conjunction uses each locus's threshold, not its standalone call
      out$is_dup <- Reduce(`&`, lapply(cs, function(x) x$above_threshold))
      ## a negative is trustworthy if at least one locus could have carried it
      out$callable <- Reduce(`|`, lapply(cs, function(x) x$callable)) | out$is_dup
      out$agreement <- {
        k <- rowSums(vapply(cs, function(x) x$above_threshold, logical(nrow(out))))
        ifelse(k == length(cs), "all loci", ifelse(k == 0, "none", "partial"))
      }
      out <- tibble::as_tibble(out)
      attr(out, "geometry") <- tryCatch(locus_span(private$panel, loci),
                                        error = function(e) NULL)
      out
    },

    #' @description Estimate how many copies, for a monoclonal cohort only.
    #'
    #'   `$call()` asks whether a sample carries more than one copy; this asks
    #'   how many. It is a strictly narrower tool. The observed elevation
    #'   confounds copy number with the fraction of the infection carrying the
    #'   extra copies, and this package does not use complexity of infection, so
    #'   the inversion is identifiable only where every sample is clonal. Pass
    #'   the monoclonal samples explicitly; called without them it warns.
    #'
    #'   Read the `"cap"` attribute before the estimates. Copy states compress
    #'   in log space, so above the cap no state separates from its neighbours
    #'   and the integer is withheld rather than guessed.
    #' @param locus Locus to estimate, as accepted by `call()`.
    #' @param monoclonal Sample names known to be monoclonal.
    #' @param slope Log2 elevation per unit `log2(copies)`; see
    #'   [calibrate_cn_slope()]. Not `dup_l2r`, which absorbs polyclonal
    #'   attenuation and would inflate every estimate here.
    #' @param ... Passed to [copy_number()].
    #' @return A tibble from [copy_number()].
    copy_number = function(locus, monoclonal = NULL, slope = 1, ...) {
      copy_number(self$call(locus), slope = slope, monoclonal = monoclonal,
                  min_sep = self$params$min_sep, ...)
    },

    #' @description Call a deletion at one locus.
    #'
    #'   Deletions are not the mirror image of duplications. `$call()` measures
    #'   how far a sample sits from one copy in units of the null width; a
    #'   complete deletion gives zero counts, and zero is equally the signature
    #'   of a locus that is absent and one that failed to amplify. So this asks a
    #'   different question -- could this sample have shown coverage here -- and
    #'   attaches a false-positive rate measured from the panel's own
    #'   normalisation targets, every one of which is a locus believed present.
    #'
    #'   Read `attr(x, "fpr")$expected_fp` first: it is how many calls the panel
    #'   would produce with nothing deleted at all.
    #' @param locus Gene id(s), target name(s) or region(s); see [resolve_locus()].
    #' @param min_efficiency Least counts per unit size factor a probe may yield
    #'   and still be used. Supplying it selects the `"efficiency"` rule; by
    #'   default the `deletion_rule` parameter decides (`"joint"`), with
    #'   `max_joint_fpr` from the parameter set. See [call_deletion()].
    #' @param ... Passed to [call_deletion()].
    #' @return A tibble, one row per sample; see [call_deletion()].
    call_deletion = function(locus, min_efficiency = NULL, ...) {
      self$build_coverage()
      pr <- private$probes(locus, use_ratios = FALSE)
      ## Cached: the calibration depends on the panel and samples, not on the
      ## locus, so a screen over many loci pays for it once.
      if (is.null(private$del_cal))
        private$del_cal <- deletion_calibration(private$cov,
                                                private$norm_targets(),
                                                private$panel)
      a <- list(...)
      if (is.null(a$rule))          a$rule          <- self$params$deletion_rule
      if (is.null(a$max_joint_fpr)) a$max_joint_fpr <- self$params$max_joint_fpr
      do.call(call_deletion, c(list(private$cov, pr, private$norm_targets(),
                                    private$panel, min_efficiency = min_efficiency,
                                    calibration = private$del_cal), a))
    },

    #' @description Score a reciprocal event: coverage gained at one locus and
    #'   lost at another.
    #'
    #'   Stronger than calling either half alone. The gain is a positive,
    #'   quantitative measurement, so it can be checked against what the copy
    #'   change predicts and cannot be produced by a sample failing to amplify --
    #'   which makes it a per-sample positive control for the loss.
    #'
    #'   Uses the ratios this object already computed, so its scores agree with
    #'   `$call()` rather than being renormalised separately.
    #' @param up_locus,down_locus Loci expected to gain and to lose copies, each in
    #'   any form [resolve_locus()] accepts -- several gene ids pool into one side.
    #' @param expected_up_l2 Log2 gain a single extra copy predicts.
    #' @param ... Passed to [reciprocal_signal()].
    #' @return A tibble, one row per sample; see [reciprocal_signal()].
    reciprocal = function(up_locus, down_locus, expected_up_l2 = 1, ...) {
      self$normalize()
      reciprocal_signal(private$cov,
                        private$probes(up_locus), private$probes(down_locus),
                        private$fit$norm_targets, batch = private$batch,
                        expected_up_l2 = expected_up_l2,
                        ratios = private$fit$R, ...)
    },

    #' @description Where a one-sided deletion at this locus would be invisible.
    #' @param locus Gene id(s), target name(s) or region(s); see [resolve_locus()].
    #' @param direction `"distal"` or `"proximal"`; see [deletion_blind_spot()].
    #' @return A one-row tibble.
    blind_spot = function(locus, direction = c("distal", "proximal")) {
      self$build_coverage()
      deletion_blind_spot(private$panel, locus, match.arg(direction),
                          usable = colnames(private$cov))
    },

    #' @description The panel's deletion error rate, by probe efficiency.
    #' @param ... Passed to [deletion_calibration()].
    #' @return A list; see [deletion_calibration()].
    deletion_calibration = function(...) {
      self$build_coverage()
      if (length(list(...))) 
        return(deletion_calibration(private$cov, private$norm_targets(),
                                    private$panel, ...))
      if (is.null(private$del_cal))
        private$del_cal <- deletion_calibration(private$cov,
                                                private$norm_targets(),
                                                private$panel)
      private$del_cal
    },

    #' @description Per-batch carrier rate at a locus, and the batch-level
    #'   hazards that a cohort-wide check cannot see.
    #'
    #'   Centering is per batch, so a majority-carrier batch has a median that is
    #'   itself a carrier and the signal is subtracted from the samples that have
    #'   it. Callability stays high while this happens, so the usual safety net
    #'   does not catch it. See [batch_prevalence()].
    #' @param locus Gene id(s), target name(s) or region(s); see [resolve_locus()].
    #' @return A tibble, one row per batch, with `"svd"` and `"centering"`
    #'   attributes carrying [svd_confounding()] and [batch_centering_status()].
    #'   `low_offset` is reported but never flagged -- see [batch_prevalence()]
    #'   for why an all-carrier batch is not detectable on real panels.
    batch_prevalence = function(locus) {
      self$normalize()
      p  <- self$params
      pr <- private$probes(locus)
      rn <- private$ref_neg()
      f  <- private$fit
      sc <- score_gene(f$R, f$W, pr, rn)
      ## The same pooling on the pre-centering matrix, so `low_offset` describes
      ## something: per-batch centering has by construction already removed the
      ## per-batch offset from the final score.
      raw <- private$pooled_raw(pr, f)
      n_up <- rowSums(private$cov[sc$specimen_name, pr, drop = FALSE] > 0)
      elig <- sc$specimen_name[n_up >= private$n_req(pr)]
      out <- batch_prevalence(stats::setNames(sc$l2r, sc$specimen_name),
                              private$batch, raw, p$dup_l2r,
                              p$max_batch_prev, eligible = elig,
                              min_elevation = p$batch_min_elevation)
      attr(out, "svd") <- svd_confounding(f$R, private$batch, p$n_svd,
                                          f$norm_targets, p$max_svd_captured,
                                          U = attr(f$R, "svd_u"))
      ## Restricted to the rows the centering step actually sees; `batch` is the
      ## user's full vector and usually covers samples that failed QC.
      attr(out, "centering") <- batch_centering_status(private$batch, rn,
                                                       p$batch_min_n,
                                                       rownames(private$cov))
      out
    },

    #' @description The coverage matrix.
    get_coverage = function() { self$build_coverage(); private$cov },
    #' @description The normalised log2 ratio matrix.
    get_ratios = function() { self$normalize(); private$fit$R },
    #' @description The batch labels in use, and whether they were inferred.
    get_batches = function() {
      self$normalize()
      list(batch = private$batch, inferred = isTRUE(private$inferred))
    },
    #' @description The targets used for normalisation.
    get_norm_targets = function() { self$normalize(); private$fit$norm_targets },

    #' @description Print a short summary.
    #' @param ... Ignored.
    print = function(...) {
      cat("<MicrohapCNV>\n")
      if (!is.null(private$cov))
        cat("  coverage: ", nrow(private$cov), " samples x ",
            ncol(private$cov), " targets\n", sep = "")
      if (!is.null(private$fit))
        cat("  normalised, ", length(private$fit$norm_targets),
            " normalisation targets, ", length(unique(private$batch)),
            if (isTRUE(private$inferred)) " inferred batches\n" else " batches\n",
            sep = "")
      invisible(self)
    }
  ),

  private = list(
    raw = NULL, cov = NULL, built = FALSE, panel = NULL, cols = NULL, fit = NULL,
    batch = NULL, batch_in = NULL, inferred = FALSE, exclude = NULL, exclude_t = NULL,
    ref_samples = NULL, keep_targets = NULL, del_cal = NULL,
    ref_neg_in = NULL, sfn = NULL,

    # The parts of normalisation that depend on which samples define one copy.
    # Split out of normalize() so a mixture-anchored call can re-fit against a
    # different negative set without disturbing the cached fit.
    compute_fit = function(ref_neg) {
      p <- self$params
      m <- private$cov
      nt <- if (is.null(private$fit)) private$norm_targets()
            else private$fit$norm_targets
      nb <- fit_nb(m, 2^private$sfn$sf, ref_neg, p$min_theta)
      nr <- nb_ratio(m, 2^private$sfn$sf, nb)
      R  <- center_targets(nr$R, ref_neg,
                           if (is.null(private$batch)) "global" else "batch",
                           private$batch, p$batch_min_n)
      if (isTRUE(p$gc_correct)) R <- gc_correct(R, private$panel, nt)
      list(R = svd_denoise(R, p$n_svd, nt), W = nr$W,
           sf = private$sfn$sf, nb = nb, norm_targets = nt)
    },

    # Warn about a negative set that cannot do the job it is being given. Both
    # of these were measured rather than guessed: a thin per-batch count silently
    # drops the target x batch correction, which is the larger of the two errors.
    check_ref_neg = function() {
      rn <- private$ref_neg()
      if (is.null(private$ref_neg_in)) return(invisible(NULL))
      miss <- setdiff(private$ref_neg_in, rownames(private$cov))
      if (length(miss))
        warning(length(miss), " of ", length(private$ref_neg_in),
                " `ref_neg` samples are not in the coverage matrix ",
                "(renamed, or dropped by QC); they are ignored.", call. = FALSE)
      if (!length(rn))
        stop("No `ref_neg` sample survives QC.", call. = FALSE)
      if (length(rn) < 50L)
        warning("Only ", length(rn), " negative samples. The per-target centre ",
                "and the null width are estimated from these, so both will be ",
                "noisy; the depth-stratified null degrades to a constant.",
                call. = FALSE)
      if (!is.null(private$batch)) {
        b  <- private$batch[rownames(private$cov)]
        nb <- table(b)[table(b) >= self$params$batch_min_n]
        if (length(nb)) {
          have <- table(factor(private$batch[rn], levels = names(nb)))
          thin <- names(nb)[have < self$params$batch_min_n]
          if (length(thin))
            warning(length(thin), " of ", length(nb), " batches have fewer than ",
                    self$params$batch_min_n, " negatives, so those fall back to ",
                    "global centering and lose the target-by-batch correction. ",
                    "Size a control set per batch, not in total.", call. = FALSE)
        }
      }
      invisible(NULL)
    },

    # The per-batch guard. Independent of the cohort-level one and not implied by
    # it: the cohort rate can sit under prev_warn while a single batch is
    # majority-carrier and silently self-cancelling. Deliberately does not act on
    # what it finds -- a batch really can carry more of the event, and dropping
    # it would bias prevalence down exactly where the signal is.
    warn_batch_prevalence = function(sc, fit, pr, dup_l2r, eligible, n_up) {
      if (is.null(private$batch) || length(unique(private$batch)) < 2)
        return(invisible(NULL))
      p <- self$params
      bp <- tryCatch(
        batch_prevalence(stats::setNames(sc$l2r, sc$specimen_name), private$batch,
                         private$pooled_raw(pr, fit), dup_l2r,
                         p$max_batch_prev, eligible = eligible,
                         min_elevation = p$batch_min_elevation),
        error = function(e) NULL)
      if (is.null(bp) || !any(bp$FLAG)) return(invisible(NULL))
      f <- bp[bp$FLAG, ]
      warning(sprintf(
        paste0("%d batch(es) carry the event at a rate that biases their own ",
               "centre: %s. Calls in %s are not trustworthy in either ",
               "direction -- carriers there are being measured against each ",
               "other. Inspect with $batch_prevalence(); resolve with ",
               "`ref_neg`, not by dropping the batch."),
        nrow(f),
        paste0(f$batch, " (", sprintf("%.0f%%", 100 * f$est_prev), ")",
               collapse = ", "),
        if (nrow(f) == 1) "it" else "them"), call. = FALSE)
      invisible(NULL)
    },

    # The prevalence guard. Two regimes, and only the second is dangerous: a
    # contaminated null widens itself and callability collapses (conservative),
    # while a null anchored on the majority-duplicated cluster inverts and calls
    # every carrier `no_dup` with no other outward sign.
    warn_prevalence = function(mx, nm, sc, rn, dup_l2r, eligible) {
      p <- self$params
      ## Each mode gets the check that is meaningful for it. In "mixture" mode a
      ## majority-carrier cohort is the handled case, not a fault, so a bare
      ## prevalence above 50% says nothing; in "negatives" mode the user has
      ## asserted the null, and the thing worth checking is that assertion.
      if (nm == "negatives") {
        cm <- private$split(sc, intersect(rn, eligible), dup_l2r)
        if (isTRUE(cm$separated))
          warning(sprintf(
            paste0("The `ref_neg` set itself splits into two components %.2f ",
                   "log2 apart, with %.0f%% in the upper one. Those controls ",
                   "are not all negative at this locus, and the null is drawn ",
                   "from a mixture. Verify them, or use null_mode = ",
                   "\"mixture\"."),
            cm$gap, 100 * cm$prevalence), call. = FALSE)
        return(invisible(NULL))
      }
      if (nm != "cohort" || !isTRUE(mx$separated)) return(invisible(NULL))
      if (mx$prevalence > 0.5) {
        warning(sprintf(
          paste0("Locus score splits into two components %.2f log2 apart with ",
                 "%.0f%% of samples in the UPPER one. The null is anchored on ",
                 "the majority, so carriers are scored against each other and ",
                 "will be called `no_dup`. Re-run with null_mode = \"mixture\" ",
                 "or supply `ref_neg`."),
          mx$gap, 100 * mx$prevalence), call. = FALSE)
      } else if (mx$prevalence > p$prev_warn) {
        warning(sprintf(
          paste0("Estimated prevalence at this locus is %.0f%%. Above about ",
                 "%.0f%% the events widen the null they are measured against ",
                 "and callability drops; calls that remain stay trustworthy. ",
                 "Consider null_mode = \"mixture\" or `ref_neg`."),
          100 * mx$prevalence, 100 * p$prev_warn), call. = FALSE)
      }
      invisible(NULL)
    },

    qc = function() {
      p <- self$params; m <- private$cov
      ok_s <- rowSums(m > 0) >= p$min_targets_per_sample &
              rowSums(m) >= p$min_counts_per_sample
      private$cov <- m <- m[ok_s, , drop = FALSE]
      frac <- colMeans(m > 0)
      pn   <- private$panel
      ## A target with coverage but no panel row has no coordinates and no gene:
      ## nothing says it is not inside a copy-number-variable region, so it is
      ## kept out of normalisation (norm_targets) and left callable by name.
      unk <- setdiff(colnames(m), pn$target_name)
      if (length(unk))
        warning(length(unk), " coverage target(s) are not in the panel: ",
                paste(utils::head(unk, 5), collapse = ", "),
                if (length(unk) > 5) ", ...", ". They are kept out of ",
                "normalisation; add them to the panel to use them.", call. = FALSE)
      goi  <- private$excluded()
      keep <- (frac >= p$min_sample_frac_per_target |
               (colnames(m) %in% goi & frac >= p$goi_min_sample_frac)) &
              !(colnames(m) %in% pn$target_name[pn$qc_hard])
      private$cov <- m[, keep, drop = FALSE]
      private$ref_samples <- rownames(private$cov)
      invisible(NULL)
    },

    # Normalisation targets: drop the excluded loci and BOTH QC tiers. Soft-QC
    # targets are poor references but remain available for calling.
    norm_targets = function() {
      pn <- private$panel
      ex <- private$excluded()
      qc <- pn$target_name[pn$qc_hard | pn$qc_soft]
      nt <- setdiff(intersect(colnames(private$cov), pn$target_name), union(ex, qc))
      if (length(nt) < 20)
        warning("Only ", length(nt), " normalisation targets remain. ",
                "Size factors and the SVD need many probes to be stable.",
                call. = FALSE)
      nt
    },

    # use_ratios = FALSE resolves against the coverage matrix instead, for the
    # deletion path, which runs on counts and does not need normalisation first
    probes = function(locus, use_ratios = TRUE) {
      pn <- private$panel
      all_pr <- resolve_locus(pn, locus)
      # hard QC is excluded everywhere; soft QC is still callable
      pr <- setdiff(all_pr, pn$target_name[pn$qc_hard])
      pr <- intersect(pr, if (use_ratios) colnames(private$fit$R)
                          else colnames(private$cov))
      if (!length(pr))
        stop("No probes for this locus survive QC (it resolves to ",
             length(all_pr), " target(s), all removed by hard or target QC).",
             call. = FALSE)
      if (use_ratios && any(pr %in% private$fit$norm_targets))
        warning("Probes at this locus are still in the normalisation set: ",
                paste(intersect(pr, private$fit$norm_targets), collapse = ", "),
                ". Add the locus (and its whole segment) to exclude_loci, by gene id, ",
                "target name or region.",
                call. = FALSE)
      pr
    },

    # Probes required to have coverage. The floor of 3 is a sanity check for
    # multi-probe loci; it must never exceed the number of probes available, or a
    # single-probe locus can never be callable.
    n_req = function(pr)
      min(length(pr), max(min(3L, length(pr)),
                          ceiling(self$params$min_probe_frac * length(pr)))),

    # The mixture split, restricted to samples that could actually be measured
    # at the locus. Every caller of locus_mixture() inside this class goes
    # through here so none of them can forget the restriction.
    split = function(sc, eligible, dup_l2r) {
      p <- self$params
      v <- stats::setNames(sc$l2r, sc$specimen_name)
      locus_mixture(v[names(v) %in% eligible], dup_l2r, p$mixture_gap_tol,
                    p$mixture_min_prev, p$mixture_min_ratio, p$mixture_max_gap,
                    p$mixture_min_elevation)
    },

    # The locus score on the globally centred matrix normalize() keeps, using the
    # same weights as the real score so the two are comparable.
    pooled_raw = function(pr, f) {
      Rr <- f$R_raw
      pp <- intersect(pr, colnames(Rr))
      if (!length(pp)) return(NULL)
      Wg <- f$W[, pp, drop = FALSE]
      stats::setNames(rowSums(Rr[, pp, drop = FALSE] * Wg, na.rm = TRUE) /
                        rowSums(Wg, na.rm = TRUE), rownames(Rr))
    },

    locus_name = function(locus) locus_label(locus),

    # exclude_loci resolved to target names, once. Stray entries are warned
    # about rather than ignored: an id that matches nothing leaves a variable
    # locus in the normalisation set, and nothing downstream would say so.
    excluded = function() {
      if (!is.null(private$exclude_t)) return(private$exclude_t)
      m <- if (length(private$exclude)) match_locus(private$panel, private$exclude)
           else list(targets = character(0), unmatched = character(0))
      if (length(m$unmatched))
        warning("exclude_loci entries matching nothing in the panel: ",
                paste(utils::head(m$unmatched, 10), collapse = ", "),
                if (length(m$unmatched) > 10) paste0(" (and ", length(m$unmatched) - 10, " more)"),
                ". They exclude nothing.", call. = FALSE)
      private$exclude_t <- m$targets
      m$targets
    },

    # Resolve and validate a null_mode argument against the parameter set.
    null_mode = function(null_mode) {
      nm <- if (is.null(null_mode)) self$params$null_mode else null_mode
      nm <- match.arg(nm, c("cohort", "negatives", "mixture"))
      if (nm == "negatives" && is.null(private$ref_neg_in))
        stop('null_mode = "negatives" needs `ref_neg` at construction.',
             call. = FALSE)
      nm
    },

    # The null a locus is measured against: the fit, the samples defining one
    # copy, and the locus score on them. Shared by `$call()` and
    # `$profile_probes()` so a probe screen and the call it feeds cannot use
    # different nulls -- at high prevalence the cohort null had the screen
    # discarding every probe at the locus while the mixture-anchored call
    # would have kept them.
    locus_null = function(pr, nm, dl) {
      fit <- private$fit
      rn  <- private$ref_neg()
      sc  <- score_gene(fit$R, fit$W, pr, rn)
      ## Probe coverage is needed before the split, not only for callability. A
      ## sample with no reads at the locus still carries a score -- a large
      ## negative one -- and 2-means reads that tail as the one-copy component,
      ## reporting the rest of the cohort as carriers. Measured on real data:
      ## 3 zero-coverage samples in 127 gave a prevalence of 0.976.
      n_req <- private$n_req(pr)
      n_up  <- rowSums(private$cov[sc$specimen_name, pr, drop = FALSE] > 0)
      elig  <- sc$specimen_name[n_up >= n_req]
      mx  <- private$split(sc, elig, dl)

      ## Mixture anchoring re-runs the fit with the lower component as the
      ## negative set. It has to re-fit rather than just re-centre the score,
      ## because the contamination enters at per-target centering -- by the time
      ## the score exists the shift is already in it. The cached fit is left
      ## alone: a different locus wants a different null set.
      if (nm == "mixture" && isTRUE(mx$separated)) {
        fit <- private$compute_fit(mx$low)
        rn  <- mx$low
        sc  <- score_gene(fit$R, fit$W, pr, rn)
        mx  <- private$split(sc, elig, dl)
      }
      list(pr = pr, fit = fit, rn = rn, sc = sc, mx = mx, elig = elig,
           n_up = n_up, n_req = n_req)
    },

    # The samples that define one copy. Without external truth this is every
    # reference sample, which is adequate at low prevalence and is what the
    # prevalence guard exists to check.
    ref_neg = function() {
      if (is.null(private$ref_neg_in)) return(private$ref_samples)
      intersect(private$ref_neg_in, private$ref_samples)
    }
  )
)

#' Default tuning parameters
#'
#' The values every workflow starts from. Any of them can be overridden by name
#' in [microhap_cnv()].
#'
#' @section Calling parameters:
#' All thresholds are in null standard deviations unless stated.
#'
#' \describe{
#'   \item{`dup_l2r`}{Log2 ratio one extra copy produces. `0.90`, slightly
#'     below the theoretical 1, for the attenuation seen in polyclonal samples.}
#'   \item{`min_sep`}{Least separation between the one-copy level and
#'     `dup_l2r` (`dup_sep`) at a sample's depth for it to be callable. `4`.}
#'   \item{`min_probe_frac`}{Fraction of a locus's probes that must be covered
#'     for a sample to be callable, never fewer than three where the locus has
#'     that many. `0.4`.}
#'   \item{`z_call_lo`}{How far above one copy a sample must sit to be called
#'     `dup` by `$call()`, and below which it may be called `no_dup`. `3`. This
#'     is the threshold of the standalone call.}
#'   \item{`z_below_dup`}{How far below `dup_l2r` a sample may sit and still be
#'     called `dup`; at or beyond it a sample may be called `no_dup`. `2`.}
#'   \item{`z_call`}{Cap on the cohort-wide threshold behind
#'     `above_threshold`, which `$call_segment()` combines across loci. `4`. It
#'     does **not** gate the standalone call; that is `z_call_lo`.}
#'   \item{`threshold_rule`, `min_headroom`}{How the cohort-wide threshold is
#'     chosen below the cap; see [z_for_locus()].}
#' }
#'
#' The standalone rules leave no sample uncalled only when `dup_sep` equals
#' `z_call_lo + z_below_dup`. Away from that, samples that meet neither rule
#' are reported as ambiguous; see the `$call()` method of [MicrohapCNV].
#'
#' @return A named list.
#' @export
default_cnv_params <- function() {
  list(
    counts_are_totals        = FALSE,
    min_targets_per_sample   = 100,
    min_counts_per_sample    = 2000,
    min_sample_frac_per_target = 0.85,
    goi_min_sample_frac      = 0.40,
    pseudocount              = 0.5,
    n_svd                    = 10,
    batch_min_n              = 50,
    auto_n_pc                = 20,
    auto_min_n               = 30,
    auto_k_max               = 60,
    auto_stable_frac         = 0.25,
    min_theta                = 0.5,
    gc_correct               = FALSE,
    dup_l2r                  = 0.90,
    z_call                   = 4,
    z_call_lo                = 3,
    z_below_dup              = 2,
    min_sep                  = 4,
    min_headroom             = 1.5,
    threshold_rule           = "midpoint",
    min_probe_frac           = 0.4,
    max_dispersion_ratio     = 2,
    depth_bins               = 15,
    null_mode                = "cohort",
    prev_warn                = 0.25,
    mixture_gap_tol          = 0.5,
    mixture_min_prev         = 0.02,
    mixture_min_ratio        = 3,
    mixture_max_gap          = 3,
    mixture_min_elevation    = NA_real_,
    max_batch_prev           = 0.30,
    batch_min_elevation      = NA_real_,
    max_svd_captured         = 0.25,
    deletion_rule            = "joint",
    max_joint_fpr            = 0.005)
}

#' Create a MicrohapCNV
#'
#' Convenience constructor for [MicrohapCNV].
#'
#' @inheritParams MicrohapCNV
#' @param data Allele table or count matrix.
#' @param panel Panel annotation.
#' @param ... Passed to `MicrohapCNV$new()`, including tuning parameters.
#' @return A `MicrohapCNV` object.
#' @export
microhap_cnv <- function(data, panel, ...) MicrohapCNV$new(data, panel, ...)
