#' Infer sequencing batches from coverage profiles
#'
#' For datasets where the processing batch is not recorded. Samples are
#' clustered by k-means on the leading principal components of the log2 ratio
#' matrix restricted to `feature_targets`.
#'
#' Two details matter. **The feature set is the safeguard**: because
#' `feature_targets` excludes every locus under test, a duplication cannot
#' influence cluster membership — a cluster defined *by* the duplication would
#' carry a high internal prevalence and within-cluster centering would then
#' subtract the very signal being measured. Verify with
#' [check_inferred_batches()]. **`stable_frac` matters more than it looks**:
#' per-probe dispersion spans a 20-fold range on real panels, and the noisiest
#' probes dominate the principal components without carrying batch information.
#'
#' `k` is the largest value for which at least 80% of clusters clear `min_n`.
#' The whole range is scanned rather than stopping at the first failure, because
#' k-means minimum cluster size is not monotone in `k`.
#'
#' This is not guaranteed to work. Compare the null width with no batch term
#' against the inferred one; if they match, the clustering has not found batch.
#'
#' @param R_raw Globally centred log2 ratio matrix.
#' @param feature_targets Targets used as clustering features.
#' @param n_pc Principal components retained.
#' @param min_n Minimum samples per cluster.
#' @param k_max Largest number of clusters considered.
#' @param stable_frac Fraction of the least-dispersed probes to cluster on.
#'   `NULL` or 1 uses all of them.
#' @param seed Random seed for k-means.
#' @return A named character vector of cluster labels.
#' @export
infer_batches <- function(R_raw, feature_targets, n_pc = 20, min_n = 50,
                          k_max = 20, stable_frac = 0.25, seed = 1) {
  if (!is.null(stable_frac) && stable_frac < 1) {
    v <- matrixStats::colMads(R_raw[, feature_targets, drop = FALSE])
    feature_targets <- feature_targets[order(v)][
      seq_len(max(10, round(stable_frac * length(v))))]
  }
  X <- R_raw[, feature_targets, drop = FALSE]
  X[!is.finite(X)] <- 0
  Z <- stats::prcomp(X, rank. = n_pc)$x
  best <- 1
  ## kmeans() needs more points than centres. A small run (one sequencing run of
  ## ~50 samples against the amplicon k_max of 60) would otherwise error here.
  k_max <- min(k_max, nrow(Z) - 1)
  for (k in seq_len(max(0, k_max - 1)) + 1) {
    set.seed(seed); km <- stats::kmeans(Z, k, nstart = 10, iter.max = 200)
    if (sum(table(km$cluster) >= min_n) >= max(2, ceiling(0.8 * k))) best <- k
  }
  if (best < 2) return(stats::setNames(rep("C1", nrow(R_raw)), rownames(R_raw)))
  ## More restarts for the fit whose labels are actually used than for the
  ## scan, where only the cluster-size profile matters.
  set.seed(seed); km <- stats::kmeans(Z, best, nstart = 25, iter.max = 100)
  stats::setNames(paste0("C", km$cluster), rownames(R_raw))
}

#' Check inferred batches for contamination by the signal
#'
#' The failure mode to rule out is a cluster defined *by* the duplication: if a
#' cluster's internal prevalence were high enough, its own median would no longer
#' be one copy and within-cluster centering would subtract the signal.
#'
#' @param groups Named vector of cluster labels, from [infer_batches()].
#' @param calls A data frame with `specimen_name`, `is_dup` and `callable`.
#' @param max_prev Prevalence above which a cluster is flagged.
#' @return A tibble, one row per cluster, with `FLAG` set where prevalence
#'   exceeds `max_prev`.
#' @export
check_inferred_batches <- function(groups, calls, max_prev = 0.20) {
  tibble::tibble(specimen_name = names(groups), cluster = unname(groups)) |>
    dplyr::inner_join(calls[, c("specimen_name", "is_dup", "callable")],
                      by = "specimen_name") |>
    dplyr::filter(.data$callable) |>
    dplyr::group_by(.data$cluster) |>
    dplyr::summarise(n = dplyr::n(), n_dup = sum(.data$is_dup),
                     prev = mean(.data$is_dup), .groups = "drop") |>
    dplyr::mutate(FLAG = .data$prev > max_prev) |>
    dplyr::arrange(dplyr::desc(.data$prev))
}

#' Size of the target-by-batch interaction
#'
#' The quantity batch centering is meant to remove: how much the per-batch,
#' per-target mean log2 ratio varies across batches.
#'
#' @param R Matrix of log2 ratios.
#' @param ref_samples Reference sample names.
#' @param batch Named vector of batch labels.
#' @return A one-row tibble with the mean across-batch SD, the largest swing for
#'   any single target, and the fraction of targets swinging more than 0.2 log2.
#' @export
interaction_size <- function(R, ref_samples, batch) {
  Mr <- R[rownames(R) %in% ref_samples, , drop = FALSE]
  br <- batch[rownames(Mr)]
  bm <- sapply(split(seq_len(nrow(Mr)), br),
               function(i) colMeans(Mr[i, , drop = FALSE]))
  tibble::tibble(
    interaction_sd            = mean(matrixStats::rowSds(bm)),
    max_target_swing          = max(apply(bm, 1, function(x) diff(range(x)))),
    frac_targets_swing_gt_0.2 = mean(apply(bm, 1, function(x) diff(range(x))) > 0.2))
}

#' Are a locus's top calls concentrated in one batch?
#'
#' A real duplication follows geography or lineage, not the plate. Strong
#' enrichment of the top-scoring samples into one batch is the signature of
#' residual batch structure that normalisation did not absorb.
#'
#' @param scores A data frame with `specimen_name`, `l2r` and a batch column.
#' @param batch_col Name of the batch column.
#' @param n_top How many top-scoring samples to examine.
#' @return A tibble of batch composition with an `enrichment` ratio.
#' @export
batch_enrichment <- function(scores, batch_col = "batch", n_top = 30) {
  bg <- scores |> dplyr::count(.data[[batch_col]], name = "n_bg") |>
    dplyr::mutate(frac_bg = .data$n_bg / sum(.data$n_bg))
  scores |> dplyr::arrange(dplyr::desc(.data$l2r)) |> utils::head(n_top) |>
    dplyr::count(.data[[batch_col]], name = "n_top") |>
    dplyr::full_join(bg, by = batch_col) |>
    dplyr::mutate(n_top = tidyr::replace_na(.data$n_top, 0L)) |>
    dplyr::mutate(frac_top = .data$n_top / sum(.data$n_top),
                  enrichment = .data$frac_top / .data$frac_bg) |>
    dplyr::arrange(dplyr::desc(.data$n_top))
}

#' Adjusted Rand index
#'
#' Agreement between two partitions, used to compare inferred batches against a
#' recorded batch label.
#'
#' @param a,b Vectors of cluster labels of equal length.
#' @return A numeric scalar; 1 is perfect agreement, 0 is chance.
#' @export
adj_rand <- function(a, b) {
  t <- table(a, b); n <- sum(t)
  s <- function(x) sum(choose(x, 2))
  i <- s(t); ea <- s(rowSums(t)); eb <- s(colSums(t)); en <- s(n)
  (i - ea * eb / en) / (0.5 * (ea + eb) - ea * eb / en)
}

#' Per-batch prevalence at a locus
#'
#' Estimates the carrier rate **within each batch** and flags any batch whose
#' rate is high enough to have biased its own centre. This is the failure that
#' [check_inferred_batches()] cannot see, and the two are not interchangeable.
#'
#' @section Why a cohort-level check is not enough:
#' Centering is per batch, so the reference a sample is measured against is its
#' own batch's median. A batch that is majority-carrier therefore has a median
#' that is itself a carrier, and centering subtracts the signal from exactly the
#' samples that have it. The cohort rate can stay low the whole time. Measured on
#' a simulated cohort of 8 batches with a 5% background and one hot batch:
#'
#' \tabular{lrrr}{
#'   hot batch rate \tab cohort rate \tab recall in that batch \tab callable \cr
#'   0.20 \tab 7% \tab 1.000 \tab 1.00 \cr
#'   0.40 \tab 10% \tab 0.855 \tab 0.97 \cr
#'   0.60 \tab 12% \tab 0.062 \tab 0.94 \cr
#'   0.80 \tab 15% \tab 0.000 \tab 1.00
#' }
#'
#' Note the last column. Callability stays high, so the usual safety net -- a
#' locus that cannot be resolved reporting itself as such -- does not catch this.
#' The samples are confidently called `no_dup`. That is why it needs its own
#' check.
#'
#' @section The flag, and the two scores it needs:
#' `FLAG_mixed` marks a batch that is internally a mixture, with more than
#' `max_batch_prev` in the upper component. It recovered planted rates of 0.400,
#' 0.600 and 0.800 exactly on simulation, and on real panels -- once the input is
#' restricted to samples that could be measured, see [locus_mixture()] -- fired
#' on no batch of either amplicon panel while still recovering the genuine
#' per-batch rates of 2-5%. One real false positive remains; see the next
#' section for what it is and why the obvious fix does not work.
#'
#' @section The absolute test that does not work here:
#' Every gate is **relative** -- gap, resolution, the component fractions -- so a
#' subgroup that is merely *depressed* rather than absent can take the one-copy
#' slot and leave the ordinary majority reported as carriers. On real data a
#' batch with one under-amplified subgroup, carrying nothing, reported 81%.
#'
#' The obvious fix is to require the upper component to be genuinely elevated.
#' It needs a trustworthy zero point, and neither available score has one:
#'
#' \tabular{lrr}{
#'   case \tab `centre_hi` centred \tab `centre_hi` pre-centering \cr
#'   real carriers, 30% of a batch \tab 0.881 \tab 1.008 \cr
#'   real carriers, 60% \tab 0.273 \tab 0.905 \cr
#'   real carriers, 80% \tab 0.092 \tab 0.949 \cr
#'   a depressed subgroup, simulated \tab 0.095 \tab -0.019 \cr
#'   the same, on a real panel \tab -0.070 \tab **+1.304**
#' }
#'
#' On the **centred** score the information is destroyed: per-batch centering
#' puts each batch's median at zero, so a majority-carrier batch has its carriers
#' at zero by construction and looks exactly like a depressed subgroup. Rows 3
#' and 4 differ by 0.003.
#'
#' On the **pre-centering** score the reference frame is corrupted instead. The
#' simulation says the two are 0.97 apart, and on a real panel the same case read
#' +1.304 -- because probe-by-batch amplification bias exceeds one copy, and that
#' batch's whole level sat more than a copy high before any split was taken. This
#' is the same obstruction that removed the flag on `low_offset`.
#'
#' So `min_elevation` defaults to `NA`. It is correct in principle and usable on
#' a panel whose between-batch spread is small relative to a copy -- check that
#' first with `low_offset` -- but on these panels it either disables the guard or
#' fails to fire, depending on which score it is given. On simulation it recovered planted
#' rates of 0.400, 0.600 and 0.800 exactly, with no false flag on any background
#' batch; on real panels, once the input is restricted to samples that could be
#' measured (see [locus_mixture()]), it fired on no batch of either amplicon
#' panel while still recovering the genuine per-batch rates of 2-5%.
#'
#' @section Why there is no flag on the batch level:
#' `low_offset` is reported and **not** thresholded. It was intended to catch a
#' batch in which *every* sample carries the event -- one clean component, so the
#' mixture sees nothing, and only the absolute level gives it away. On real
#' panels that cannot be made to work, and the reason is a property of the data
#' rather than a choice of cut point:
#'
#' \itemize{
#'   \item The probe-by-batch amplification bias this statistic is made of is
#'     several times one copy. Across batches at loci that are **not** duplicated
#'     the level ranged over 2 log2, and a fixed half-copy rule flagged at least
#'     one batch on **12 of 12** normalisation targets -- loci that are one copy
#'     in every sample by construction.
#'   \item Scaling the cut to the panel's own between-batch spread helps but does
#'     not fix it: still 3 of those 12.
#'   \item Asking instead whether a batch is odd *at this locus specifically*,
#'     against its own spread across targets, has no power. One copy is 2.95
#'     standard deviations in those units, while 72% of clean targets already
#'     exceed 2 on at least one batch.
#' }
#'
#' So an all-carrier batch is **not detectable** by this route on panels with
#' this much probe-by-batch bias. Read `low_offset` as a description, and treat
#' a batch whose level sits a long way from the rest as worth looking at, not as
#' a call.
#'
#' @section What a flag means, and what to do:
#' A flag is not proof of an artefact. A batch really can carry more of the
#' event, because carrier status tracks geography and geography tracks the
#' shipment that became a plate. **Do not drop flagged batches automatically**:
#' a genuinely high-prevalence batch is a finding, and removing it takes the
#' highest-prevalence samples out of the denominator and biases the prevalence
#' estimate down exactly where the signal is. Treat a flag as a statement that
#' this batch's calls are not trustworthy in either direction, and resolve it
#' with known negatives (`ref_neg`) rather than by exclusion.
#'
#' A batch where every sample carries the event cannot be rescued by any choice
#' of null: it is indistinguishable from a batch with different amplification
#' efficiency. Report it as unassessable.
#'
#' @param l2r Named numeric vector of per-sample locus scores, or a call tibble
#'   from `$call()` carrying `specimen_name`, `l2r` and `batch`.
#' @param eligible Samples that could actually be measured at this locus. Samples
#'   with no coverage still carry a large negative score, and a split will read
#'   that tail as the one-copy component and report the rest of the cohort as
#'   carriers -- see [locus_mixture()]. Derived from `n_probes_covered` when
#'   `l2r` is a call tibble; **must** be supplied when it is a bare vector.
#' @param batch Named vector of batch labels. Taken from `l2r` when it is a call
#'   tibble.
#' @param raw_l2r Optional named vector of the same scores computed **before**
#'   per-batch centering, used to report `low_offset`. Without it `low_offset`
#'   is `NA`; per-batch centering has by construction already removed the offset
#'   from `l2r`, so it cannot be measured there.
#' @param dup_l2r Log2 ratio a one-copy gain produces.
#' @param max_batch_prev Within-batch rate above which the batch is flagged.
#'   The default of 0.30 sits below where measurable damage began (0.40).
#' @param min_n Batches smaller than this are reported without flags.
#' @param min_elevation How far above the cohort's zero point the upper
#'   component must sit, measured on `raw_l2r`. `NA` (the default) disables the
#'   test; see the section above for why it is off. Ignored when `raw_l2r` is
#'   absent.
#' @param min_probe_frac Used only to derive `eligible` from a call tibble;
#'   match the parameter set.
#' @return A tibble, one row per batch, flagged rows first.
#' @seealso [check_inferred_batches()], which guards the opposite failure -- a
#'   cluster defined *by* the event.
#' @examples
#' \dontrun{
#' r <- cnv$call("my_gene")
#' cnv$batch_prevalence("my_gene")
#' }
#' @export
batch_prevalence <- function(l2r, batch = NULL, raw_l2r = NULL, dup_l2r = 0.90,
                             max_batch_prev = 0.30, min_n = 30, eligible = NULL,
                             min_probe_frac = 0.4,
                             min_elevation = NA_real_) {
  if (is.data.frame(l2r)) {
    if (is.null(batch)) batch <- stats::setNames(l2r$batch, l2r$specimen_name)
    if (is.null(eligible) && all(c("n_probes_covered", "n_probes") %in% names(l2r))) {
      np <- l2r$n_probes[1]
      nr <- min(np, max(min(3L, np), ceiling(min_probe_frac * np)))
      eligible <- l2r$specimen_name[l2r$n_probes_covered >= nr]
    }
    l2r <- stats::setNames(l2r$l2r, l2r$specimen_name)
  }
  if (is.null(eligible)) {
    warning("`eligible` not given and not derivable; samples with no coverage ",
            "at the locus will be included and can be read as the one-copy ",
            "component. See ?locus_mixture.", call. = FALSE)
    eligible <- names(l2r)
  }
  b <- batch[names(l2r)]
  ok <- !is.na(b) & is.finite(l2r) & names(l2r) %in% eligible
  l2r <- l2r[ok]; b <- b[ok]
  if (!length(l2r)) stop("No sample has coverage, a finite score and a batch.",
                         call. = FALSE)

  per <- lapply(split(names(l2r), b), function(s) {
    small <- length(s) < min_n
    m <- if (small) NULL else locus_mixture(l2r[s], dup_l2r)
    ## The batch's own one-copy level. With a resolved mixture that is the low
    ## component; otherwise the median, which is the same thing when the batch
    ## is clean and is wrong in the informative way when it is all-carrier.
    ## The same split on the pre-centering score, which is the only place the
    ## upper component's absolute level still means anything.
    lowr <- hir <- NA_real_
    if (!is.null(raw_l2r)) {
      vr <- raw_l2r[intersect(s, names(raw_l2r))]   # s is already eligible-only
      if (length(vr)) {
        mr <- locus_mixture(vr, dup_l2r)
        if (isTRUE(mr$separated)) { lowr <- mr$centre_lo; hir <- mr$centre_hi }
        else lowr <- stats::median(vr)
      }
    }
    list(n = length(s), small = small,
         prev = if (isTRUE(m$separated)) m$prevalence else 0,
         bimodal = isTRUE(m$separated), low_raw = lowr, hi_raw = hir)
  })

  lows <- vapply(per, `[[`, numeric(1), "low_raw")
  ## Across batches, so one aberrant batch cannot define the level it is being
  ## compared against.
  ref_low <- if (all(is.na(lows))) NA_real_ else stats::median(lows, na.rm = TRUE)

  ## unname() throughout: vapply() over a named list carries the names onto every
  ## column, which then travel into anything built from them.
  out <- tibble::tibble(
    batch      = names(per),
    n          = unname(vapply(per, `[[`, numeric(1), "n")),
    est_prev   = unname(vapply(per, `[[`, numeric(1), "prev")),
    bimodal    = unname(vapply(per, `[[`, logical(1), "bimodal")),
    low_offset = unname(lows - ref_low),
    hi_elevation = unname(vapply(per, `[[`, numeric(1), "hi_raw") - ref_low),
    too_small  = unname(vapply(per, `[[`, logical(1), "small")))
  ## low_offset is reported, never thresholded -- see the section above.
  ## hi_elevation is: no elevation measurable means no elevation test, which is
  ## the pre-`raw_l2r` behaviour and is documented as the weaker mode.
  elevated <- !is.finite(min_elevation) | !is.finite(out$hi_elevation) |
              out$hi_elevation >= min_elevation
  out$FLAG_mixed <- !out$too_small & out$est_prev > max_batch_prev & elevated
  out$FLAG <- out$FLAG_mixed
  out[order(-out$FLAG, -out$est_prev), ]
}

#' How much of each batch the latent-factor basis spans
#'
#' [svd_denoise()] removes the leading sample-space components of the
#' normalisation targets from every target, including the locus under test. That
#' is safe while the event is spread across batches and unsafe when it is not:
#' if carrier status coincides with a batch, and that batch is a direction in
#' the basis, the signal is removed along with the noise.
#'
#' The number reported is the fraction of a batch indicator's variance lying in
#' the span of the first `k` left singular vectors — an upper bound on how much
#' of a signal confined to that batch the denoising step can take away.
#'
#' Batch centering normally removes batch structure before the SVD ever sees it,
#' so these numbers are small. They rise when a batch **fell back to global
#' centering** for want of `batch_min_n` reference samples, which leaves its
#' structure intact for the basis to pick up. On development simulations a
#' well-centred batch read 0.004 to 0.008; a batch that had no reference samples
#' of its own, and was consequently uncorrected, read 0.476.
#'
#' @param R Matrix of log2 ratios, after centering — the same matrix
#'   [svd_denoise()] is given.
#' @param batch Named vector of batch labels.
#' @param k Number of components removed; match `n_svd`.
#' @param fit_targets Targets the basis is fitted on; match the normalisation
#'   set.
#' @param max_captured Fraction above which a batch is flagged.
#' @param U The basis that was actually removed, as carried on a [svd_denoise()]
#'   result in its `svd_u` attribute. Strongly preferred: recomputing the SVD
#'   from the **denoised** matrix finds nothing, because those components are
#'   precisely what has been subtracted from it, and every batch then reads near
#'   zero. `NULL` recomputes from `R`, which is only correct if `R` is the matrix
#'   as it stood before denoising.
#' @return A tibble, one row per batch, most-captured first.
#' @examples
#' \dontrun{
#' svd_confounding(cnv$get_ratios(), cnv$get_batches()$batch, 10,
#'                 cnv$get_norm_targets())
#' }
#' @export
svd_confounding <- function(R, batch, k, fit_targets, max_captured = 0.25,
                            U = NULL) {
  if (k <= 0)
    return(tibble::tibble(batch = unique(stats::na.omit(batch)), n = NA_integer_,
                          captured = 0, FLAG = FALSE))
  if (is.null(U)) {
    ## Only correct on the matrix as it was BEFORE denoising. Given the denoised
    ## matrix this finds nothing, because the components are already gone --
    ## prefer the basis carried on it as `svd_u`.
    X <- R[, intersect(fit_targets, colnames(R)), drop = FALSE]
    X[!is.finite(X)] <- 0
    U <- svd(X, nu = k, nv = 0)$u[, seq_len(k), drop = FALSE]
    rownames(U) <- rownames(R)
  }
  b <- batch[rownames(U)]
  bs <- unique(stats::na.omit(b))
  out <- tibble::tibble(
    batch = bs,
    n = unname(vapply(bs, function(z) sum(b == z, na.rm = TRUE), integer(1))),
    captured = unname(vapply(bs, function(z) {
      g <- as.numeric(!is.na(b) & b == z)
      g <- g - mean(g)
      nn <- sqrt(sum(g^2))
      if (nn <= 0) return(0)
      sum(crossprod(U, g / nn)^2)
    }, numeric(1))))
  out$FLAG <- out$captured > max_captured
  out[order(-out$captured), ]
}

#' Batches that could not be centred on themselves
#'
#' [center_within_batch()] needs `min_n` reference samples inside a batch before
#' it will use that batch's own median; below that it uses the global one, which
#' silently leaves the batch's target-by-batch bias in place. That fallback is
#' the upstream cause of a high [svd_confounding()] reading, so it is worth
#' being able to see directly.
#'
#' @param batch Named vector of batch labels.
#' @param ref_samples The reference set — with known negatives this is `ref_neg`,
#'   which is what makes the fallback easy to trigger unintentionally.
#' @param min_n Match `batch_min_n`.
#' @param samples Rows of the matrix being centred. `batch` is commonly built
#'   from a QC table and covers every sample ever sequenced, while
#'   [center_within_batch()] only ever sees `batch[rownames(C)]`. Without this
#'   the function reports batches the centering step never touched: on one real
#'   panel a batch of 415 samples, **all** of which failed sample QC and
#'   contributed no rows at all, came back as a centering fallback.
#' @return A tibble, one row per batch present in `samples`, fallbacks first.
#' @export
batch_centering_status <- function(batch, ref_samples, min_n = 50,
                                   samples = NULL) {
  if (!is.null(samples)) batch <- batch[names(batch) %in% samples]
  batch <- batch[!is.na(batch)]
  if (!length(batch))
    stop("No sample is both in `batch` and in `samples`.", call. = FALSE)
  bs <- unique(stats::na.omit(batch))
  ## Counted before the tibble, and deliberately not inside it. tibble()
  ## evaluates its arguments in order and lets later ones see earlier ones, so a
  ## column named `batch` shadows this function's own `batch` argument and
  ## `sum(batch == z)` silently counts the unique labels instead of the samples
  ## -- every batch reporting n = 1 and no reference samples at all.
  n_tot <- vapply(bs, function(z) sum(batch == z, na.rm = TRUE), integer(1))
  n_ref <- vapply(bs, function(z)
    sum(batch == z & names(batch) %in% ref_samples, na.rm = TRUE), integer(1))
  out <- tibble::tibble(batch = bs, n = unname(n_tot), n_ref = unname(n_ref))
  out$centred_on <- ifelse(out$n_ref >= min_n, "own batch", "global (fallback)")
  out$FLAG <- out$n_ref < min_n
  out[order(-out$FLAG, out$n_ref), ]
}
