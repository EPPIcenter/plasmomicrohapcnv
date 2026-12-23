#' Build a panel annotation
#'
#' Standardises target annotation into the form the rest of the package expects,
#' and validates it. Genomic coordinates are optional but strongly recommended:
#' they let the package report how far apart the probes carrying a call actually
#' are, which is what distinguishes a segmental amplification from a single-probe
#' artifact.
#'
#' # Target QC has two tiers
#'
#' They exist because "unusable" and "unusable *for normalisation*" are different
#' problems:
#'
#' \describe{
#'   \item{`qc_hard`}{Never used, for anything. A probe that does not work — one
#'     whose dispersion is an order of magnitude above the panel, a probe for the
#'     wrong organism, a probe with no coverage anywhere.}
#'   \item{`qc_soft`}{Excluded from normalisation and batch clustering, but still
#'     available for **calling**. Tandem-repeat probes are the motivating case:
#'     upstream microhaplotype reconstruction is unreliable across a repeat, so
#'     they are poor references, but they may be the only coverage over part of a
#'     locus and their extra dispersion is handled by the inverse-variance
#'     weighting.}
#' }
#'
#' Dropping soft-QC probes from calling as well is a common and costly mistake.
#' On one panel used in development, excluding tandem-repeat probes from a
#' densely tiled gene left 4 of 23, all within a single kilobase — enough to
#' measure one position, not enough to test whether a duplication spans the gene.
#'
#' @param x A data frame of target annotation, or a path to a BED-like file.
#' @param target_col,chrom_col,start_col,end_col,gene_col Column names in `x`.
#'   Coordinates may be `NULL` if unavailable. The gene column is optional too:
#'   without it every target is its own locus.
#' @param hard_qc,soft_qc Either a character vector of `target_name` values, or the
#'   name of a logical column in `x`.
#' @param qc_reason Optional column naming why a target was flagged.
#' @param gene_sep Separator for a target that lies in more than one gene, e.g.
#'   `"geneA;geneB"`. Such a target belongs to each gene it names. `NULL` reads
#'   every gene id as a single opaque value.
#' @param ... Additional columns to carry through, e.g. `insert_gc`.
#'
#' @param gene_map Optional table of `target_name` and `gene_id` applied after
#'   loading, as [set_gene_ids()] does with `unlisted = "keep"`.
#'
#' @section Gene annotation:
#' A target with no gene id -- missing, empty, or no gene column at all -- takes
#' its **target name** as its gene id, so it is a locus of its own and can be
#' named wherever a locus is expected. Intergenic flank probes are the usual
#' case. `gene_annotated` records which targets carried a real gene id, and a
#' message reports how many did not. Use [set_gene_ids()] to assign or replace
#' gene ids from a table.
#'
#' @return A tibble with class `cnv_panel`, carrying `target_name`, `gene_id`,
#'   coordinates where supplied, and logical `qc_hard` / `qc_soft`.
#' @export
cnv_panel <- function(x,
                      target_col = "target_name",
                      chrom_col  = "chrom",
                      start_col  = "start",
                      end_col    = "end",
                      gene_col   = "gene_id",
                      hard_qc    = NULL,
                      soft_qc    = NULL,
                      qc_reason  = NULL,
                      gene_sep   = ";",
                      gene_map   = NULL,
                      ...) {
  if (is.character(x) && length(x) == 1L && file.exists(x)) x <- read_panel_bed(x)
  x <- tibble::as_tibble(x)
  if (!target_col %in% names(x))
    stop("panel is missing column: ", target_col, call. = FALSE)
  has_gene <- !is.null(gene_col) && gene_col %in% names(x)

  flag <- function(spec) {
    if (is.null(spec)) return(rep(FALSE, nrow(x)))
    if (length(spec) == 1L && spec %in% names(x)) return(x[[spec]] %in% TRUE)
    x[[target_col]] %in% spec
  }

  out <- tibble::tibble(
    target_name = as.character(x[[target_col]]),
    gene_id     = if (has_gene) as.character(x[[gene_col]]) else NA_character_,
    chrom = if (!is.null(chrom_col) && chrom_col %in% names(x)) as.character(x[[chrom_col]]) else NA_character_,
    start = if (!is.null(start_col) && start_col %in% names(x)) as.numeric(x[[start_col]]) else NA_real_,
    end   = if (!is.null(end_col)   && end_col   %in% names(x)) as.numeric(x[[end_col]])   else NA_real_,
    qc_hard = flag(hard_qc),
    qc_soft = flag(soft_qc),
    qc_reason = if (!is.null(qc_reason) && qc_reason %in% names(x))
      as.character(x[[qc_reason]]) else NA_character_)

  extra <- list(...)
  for (nm in names(extra)) {
    v <- extra[[nm]]
    out[[nm]] <- if (length(v) == 1L && v %in% names(x)) x[[v]] else v
  }

  ## Normalise gene ids: trimmed, empty -> NA, multi-gene entries tidied so a
  ## separator with stray spaces still splits.
  g <- trimws(out$gene_id)
  if (!is.null(gene_sep)) {
    g <- vapply(strsplit(ifelse(is.na(g), "", g), gene_sep, fixed = TRUE), function(v) {
      v <- trimws(v); v <- v[nzchar(v)]
      if (length(v)) paste(v, collapse = gene_sep) else NA_character_
    }, character(1))
  }
  g[!is.na(g) & !nzchar(g)] <- NA_character_
  ## No gene: the target is its own locus, under its own name.
  out$gene_annotated <- !is.na(g)
  out$gene_id <- ifelse(is.na(g), out$target_name, g)
  n_na <- sum(!out$gene_annotated)
  if (n_na)
    message(n_na, " of ", nrow(out), " targets have no gene id",
            if (!has_gene) " (no gene column)",
            "; each is its own locus, named by its target name.")

  dup <- out$target_name[duplicated(out$target_name)]
  if (length(dup))
    stop("duplicate target_name in panel: ", paste(utils::head(unique(dup), 5), collapse = ", "),
         call. = FALSE)

  class(out) <- c("cnv_panel", class(out))
  ## NA, not NULL, records "opaque": assigning NULL would delete the attribute
  ## and target_genes() would fall back to the default separator.
  attr(out, "gene_sep") <- if (is.null(gene_sep)) NA_character_ else gene_sep
  if (!is.null(gene_map)) out <- set_gene_ids(out, gene_map, unlisted = "keep")
  out
}

#' Assign gene ids to a loaded panel from a table
#'
#' Sets, or resets, the gene each target belongs to without rebuilding the
#' panel -- for instance to apply a curated annotation, to group flank probes
#' under the locus they flank, or to pool two genes as one locus throughout.
#'
#' A target listed more than once belongs to every gene listed for it (joined
#' with the panel's `gene_sep`). A listed target whose gene is missing or empty
#' reverts to its own target name, as in [cnv_panel()].
#'
#' Changing gene ids changes what `exclude_loci` and every `locus` argument
#' refer to, so apply this before handing the panel to [microhap_cnv()].
#'
#' @param panel A `cnv_panel`.
#' @param map A data frame with target and gene columns.
#' @param target_col,gene_col Column names in `map`.
#' @param unlisted `"keep"` leaves targets absent from `map` as they are;
#'   `"reset"` returns them to their own target name, so `map` becomes the whole
#'   annotation.
#' @return The panel, with `gene_id` and `gene_annotated` updated.
#' @examples
#' p <- cnv_panel(cnv_example$panel)
#' # pool geneB into geneA, so both are one locus everywhere
#' p2 <- set_gene_ids(p, data.frame(target_name = "t025", gene_id = "geneA"))
#' resolve_locus(p2, "geneA")
#' @export
set_gene_ids <- function(panel, map, target_col = "target_name",
                         gene_col = "gene_id", unlisted = c("keep", "reset")) {
  unlisted <- match.arg(unlisted)
  if (!inherits(panel, "cnv_panel"))
    stop("`panel` must be a cnv_panel; build it with cnv_panel() first.", call. = FALSE)
  map <- as.data.frame(map)
  miss <- setdiff(c(target_col, gene_col), names(map))
  if (length(miss))
    stop("`map` is missing column(s): ", paste(miss, collapse = ", "), call. = FALSE)
  sep <- attr(panel, "gene_sep")
  tg  <- as.character(map[[target_col]])
  gn  <- trimws(as.character(map[[gene_col]]))
  gn[!is.na(gn) & !nzchar(gn)] <- NA_character_

  unk <- setdiff(unique(tg), panel$target_name)
  if (length(unk))
    warning(length(unk), " target(s) in `map` are not in the panel: ",
            paste(utils::head(unk, 5), collapse = ", "),
            if (length(unk) > 5) ", ...", call. = FALSE)

  by_t <- split(gn, tg)
  by_t <- by_t[names(by_t) %in% panel$target_name]
  genes <- lapply(by_t, function(v) {
    v <- unique(v[!is.na(v)])
    if (!is.na(sep)) v <- unique(trimws(unlist(strsplit(v, sep, fixed = TRUE))))
    v[nzchar(v)]
  })
  multi <- names(genes)[lengths(genes) > 1]
  if (length(multi) && is.na(sep))
    stop("Target(s) given several genes, but the panel reads gene ids as opaque ",
         "(gene_sep = NULL): ", paste(utils::head(multi, 5), collapse = ", "),
         call. = FALSE)

  i <- match(names(genes), panel$target_name)
  panel$gene_id[i] <- vapply(seq_along(genes), function(k)
    if (length(genes[[k]])) paste(genes[[k]], collapse = sep) else names(genes)[k], character(1))
  panel$gene_annotated[i] <- lengths(genes) > 0
  if (unlisted == "reset") {
    j <- !panel$target_name %in% names(genes)
    panel$gene_id[j] <- panel$target_name[j]
    panel$gene_annotated[j] <- FALSE
  }
  panel
}

## Real gene ids on the panel -- not the target names standing in for missing
## ones, which would make a vector of unannotated target names read as that
## many separate genes.
annotated_genes <- function(panel) {
  ann <- if ("gene_annotated" %in% names(panel)) panel$gene_annotated else rep(TRUE, nrow(panel))
  unique(unlist(target_genes(panel)[ann %in% TRUE]))
}

## Gene ids per target, split on the panel's separator: a list parallel to
## target_name. Every gene lookup goes through this so multi-gene targets are
## read the same way everywhere.
target_genes <- function(panel) {
  sep <- if ("gene_sep" %in% names(attributes(panel))) attr(panel, "gene_sep") else ";"
  g <- as.character(panel$gene_id)
  if (is.na(sep)) return(lapply(g, function(v) if (is.na(v) || !nzchar(v)) character(0) else v))
  lapply(strsplit(ifelse(is.na(g), "", g), sep, fixed = TRUE),
         function(v) { v <- trimws(v); v[nzchar(v)] })
}

#' Read a BED-like panel file
#'
#' Reads the insert BED format used by MIP and amplicon panel design tools, where
#' the fourth column is the target name and an attribute string carries
#' `ID=<gene>`.
#'
#' @param path Path to the file.
#' @param gene_from_attr Extract `gene_id` from an `ID=` attribute if present.
#' @return A tibble suitable for [cnv_panel()].
#' @export
read_panel_bed <- function(path, gene_from_attr = TRUE) {
  ## A plain BED has no header: its first line is already a record. Reading
  ## that as a header silently lost the first target.
  first <- strsplit(sub("^#", "", readLines(path, n = 1L)), "\t")[[1]]
  headerless <- length(first) >= 3L && grepl("^[0-9]+$", first[2]) &&
                grepl("^[0-9]+$", first[3])
  x <- utils::read.delim(path, header = !headerless, check.names = FALSE,
                         stringsAsFactors = FALSE, quote = "")
  if (headerless) {
    std <- c("chrom", "start", "end", "name", "score", "strand")
    names(x) <- c(std, paste0("V", seq_len(max(0L, ncol(x) - 6L)) + 6L))[seq_len(ncol(x))]
  }
  names(x)[1] <- sub("^#", "", names(x)[1])
  nm <- names(x)
  pick <- function(cands, default = NA) {
    hit <- nm[tolower(nm) %in% tolower(cands)]
    if (length(hit)) hit[1] else default
  }
  out <- tibble::tibble(
    target_name = x[[pick(c("newName", "name", "target_name", "target_id", "target"), nm[4])]],
    chrom       = x[[pick(c("chrom", "chromosome", "#chrom"), nm[1])]],
    start       = as.numeric(x[[pick(c("insertStart", "start", "chromStart"), nm[2])]]),
    end         = as.numeric(x[[pick(c("insertStop", "insertEnd", "end", "chromEnd"), nm[3])]]))
  attr_col <- pick(c("geneInfo", "attributes", "info"), NA)
  out$gene_id <- if (gene_from_attr && !is.na(attr_col)) {
    a <- as.character(x[[attr_col]])
    ## The FIRST ID= (a greedy match took the last), cut at ; ] or ::. No ID=
    ## at all is no gene -- not the whole attribute string -- and a literal
    ## ID=NA is how design tools mark an unannotated target.
    has <- !is.na(a) & grepl("(^|[^A-Za-z])ID=", a)
    g <- ifelse(has, sub("::.*$", "", sub("^.*?ID=([^;\\]]*).*$", "\\1", a, perl = TRUE)), NA_character_)
    g[g %in% c("", "NA")] <- NA_character_
    g
  } else NA_character_
  out
}

#' Resolve a locus to the targets it covers
#'
#' Every function that takes a `locus` goes through this, so they all read a
#' locus the same way. A locus may be given as any mix of:
#'
#' \describe{
#'   \item{gene ids}{every target whose `gene_id` matches;}
#'   \item{target names}{those targets;}
#'   \item{regions}{a string `"chrom:start-end"` (commas allowed), or a data
#'     frame with `chrom`, `start` and `end` columns, one region per row. A
#'     target belongs to a region if it overlaps it.}
#' }
#'
#' The result is the union, in panel order. Several gene ids therefore make one
#' pooled locus, which is what a single-locus method such as `$call()` or
#' `$reciprocal()` does with them. To call several loci *separately*, pass them to
#' `$call_segment()` or [locus_span()] as a list.
#'
#' A value that is both a gene id and a target name is read as the gene. An
#' element that matches nothing is an error that names it, rather than being
#' dropped: a silently shortened locus is a different locus from the one asked
#' for. A target with no gene annotation carries its own name as its gene id
#' (see [cnv_panel()]), so it is reached by that name; to group such targets
#' under one gene, use [set_gene_ids()], or give their region.
#'
#' @param panel A `cnv_panel`.
#' @param locus A locus, as described above.
#' @return A character vector of `target_name`, with a `"label"` attribute
#'   naming the locus in outputs.
#' @examples
#' p <- cnv_panel(cnv_example$panel)
#' resolve_locus(p, "geneA")
#' resolve_locus(p, c("geneA", "geneB"))            # one pooled locus
#' resolve_locus(p, "chr3:398000-401000")         # geneA by region
#' @export
resolve_locus <- function(panel, locus) {
  m <- match_locus(panel, locus)
  if (length(m$unmatched))
    stop("Not found in the panel: ",
         paste(utils::head(m$unmatched, 10), collapse = ", "),
         if (length(m$unmatched) > 10) paste0(" (and ", length(m$unmatched) - 10, " more)"),
         ". A locus is given by gene_id, target_name, or a region ",
         "\"chrom:start-end\".", call. = FALSE)
  structure(m$targets, label = locus_label(locus))
}

## The matching behind resolve_locus(), reporting what did not match instead of
## failing, so exclude_loci can warn about stray entries without stopping.
match_locus <- function(panel, locus) {
  tn <- panel$target_name
  by_region <- function(ch, s, e) {
    hit <- !is.na(panel$chrom) & panel$chrom == ch &
           !is.na(panel$start) & !is.na(panel$end) &
           panel$start < e & panel$end > s
    tn[hit]
  }
  if (is.data.frame(locus)) {
    miss <- setdiff(c("chrom", "start", "end"), names(locus))
    if (length(miss))
      stop("A region table needs columns chrom, start and end; missing: ",
           paste(miss, collapse = ", "), call. = FALSE)
    hits <- lapply(seq_len(nrow(locus)), function(i)
      by_region(as.character(locus$chrom[i]), as.numeric(locus$start[i]),
                as.numeric(locus$end[i])))
    un <- sprintf("%s:%s-%s", locus$chrom, locus$start, locus$end)[lengths(hits) == 0]
    return(list(targets = tn[tn %in% unlist(hits)], unmatched = un))
  }
  if (is.list(locus)) {
    parts <- lapply(locus, function(l) match_locus(panel, l))
    got <- unlist(lapply(parts, `[[`, "targets"))
    return(list(targets = tn[tn %in% got],
                unmatched = unlist(lapply(parts, `[[`, "unmatched"))))
  }
  x <- as.character(locus)
  tg <- target_genes(panel)
  genes <- unique(unlist(tg))
  rx <- "^([^:]+):([0-9,]+)-([0-9,]+)$"
  hits <- lapply(x, function(e) {
    if (is.na(e) || !nzchar(e)) return(character(0))
    if (e %in% genes) return(tn[vapply(tg, function(v) e %in% v, logical(1))])
    if (e %in% tn) return(e)
    if (grepl(rx, e)) {
      num <- function(i) as.numeric(gsub(",", "", sub(rx, i, e)))
      return(by_region(sub(rx, "\\1", e), num("\\2"), num("\\3")))
    }
    character(0)
  })
  list(targets = tn[tn %in% unlist(hits)],
       unmatched = ifelse(is.na(x), "NA", x)[lengths(hits) == 0])
}

## How a locus is named in outputs: the value itself when there is one, the
## values joined when there are a few, and a count beyond that.
locus_label <- function(locus) {
  x <- if (is.data.frame(locus)) sprintf("%s:%s-%s", locus$chrom, locus$start, locus$end)
       else as.character(unlist(locus))
  if (length(x) == 1L) x
  else if (length(x) <= 3L) paste(x, collapse = "+")
  else paste0(x[1], "+", length(x) - 1L, "_more")
}

#' Genomic geometry of a locus or set of probes
#'
#' Reports the span the probes cover, the largest gap between adjacent probes,
#' and — for two or more loci — the distance between them. Useful for judging
#' whether a set of co-called probes represents a contiguous segment or scattered
#' positions, and for stating how far a confirmatory locus sits from the primary
#' one.
#'
#' @param panel A `cnv_panel`.
#' @param loci A gene id, a vector of target ids, or a list of loci in any form
#'   [resolve_locus()] accepts. List names become the `locus` labels.
#' @return A tibble with one row per locus, plus `gap_to_next` where more than
#'   one locus is given and they share a chromosome.
#' @export
locus_span <- function(panel, loci) {
  ## A character vector is ambiguous: c("geneA", "geneB") is two loci, but
  ## c("t019", "t020") is one locus given by its probes. Gene ids win, because
  ## a vector of them is what call_segment() passes. Give a list to be explicit.
  if (is.data.frame(loci)) loci <- list(loci)
  if (!is.list(loci))
    loci <- if (length(loci) > 1L && all(loci %in% annotated_genes(panel))) as.list(loci)
            else list(loci)
  nm <- names(loci)
  rows <- lapply(seq_along(loci), function(i) {
    l <- loci[[i]]
    p <- panel[panel$target_name %in% resolve_locus(panel, l), ]
    p <- p[order(p$start), ]
    gaps <- if (nrow(p) > 1) p$start[-1] - p$end[-nrow(p)] else NA_real_
    tibble::tibble(
      locus = if (!is.null(nm) && nzchar(nm[i])) nm[i] else locus_label(l),
      chrom = p$chrom[1], n_probes = nrow(p),
      start = min(p$start, na.rm = TRUE), end = max(p$end, na.rm = TRUE),
      span_bp = max(p$end, na.rm = TRUE) - min(p$start, na.rm = TRUE),
      max_probe_gap_bp = if (all(is.na(gaps))) NA_real_ else max(gaps, na.rm = TRUE))
  })
  out <- dplyr::bind_rows(rows)
  if (nrow(out) > 1) {
    out <- out[order(out$chrom, out$start), ]
    out$gap_to_next <- c(
      ifelse(out$chrom[-nrow(out)] == out$chrom[-1],
             out$start[-1] - out$end[-nrow(out)], NA_real_), NA_real_)
  }
  out
}

#' @export
print.cnv_panel <- function(x, ...) {
  n_na <- if ("gene_annotated" %in% names(x)) sum(!x$gene_annotated) else 0L
  cat("<cnv_panel> ", nrow(x), " targets, ", length(annotated_genes(x)),
      " genes", if (n_na) paste0(", ", n_na, " unannotated targets (each its own locus)"),
      "\n", sep = "")
  if (any(x$qc_hard)) cat("  hard QC failed: ", sum(x$qc_hard),
                          " (never used)\n", sep = "")
  if (any(x$qc_soft)) cat("  soft QC failed: ", sum(x$qc_soft),
                          " (not used for normalisation/clustering; still callable)\n", sep = "")
  if (!all(is.na(x$chrom)))
    cat("  coordinates on ", dplyr::n_distinct(x$chrom[!is.na(x$chrom)]),
        " contig(s)\n", sep = "")
  NextMethod()
}
