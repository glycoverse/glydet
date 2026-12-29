#' Quantify mutually exclusive motif contexts
#'
#' Split motif occurrences by their immediate children before applying the
#' linear weights used by [quantify_motifs()]. Glycoproteomic data are
#' quantified separately by protein and glycosite.
#'
#' @inheritParams quantify_motifs
#' @param method Either `"relative"` (default) or `"absolute"` as in [quantify_motifs()].
#' @param motifs Motif names, patterns, parsed structures or a specification
#'   accepted by [glymotif::motif_dag()].
#' @param alignments Optional per-motif alignment as in [glymotif::motif_dag()].
#'
#' @details
#' The motif vocabulary and containment graph are determined once from the
#' input structures. A fixed topology is sufficient for generic motifs such
#' as `Hex(??-?)HexNAc(??-`. Use fully unlinked patterns or explicitly set
#' `ignore_linkages = TRUE`. These counts describe residue classes and branches.
#' They do not distinguish specific isomers, linkages or anomers. Missing
#' structures and floating groups cannot define mutually exclusive occurrences.
#' A part counts occurrences of
#' its parent, even when a child has several copies of the parent. Only the
#' observed combinations and an explicit own part are materialized. A leaf
#' has just its own part. The full set of columns is shared across sites.
#'
#' Absolute values sum abundance times occurrence count. Relative values
#' divide that sum by the total observed abundance in the glycome or site.
#' Both exclude missing observations from sums, as in [quantify_motifs()].
#' A context with carriers but no measured carrier is missing, even if
#' unrelated glycans were measured. A context with no structural carrier
#' contributes zero. An entirely unmeasured sample at a site has missing
#' values throughout. A measured zero total gives absolute zeros and
#' undefined relative values. For complete partitions the sum equals
#' the corresponding marginal. Do not replace missing parts with zeros
#' for log-ratio analysis.
#'
#' @returns A `SummarizedExperiment` with original sample order, `colData()`
#'   and metadata. The first assay, `abundance`, contains linear part values.
#'   `n_observed` counts measured carrier rows, including measured zeros.
#'   `reference` is the glycome or site total in assay units (one for
#'   defined relative profiles) for log-ratio comparisons.
#'
#'   `rowData()` contains `parent_id` (site-specific), `parent` (motif ID),
#'   `motif_structure`, `alignment`, `part_id` (within the vocabulary),
#'   `context`, `children`, `own`, `n_parts`, `n_carriers`, and site
#'   identifiers and annotations where applicable. Row names identify parts
#'   across sites. `metadata()$motif_decomposition` records the source assay,
#'   feature order and structures, part count matrix, graph nodes and edges,
#'   method, input residue resolution (`mono_type`), effective topology-only
#'   matching (`topology_only`) and linkage policy. This records the original construction even
#'   after subsetting. Keep all rows for each parent used in downstream tests.
#'
#' @seealso [glymotif::motif_parts()], [quantify_motifs()]
#' @examples
#' library(SummarizedExperiment)
#' g <- glyparse::auto_parse(c("Gal(b1-4)GlcNAc", "Neu5Ac(a2-3)Gal(b1-4)GlcNAc"))
#' x <- glyexp::GlycomicSE(
#'   matrix(c(2, 8, 6, 4), 2, dimnames = list(c("g1", "g2"), c("s1", "s2"))),
#'   rowData = S4Vectors::DataFrame(
#'     glycan_structure = g, glycan_composition = glyrepr::as_glycan_composition(g)
#'   ),
#'   metadata = list(glycan_type = "N")
#' )
#' motifs <- c(LacNAc = "Gal(b1-4)GlcNAc", sialyl = "Neu5Ac(a2-3)Gal(b1-4)GlcNAc")
#' parts <- decompose_motifs(x, motifs)
#' assay(parts)[rowData(parts)$parent == "LacNAc", ]
#'
#' # Generic topologies at individual glycosites
#' topology <- c(
#'   HN = "Hex(??-?)HexNAc(??-",
#'   SHN = "NeuAc(??-?)Hex(??-?)HexNAc(??-"
#' )
#' gp <- glyexp::real_experiment[1:20, ]
#' decompose_motifs(gp, topology, ignore_linkages = TRUE)
#' @export
decompose_motifs <- function(
  exp,
  motifs,
  method = "relative",
  alignments = NULL,
  ignore_linkages = FALSE
) {
  .assert_data_container(exp)
  .assert_linear_abundance_scale(exp)
  exp <- .as_glyco_se(exp)
  checkmate::assert_choice(method, c("absolute", "relative"))
  site <- glyexp::is_glycoproteomic_se(exp)
  keys <- if (site) c("protein", "protein_site") else character()
  .check_var_info_cols(exp, c("glycan_structure", keys))
  info <- .get_var_info(exp)
  x <- .get_expr_mat(exp)
  if (!nrow(x) || !ncol(x) || any(is.infinite(x)) || any(x < 0, na.rm = TRUE)) {
    cli::cli_abort(
      "Supply non-negative finite linear abundances or NA in a non-empty experiment."
    )
  }
  if (
    site &&
      (anyNA(info$protein) ||
        anyNA(info$protein_site) ||
        any(!nzchar(info$protein)))
  ) {
    cli::cli_abort("Each feature needs a protein and protein_site.")
  }
  dag <- glymotif::motif_dag(
    info$glycan_structure,
    motifs,
    alignments = alignments,
    ignore_linkages = ignore_linkages
  )
  partition <- glymotif::motif_parts(dag)
  counts <- partition$counts
  rownames(counts) <- rownames(exp)
  parts <- partition$parts
  parts$trait <- parts$part_id
  idx <- match(parts$parent, dag$nodes$motif)
  parts$motif_structure <- dag$nodes$motif_structure[idx]
  parts$alignment <- dag$nodes$alignment[idx]
  parts$n_parts <- tabulate(idx, nrow(dag$nodes))[idx]

  splits <- if (site) .glycosite_indices(info) else list(seq_len(nrow(x)))
  quantifiers <- .motif_quantifiers(parts$part_id, method)
  blocks <- lapply(splits, function(rows) {
    .quantify_parts(
      x[rows, , drop = FALSE],
      counts[rows, , drop = FALSE],
      parts,
      quantifiers,
      method,
      info[rows[1], keys, drop = FALSE]
    )
  })
  rows <- dplyr::bind_rows(lapply(blocks, `[[`, "rows"))
  if (site) {
    annotations <- .get_glycosite_var_info(info)
    keep <- union(keys, setdiff(names(annotations), names(rows)))
    rows <- dplyr::left_join(rows, annotations[keep], by = keys)
  }
  assays <- lapply(c("abundance", "n_observed", "reference"), function(field) {
    do.call(rbind, unname(lapply(blocks, `[[`, field)))
  })
  names(assays) <- c("abundance", "n_observed", "reference")

  meta <- S4Vectors::metadata(exp)
  meta$exp_type <- if (site) "traitproteomics" else "traitomics"
  meta$scale <- "raw"
  meta$motif_decomposition <- list(
    method = method,
    mono_type = dag$mono_type,
    topology_only = dag$topology_only,
    ignore_linkages = ignore_linkages,
    source_assay = SummarizedExperiment::assayNames(exp)[1],
    source_ids = rownames(exp),
    source = info[c(keys, "glycan_structure")],
    nodes = dag$nodes,
    edges = dag$edges,
    counts = counts
  )
  SummarizedExperiment::SummarizedExperiment(
    assays = assays,
    rowData = S4Vectors::DataFrame(
      rows,
      row.names = rownames(assays$abundance),
      check.names = FALSE
    ),
    colData = SummarizedExperiment::colData(exp),
    metadata = meta
  )
}

.quantify_parts <- function(x, counts, parts, quantifiers, method, site) {
  abundance <- .derive_traits_mat(x, quantifiers, tibble::as_tibble(counts))
  measured <- !is.na(x)
  carriers <- counts > 0L
  n_observed <- crossprod(carriers, measured)
  parts$n_carriers <- as.integer(colSums(carriers))
  abundance[n_observed == 0 & parts$n_carriers > 0L] <- NA_real_
  total <- colSums(x, na.rm = TRUE)
  total[colSums(measured) == 0L] <- NA_real_
  abundance[, is.na(total)] <- NA_real_
  if (method == "relative") {
    total <- ifelse(total > 0, 1, NA_real_)
  }
  reference <- matrix(total, nrow(parts), ncol(x), byrow = TRUE)

  prefix <- ""
  if (ncol(site)) {
    parts$protein <- site$protein
    parts$protein_site <- site$protein_site
    # Length-prefix both components so punctuation in labels is harmless.
    prefix <- paste0(
      nchar(as.character(site$protein)),
      ":",
      site$protein,
      nchar(as.character(site$protein_site)),
      ":",
      site$protein_site,
      ":"
    )
  }
  parts$parent_id <- paste0(prefix, parts$parent)
  ids <- paste0(prefix, parts$part_id)
  dimnames(abundance) <- dimnames(n_observed) <- dimnames(reference) <- list(
    ids,
    colnames(x)
  )
  list(
    rows = parts,
    abundance = abundance,
    n_observed = n_observed,
    reference = reference
  )
}
