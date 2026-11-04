## Gene Ontology for S. cerevisiae: ORF -> GO term mappings, pinnable.
##
## Moved here 2026-10-21 from two places that should not have been holding it:
##   build_gene2go()        2025_jan/R/stats_enrichment.R:17-31
##   the snapshot builder   ms_final5/freeze/07_go_annotation.R
##   the frozen reader      ms_final5/R/go_annotation.R
##
## ms_final5 reimplemented build_gene2go() against a frozen dump because
## org.Sc.sgd.db ships a new ORF->GO mapping with every Bioconductor release, twice
## a year, so the same script on the same input gives different enrichment results
## on a different machine. That problem is a property of the annotation database,
## not of one manuscript, so the fix belongs here and every consumer gets it.
##
## run_goseq_ora() deliberately did NOT move. Its signature wants gene_scores from
## score_weighted_binom() with GENEID/padj/z and a bias column that is n_variants or
## a forecast_be-weighted count. That is one screen's gene-level output, not yeast
## genomics.

.YA_GO <- new.env(parent = emptyenv())

#' Snapshot the GO annotation so results stop moving with the installed release.
#'
#' Dumps the full ORF-to-GO mapping in both direct and DAG-propagated form, the GO
#' term names from GO.db, and the versions of both packages. Run it once; pass the
#' result to [build_gene2go()] or [go_terms()] forever after.
#'
#' @param path Optional. Where to write the snapshot as `.qs`. Returned invisibly
#'   either way.
#' @return A list with `direct`, `propagated`, `terms` and `versions`.
#' @export
snapshot_go_annotation <- function(path = NULL) {
  for (p in c("org.Sc.sgd.db", "GO.db", "AnnotationDbi"))
    if (!requireNamespace(p, quietly = TRUE))
      stop("snapshot_go_annotation() needs ", p, call. = FALSE)

  db   <- getExportedValue("org.Sc.sgd.db", "org.Sc.sgd.db")
  orfs <- AnnotationDbi::keys(db, keytype = "ORF")

  ## NOT unique(). AnnotationDbi::select() returns one row per GO EVIDENCE CODE, so a
  ## gene annotated to the same term by three methods yields three rows, and the
  ## split() in build_gene2go() hands that term to the enrichment three times.
  ## De-duplicating changes the totals (1,654 entries -> 1,222 on a 400-gene sample)
  ## and would move every enrichment count ever produced against this mapping. The
  ## duplication is the historical behaviour and is preserved on purpose.
  grab <- function(cols) {
    m <- suppressMessages(AnnotationDbi::select(db, keys = orfs, columns = cols,
                                                keytype = "ORF"))
    m <- m[!is.na(m[[cols[1]]]), c("ORF", cols), drop = FALSE]
    m
  }
  direct <- grab(c("GO", "ONTOLOGY"))
  propag <- grab(c("GOALL", "ONTOLOGYALL"))

  gid <- unique(c(direct$GO, propag$GOALL))
  terms <- data.frame(GO = gid,
                      term = unname(AnnotationDbi::Term(gid)),
                      ontology = unname(AnnotationDbi::Ontology(gid)),
                      stringsAsFactors = FALSE)

  out <- list(direct = direct, propagated = propag, terms = terms,
              versions = c(org.Sc.sgd.db = as.character(utils::packageVersion("org.Sc.sgd.db")),
                           GO.db         = as.character(utils::packageVersion("GO.db")),
                           yeastannot    = as.character(utils::packageVersion("yeastannot")),
                           snapshot_date = format(Sys.Date())))
  if (!is.null(path)) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    qs2::qs_save(out, path)
    message("wrote GO snapshot: ", path, "  (org.Sc.sgd.db ", out$versions[["org.Sc.sgd.db"]], ")")
  }
  invisible(out)
}

.resolve_go <- function(annotation) {
  if (is.list(annotation)) return(annotation)
  if (is.character(annotation)) {
    if (!file.exists(annotation))
      stop("GO snapshot not found: ", annotation,
           "\n  Build one with snapshot_go_annotation(path).", call. = FALSE)
    key <- normalizePath(annotation)
    if (is.null(.YA_GO[[key]])) assign(key, qs2::qs_read(annotation), envir = .YA_GO)
    return(.YA_GO[[key]])
  }
  NULL
}

#' Gene to GO-term mapping.
#'
#' @param genes Character vector of ORF ids (the universe).
#' @param ontology `"BP"`, `"MF"`, `"CC"` or `"ALL"`. Filter the mapping to one
#'   ontology, because goseq ignores `test.cats` when `gene2cat` is supplied.
#' @param propagate Walk the GO DAG upward (`GOALL`) rather than taking direct
#'   annotations only. `FALSE` is the leaf-level default every existing caller was
#'   written against. At leaf level a yeast gene carries a median of 3 BP terms
#'   against 26 propagated, so 82% of leaf terms hold fewer than 10 genes and the
#'   evidence for one pathway is split across sets too small to test. Pass `TRUE`
#'   for pathway-scale sets.
#' @param annotation `NULL` to query org.Sc.sgd.db live, a path to a snapshot from
#'   [snapshot_go_annotation()], or the snapshot object itself. Use a snapshot for
#'   anything whose numbers have to reproduce.
#' @return Named list: ORF -> character vector of GO ids.
#' @export
build_gene2go <- function(genes, ontology = c("BP", "MF", "CC", "ALL"),
                          propagate = FALSE, annotation = NULL) {
  ontology <- match.arg(ontology)
  cols <- if (propagate) c("GOALL", "ONTOLOGYALL") else c("GO", "ONTOLOGY")

  a <- .resolve_go(annotation)
  if (is.null(a)) {
    if (!requireNamespace("org.Sc.sgd.db", quietly = TRUE))
      stop("build_gene2go() needs org.Sc.sgd.db, or a snapshot via `annotation=`.",
           call. = FALSE)
    db <- getExportedValue("org.Sc.sgd.db", "org.Sc.sgd.db")
    go_map <- AnnotationDbi::select(db, keys = genes, columns = cols, keytype = "ORF")
    go_map <- go_map[!is.na(go_map[[cols[1]]]), , drop = FALSE]
  } else {
    go_map <- if (propagate) a$propagated else a$direct
    go_map <- go_map[go_map$ORF %in% genes, , drop = FALSE]
  }

  if (ontology != "ALL") go_map <- go_map[go_map[[cols[2]]] == ontology, , drop = FALSE]
  split(go_map[[cols[1]]], go_map$ORF)
}

#' GO id to term name and ontology.
#'
#' @param ids Optional character vector of GO ids; all of them when omitted.
#' @param annotation As in [build_gene2go()]. GO.db versions with Bioconductor in
#'   the same way org.Sc.sgd.db does, so term names move too.
#' @return A plain data.frame with `GO`, `term`, `ontology` -- always, whatever the
#'   snapshot happens to hold.
#' @export
go_terms <- function(ids = NULL, annotation = NULL) {
  a <- .resolve_go(annotation)
  if (is.null(a)) {
    if (!requireNamespace("GO.db", quietly = TRUE))
      stop("go_terms() needs GO.db, or a snapshot via `annotation=`.", call. = FALSE)
    if (is.null(ids)) stop("go_terms() needs `ids` when reading GO.db live.", call. = FALSE)
    return(data.frame(GO = ids, term = unname(AnnotationDbi::Term(ids)),
                      ontology = unname(AnnotationDbi::Ontology(ids)),
                      stringsAsFactors = FALSE))
  }
  tm <- if (is.null(ids)) a$terms else a$terms[a$terms$GO %in% ids, , drop = FALSE]
  ## RETURN CLASS MUST NOT DEPEND ON THE SNAPSHOT. a$terms is whatever was serialised,
  ## and snapshots built before 2026-10-21 stored a data.table while the current
  ## snapshot_go_annotation() builds a data.frame. Both are data.frames to `$`, so
  ## callers using tm$term never noticed -- but `tm[i, "term"]` is a character vector
  ## from one and a one-column data.table from the other, and the live GO.db branch
  ## above has always returned a plain data.frame. Normalising here makes the
  ## documented contract hold for every snapshot vintage.
  ##
  ## Two attributes have to go with the class, or the normalisation is cosmetic.
  ## Row names: subsetting a data.frame carries the ORIGINAL row indices through,
  ## subsetting a data.table renumbers from 1, and the live branch numbers from 1.
  ## .internal.selfref: as.data.frame() on a data.table leaves data.table's own
  ## pointer attached, so the result still is not identical() to the same three
  ## columns built here. Both are stripped so every path returns the same object.
  tm <- as.data.frame(tm, stringsAsFactors = FALSE)
  attr(tm, ".internal.selfref") <- NULL
  row.names(tm) <- NULL
  tm
}

#' Versions the GO snapshot was built from.
#' @param annotation Path to, or object of, a snapshot.
#' @export
go_annotation_versions <- function(annotation) {
  a <- .resolve_go(annotation)
  if (is.null(a)) stop("go_annotation_versions() needs a snapshot.", call. = FALSE)
  a$versions
}
