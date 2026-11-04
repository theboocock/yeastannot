## The front door: a reference you can load from anywhere, and a variant
## annotator that does not assume its caller is a base-editor screen.
##
## WHAT THIS REPLACES. annotated_be_coding() hardcoded
## import.gff3("data/yeast_ref/...") and, when the TxDb was absent, saveDb() one
## into whoever called it. Both resolve against getwd(), so the entry point only
## worked from the pipeline repo and its failure mode elsewhere was to silently
## grow a data/ tree. It also demanded `gUID`, `eUID` and `guide` columns, two of
## which it never reads.
##
## THE GUIDE COUPLING WAS COSMETIC. gUID appears in 20 of this package's files and
## 75 times in ref_pc_tracker.R alone, but its structure is never parsed here --
## every tstrsplit(gUID, "_") lives in yeastedit, where "this id encodes a
## protospacer and a strand" actually means something. In yeastannot it is just
## the name of the row key, so it can be any column. tools/proteome_wide already
## proved the capability by pushing 57,365,047 synthetic SNVs through this
## annotator with no screen and no real guides; it just had to invent gUIDs first.

.YA_REF <- new.env(parent = emptyenv())

#' The S. cerevisiae reference this package ships.
#'
#' Reads the GFF and TxDb vendored in `inst/extdata`, so it resolves identically
#' from any working directory and from any package that depends on this one.
#' Memoised per session. Never writes.
#'
#' @param release Reference release. Only `"R64-5-1_20240529"` is vendored; any
#'   other value is an error rather than a silent fallback, because a function
#'   that accepts a release argument it cannot honour is worse than one that does
#'   not accept it at all.
#' @return list(gff, txdb, genome, release, extdata)
#' @export
yeast_reference <- function(release = "R64-5-1_20240529") {
  if (!identical(release, "R64-5-1_20240529"))
    stop("only R64-5-1_20240529 is vendored; got '", release, "'", call. = FALSE)
  if (!is.null(.YA_REF$obj)) return(.YA_REF$obj)

  ex <- system.file("extdata", package = "yeastannot")
  if (!nzchar(ex) || !dir.exists(ex))
    stop("yeastannot's inst/extdata is missing; the package is not installed correctly",
         call. = FALSE)
  gff_p  <- file.path(ex, sprintf("saccharomyces_cerevisiae_%s.gff.gz", release))
  txdb_p <- file.path(ex, sprintf("txdb_%s.sqlite", release))
  for (p in c(gff_p, txdb_p))
    if (!file.exists(p)) stop("vendored reference file missing: ", p, call. = FALSE)

  obj <- list(
    gff     = rtracklayer::import.gff3(gff_p),
    txdb    = AnnotationDbi::loadDb(txdb_p),
    genome  = BSgenome.Scerevisiae.UCSC.sacCer3::BSgenome.Scerevisiae.UCSC.sacCer3,
    release = release,
    extdata = ex
  )
  assign("obj", obj, envir = .YA_REF)
  obj
}

#' Annotate a variant table.
#'
#' Runs `predictCoding()` over the coding variants and the nearest-gene /
#' noncoding classifier over the rest. Nothing here is specific to base editing,
#' or to editing at all: the input is positions and alleles.
#'
#' @param variants data.frame with `chr`, `pos`, `REF`, `ALT`. REF and ALT must be
#'   the same length as each other; multi-base substitutions are supported and are
#'   36% of a typical base-editor callset. Indels are not.
#' @param id_col Name of the row-key column. Any name; it is carried through and
#'   never interpreted.
#' @param reference From [yeast_reference()]. Loaded once if omitted.
#' @param carry Extra columns to pass through untouched.
#' @param assignment Noncoding gene assignment, `"cds"` (default) or `"gene"`.
#'   See [build_assignment_bodies()].
#' @return list(df, conflict_raw, noncoding_targets_long), with `id_col` restored.
#' @export
annotate_variants <- function(variants,
                              id_col     = "id",
                              reference  = NULL,
                              carry      = NULL,
                              assignment = c("cds", "gene")) {
  assignment <- match.arg(assignment)
  variants <- as.data.frame(variants)

  need <- c("chr", "pos", "REF", "ALT", id_col)
  miss <- setdiff(need, names(variants))
  if (length(miss))
    stop("annotate_variants() needs column(s): ", paste(miss, collapse = ", "),
         call. = FALSE)
  if (anyNA(variants[[id_col]]))
    stop("`", id_col, "` has NA values; the row key must be complete", call. = FALSE)
  if (anyDuplicated(variants[[id_col]]))
    stop("`", id_col, "` is not unique; it is used as the row key", call. = FALSE)
  bad <- nchar(variants$REF) != nchar(variants$ALT)
  if (any(bad))
    stop(sprintf("REF and ALT differ in length for %d row(s) (e.g. %s>%s). Indels are not supported.",
                 sum(bad), variants$REF[which(bad)[1]], variants$ALT[which(bad)[1]]),
         call. = FALSE)

  ## The machinery below is written against gUID/eUID/guide. gUID is the row key;
  ## eUID and guide are carried and never read, so they are filled rather than
  ## demanded of the caller.
  internal <- variants
  internal$gUID <- as.character(variants[[id_col]])
  if (!"eUID"  %in% names(internal)) internal$eUID  <- NA_character_
  if (!"guide" %in% names(internal)) internal$guide <- NA_character_

  keep <- unique(c("chr", "pos", "REF", "ALT", "gUID", "eUID", "guide", carry))
  res <- annotated_be_coding(internal[, intersect(keep, names(internal)), drop = FALSE],
                             reference = reference, assignment = assignment)

  ## hand the caller back their own key name
  if (!identical(id_col, "gUID")) {
    res <- lapply(res, function(x) {
      if (is.data.frame(x) && "gUID" %in% names(x))
        names(x)[names(x) == "gUID"] <- id_col
      x
    })
  }
  res
}

#' Path to a file vendored in this package.
#'
#' The reference tier ships inside the package (17 MB, `inst/extdata`), so the
#' loaders that consume it should resolve through here rather than through a
#' path relative to the caller's working directory. That is the difference
#' between a package and a directory you have to stand in.
#'
#' @param ... path components under `inst/extdata`.
#' @param required error if absent (default) rather than returning "".
#' @export
ya_extdata <- function(..., required = TRUE) {
  p <- system.file("extdata", ..., package = "yeastannot")
  if (required && (!nzchar(p) || !file.exists(p)))
    stop("vendored file not found in yeastannot/inst/extdata: ",
         file.path(...), call. = FALSE)
  p
}

#' Where screened caches are written.
#'
#' A screened cache is a reference feature intersected with one particular
#' variant set: `provean_screen.qs` is PROVEAN restricted to the variants you
#' asked about, not PROVEAN. It is therefore derived, per-caller, and disposable.
#'
#' THE OLD BEHAVIOUR WAS `"data/cache"` RELATIVE TO getwd(), which meant the
#' package wrote into whichever directory it happened to be called from. Running
#' it from another tree grew a `data/cache` there; running it with that path
#' symlinked into the pipeline repo would have written into the pipeline repo.
#' Neither is something a library should do.
#'
#' Resolution order, first hit wins:
#'   1. the `dir` argument
#'   2. `options(yeastannot.cache_dir = )`      session, highest precedence
#'   3. `YEASTANNOT_CACHE_DIR`                  environment, for batch and cluster
#'   4. `tools::R_user_dir("yeastannot", "cache")`   the R standard, XDG-aware
#'
#' SET IT PER VARIANT SET. The default is one directory per user, so two
#' different screens annotated on the same machine would overwrite each other's
#' screened caches. Anything running more than one variant set should scope the
#' cache explicitly, which is what the pipeline does.
#'
#' @param dir explicit directory; created if absent.
#' @param create make the directory (default TRUE).
#' @return the resolved path.
#' @export
ya_cache_dir <- function(dir = NULL, create = TRUE) {
  p <- dir
  if (is.null(p)) p <- getOption("yeastannot.cache_dir")
  if (is.null(p)) { e <- Sys.getenv("YEASTANNOT_CACHE_DIR", ""); if (nzchar(e)) p <- e }
  if (is.null(p)) p <- tools::R_user_dir("yeastannot", "cache")
  if (create && !dir.exists(p)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

#' Path to a named screened cache.
#' @param name file name, e.g. `"provean_screen.qs"`.
#' @param dir  see [ya_cache_dir()].
#' @export
ya_cache <- function(name, dir = NULL) file.path(ya_cache_dir(dir), name)
