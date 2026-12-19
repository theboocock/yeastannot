## Reading registered data artifacts.
##
## Callers name an artifact; this file decides where it lives and how to read it.
## No analysis script should ever contain a path to a data file again -- that is
## the point. `grep -rn 'data/' analysis/` returning nothing is the test.
##
## There are two roots, because artifacts split into two lifetimes (see
## data_registry.R):
##
##   screen     moves with the analysis that reports it
##   reference  shared across screens, and external alongside it
##
## Each resolves in the same order, first hit wins:
##   1. options(baseeditor.<tier>_root = )   session override, highest precedence
##   2. BASEEDITOR_<TIER>_ROOT               environment, for batch and cluster runs
##   3. the repo's data/ directory           the default while everything is one tree
##
## The point of (1) and (2) is that moving the screen data somewhere else is a
## configuration change, not an edit to sixteen scripts.

.be_cache <- new.env(parent = emptyenv())

.be_repo_data <- function() {
  d <- getwd()
  for (i in 1:6) {
    if (file.exists(file.path(d, "DESCRIPTION")) && dir.exists(file.path(d, "data")))
      return(file.path(d, "data"))
    p <- dirname(d); if (p == d) break; d <- p
  }
  file.path(getwd(), "data")
}

#' Where a tier's artifacts are read from.
#'
#' @param tier "screen", "reference" or "external".
#' @export
be_data_root <- function(tier = c("screen", "reference", "external")) {
  tier <- match.arg(tier)
  ## external lives beside reference: both are shared and read-only
  key <- if (tier == "external") "reference" else tier
  o <- getOption(paste0("baseeditor.", key, "_root"))
  if (!is.null(o)) return(o)
  e <- Sys.getenv(paste0("BASEEDITOR_", toupper(key), "_ROOT"), "")
  if (nzchar(e)) return(e)
  .be_repo_data()
}

#' Absolute path to a registered artifact, without reading it.
#'
#' Use for the few artifacts that are not R objects -- a sqlite TxDb, a FASTA --
#' where the consumer needs a path to hand to another reader.
#' @export
be_data_path <- function(name) {
  reg <- be_registry()
  i <- match(name, reg$name)
  if (is.na(i))
    stop("unknown artifact '", name, "'. See be_registry() for the ", nrow(reg),
         " registered names.", call. = FALSE)
  file.path(be_data_root(reg$tier[i]), reg$path[i])
}

#' Read a registered data artifact.
#'
#' Memoised per session: the second call for the same artifact is free, which is
#' what lets a script ask for exactly what it needs instead of sourcing a loader
#' that builds everything.
#'
#' @param name registry name; see be_registry().
#' @param reload re-read from disk, discarding the memoised copy.
#' @export
be_data <- function(name, reload = FALSE) {
  if (!reload && !is.null(.be_cache[[name]])) return(.be_cache[[name]])
  reg <- be_registry()
  i <- match(name, reg$name)
  if (is.na(i))
    stop("unknown artifact '", name, "'. See be_registry().", call. = FALSE)
  p <- be_data_path(name)
  if (!file.exists(p))
    stop("artifact '", name, "' not found at\n  ", p,
         "\n  tier    : ", reg$tier[i],
         "\n  built by: ", reg$builder[i],
         "\n  Point at it with options(baseeditor.",
         if (reg$tier[i] == "external") "reference" else reg$tier[i],
         "_root = \"...\")", call. = FALSE)
  obj <- switch(tolower(tools::file_ext(p)),
    qs   = qs2::qs_read(p),
    rds  = readRDS(p),
    csv  = data.table::fread(p),
    gz   = data.table::fread(p),
    stop("artifact '", name, "' is not an R object (", basename(p),
         "). Use be_data_path() and read it with the right reader.", call. = FALSE))
  assign(name, obj, envir = .be_cache)
  obj
}

#' Which artifacts are resolvable right now.
#'
#' Run before a long job: it answers "will this fall over in twenty minutes
#' because something is not where the options say it is".
#' @export
be_data_status <- function(tier = NULL) {
  reg <- be_registry(tier)
  reg$resolved <- vapply(reg$name, function(n)
    file.exists(be_data_path(n)), logical(1))
  reg$MB <- vapply(reg$name, function(n) {
    p <- be_data_path(n); if (file.exists(p)) round(file.size(p) / 1e6, 1) else NA_real_
  }, numeric(1))
  reg[, c("name", "tier", "resolved", "MB", "optional", "builder")]
}
