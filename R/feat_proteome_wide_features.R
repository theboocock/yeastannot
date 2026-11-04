## load_proteome_wide_features.R
##
## Thin loaders that read the raw tool outputs directly, bypassing the screen-
## filtered caches (`*_screen.qs`) used by the canonical load_*() family.
## Used by tools/proteome_wide/ to score feature columns across the full yeast
## proteome universe (per_residue.tsv / per_substitution_*.tsv).
##
## Naming convention: each function returns a data.table with stable join keys
##   per-residue:       GENEID, PROTEINLOC
##   per-substitution:  GENEID, PROTEINLOC, REFAA, VARAA
##   per-position:      CHROM, POS, REF, ALT
##
## Blocklists for sequence-alignment mismatches are applied here, matching the
## screen-side loaders' behavior so feature semantics are consistent across
## screen vs proteome-wide pipelines.

#' Proteome-wide RSA / af2_plddt from raw AlphaFold output.
#'
#' Bypasses `R/load_rsa.R::load_rsa()`'s screen cache; reads the raw TSV at
#' `results/rsa/af2_rsa.tsv` (2.85M rows, proteome-wide).
#' @return data.table with GENEID, PROTEINLOC, rsa, asa, secondary_structure,
#'   af2_plddt
load_rsa_proteome <- function(path = "results/rsa/af2_rsa.tsv") {
  if (!file.exists(path)) stop("RSA proteome-wide TSV not found: ", path)
  dt <- data.table::fread(path)
  data.table::setnames(dt,
    c("orf", "position", "plddt"),
    c("GENEID", "PROTEINLOC", "af2_plddt"),
    skip_absent = TRUE)
  dt[]
}

#' Proteome-wide yeast alignment features from raw RDS profiles.
#'
#' Bypasses `R/load_yeast_alignment_features.R`'s screen-position filter.
#' Reads narrow / broad / overall profiles (2.9M rows each, proteome-wide)
#' and merges into a wide per-residue table.
#'
#' @return data.table keyed by GENEID, PROTEINLOC with aa_entropy_* and
#'   mut_aa_freq_* columns for each panel.
load_yeast_alignments_proteome <- function(
  dir = "results/yeast_alignments"
) {
  panels <- c("narrow", "broad", "overall")
  parts <- lapply(panels, function(p) {
    f <- file.path(dir, sprintf("yeast_alignment_profiles_%s.rds", p))
    if (!file.exists(f)) stop("missing panel: ", f)
    d <- data.table::as.data.table(readRDS(f))
    data.table::setnames(d, c("orf", "aa_position"),
                         c("GENEID", "PROTEINLOC"), skip_absent = TRUE)
    feat_cols <- setdiff(names(d), c("GENEID", "PROTEINLOC"))
    data.table::setnames(d, feat_cols, paste0(feat_cols, "_", p))
    d
  })
  Reduce(function(a, b) merge(a, b, by = c("GENEID", "PROTEINLOC"),
                              all = TRUE, allow.cartesian = FALSE),
         parts)
}

#' Proteome-wide PROVEAN from raw RDS, blocklist applied.
#'
#' Flattens the list-of-matrices RDS to per-substitution rows. Drops the same
#' 6 ORFs masked by `R/load_provean.R::join_provean()`.
#'
#' @return data.table: GENEID, PROTEINLOC, VARAA, provean_score
load_provean_proteome <- function(path = "data/provean/provean_scores.RDS") {
  if (!file.exists(path)) stop("PROVEAN RDS not found: ", path)
  excluded_genes <- c("YDR420W", "YEL066W", "YIL064W", "YJR012C",
                      "YMR147W", "YNL260C")
  raw <- readRDS(path)
  parts <- lapply(setdiff(names(raw), excluded_genes), function(g) {
    m <- raw[[g]]
    if (is.null(m) || !nrow(m)) return(NULL)
    idx <- which(!is.na(m), arr.ind = TRUE)
    if (!nrow(idx)) return(NULL)
    data.table::data.table(
      GENEID        = g,
      PROTEINLOC    = idx[, 1],
      VARAA         = colnames(m)[idx[, 2]],
      provean_score = m[idx]
    )
  })
  dt <- data.table::rbindlist(parts)
  dt[, REFAA := NA_character_]  # not stored in RDS; downstream join supplies it
  dt[]
}

#' Proteome-wide SIFT / mutfunc-derived predictors.
#'
#' Wraps existing `load_mutfunc_*()` calls but disables screen caching so the
#' returned tables are proteome-wide. Sequence-mismatch blocklists (now 20
#' genes for SIFT) are applied inside `load_mutfunc_sift()`.
#'
#' @return list with $sift, $exp, $mod, $psites — each a data.table on
#'   gene_aa_id (parse to GENEID:PROTEINLOC:REFAA:VARAA where applicable).
load_mutfunc_proteome <- function() {
  orf2up <- load_mutfunc_orf_to_uniprot()
  list(
    sift   = load_mutfunc_sift(orf2up,   bypass_cache = TRUE),
    exp    = load_mutfunc_exp(orf2up,    bypass_cache = TRUE),
    mod    = load_mutfunc_mod(orf2up,    bypass_cache = TRUE),
    psites = load_mutfunc_psites(bypass_cache = TRUE)
  )
}

#' Parse gene_aa_id strings into (GENEID, PROTEINLOC, REFAA, VARAA) columns.
#'
#' Helper to translate the mutfunc-style join key into the proteome-wide
#' canonical per-substitution shape used elsewhere.
#'
#' @param dt        data.table with a gene_aa_id column.
#' @return same dt with GENEID, PROTEINLOC, REFAA, VARAA columns appended.
parse_gene_aa_id <- function(dt) {
  parts <- data.table::tstrsplit(dt$gene_aa_id, ":", fixed = TRUE)
  dt[, `:=`(
    GENEID     = parts[[1]],
    PROTEINLOC = as.integer(parts[[2]]),
    REFAA      = parts[[3]],
    VARAA      = parts[[4]]
  )]
  dt[]
}

#' Proteome-wide InterPro domain hits.
#'
#' Loads `data/interpro/yeast_uniprot_domains.tsv`-derived domain ranges and
#' expands them to per-residue. Returns one row per (GENEID, PROTEINLOC) that
#' falls inside any strict-confidence domain.
#'
#' @return data.table: GENEID, PROTEINLOC, has_strict_domain_hit (TRUE/FALSE)
load_interpro_proteome <- function() {
  ip <- load_interpro()
  if (is.null(ip) || nrow(ip) == 0L) return(NULL)
  ip_dt <- data.table::as.data.table(ip)
  ip_dt <- ip_dt[!is.na(orf) & !is.na(feature_start) & !is.na(feature_end) &
                   domain_class %in% c("domain", "repeat"),
                 .(GENEID = orf, start = feature_start, end = feature_end)]
  if (nrow(ip_dt) == 0L) return(NULL)
  ip_dt[, .(PROTEINLOC = seq.int(start, end)),
        by = .(GENEID, start, end)
       ][, .(has_strict_domain_hit = TRUE),
         by = .(GENEID, PROTEINLOC)]
}
