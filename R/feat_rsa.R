## load_rsa.R
##
## Load per-residue Relative Solvent Accessibility (RSA) from AlphaFold2
## structures (via DSSP) and join to cbe_data_annot_id.
##
## Canonical output: results/rsa/af2_rsa.tsv
## Produced by:      tools/alphafold_rsa/01_compute_rsa.py  (conda install -c salilab dssp biopython)
## Columns:          orf, position, rsa, secondary_structure, plddt, asa
##
## RSA is a property of the residue position (not the substitution itself).
## The join extracts (orf, position) from each gene_aa_id in the list-column.
## For rows with multiple AA changes in the edit window the lowest RSA
## (most buried, most structurally constrained residue) is reported.
## pLDDT is the AlphaFold2 per-residue confidence score stored in the
## PDB B-factor column.

#' Load RSA table from AlphaFold2 structures.
#'
#' @param path         Path to af2_rsa.tsv
#' @param screen_cache Path to qs cache (skips file if present)
#' @return data.table with columns: orf, position, rsa, secondary_structure,
#'   plddt, asa, or NULL when the file is absent.
load_rsa <- function(path = "results/rsa/af2_rsa.tsv",
                     seq_qc_path = "results/foldx/sequence_mismatch_qc.tsv",
                     screen_cache = ya_cache("rsa_screen.qs")) {
  if (!is_cache_stale(screen_cache, path)) {
    message("Loading RSA from cache: ", screen_cache)
    return(qs2::qs_read(screen_cache))
  }
  if (!file.exists(path)) {
    message("RSA table not found at: ", path)
    message("Run tools/alphafold_rsa/01_compute_rsa.py to generate it.")
    return(NULL)
  }
  message("Loading RSA from: ", path)
  dt  <- data.table::fread(path)
  qc  <- .load_foldx_sequence_qc(seq_qc_path)
  n_before <- nrow(dt)
  dt  <- .filter_foldx_by_sequence_qc(dt, qc)
  message("RSA sequence QC filter retained ", nrow(dt), " / ", n_before, " rows")
  dt
}

#' Save RSA screen cache.
#'
#' @param rsa          Output of load_rsa()
#' @param screen_cache Path to write the cache
save_rsa_screen <- function(rsa, screen_cache = ya_cache("rsa_screen.qs")) {
  if (is.null(rsa)) return(invisible(NULL))
  dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(rsa, screen_cache)
  message("rsa_screen saved to: ", screen_cache, " (", nrow(rsa), " rows)")
}

#' Join RSA into cbe_data_annot_id$df.
#'
#' Unnests the gene_aa_id list-column → extracts (orf, position) → merges
#' with the RSA table. Reports the most-buried residue per row (lowest RSA).
#' pLDDT for that same residue is also reported.
#'
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param rsa               Output of load_rsa()
#' @return cbe_data_annot_id with rsa, secondary_structure, af2_plddt added
join_rsa <- function(cbe_data_annot_id, rsa) {
  if (is.null(rsa)) return(cbe_data_annot_id)
  df  <- data.table::as.data.table(cbe_data_annot_id$df)
  rsa <- data.table::as.data.table(rsa)

  gaaid_flat <- data.table::data.table(
    gUID       = rep(df$gUID, lengths(df$gene_aa_id)),
    gene_aa_id = unlist(df$gene_aa_id)
  )
  gaaid_flat <- gaaid_flat[!is.na(gene_aa_id)]
  parts <- data.table::tstrsplit(gaaid_flat$gene_aa_id, ":", fixed = TRUE)
  gaaid_flat[, orf      := parts[[1]]]
  gaaid_flat[, position := as.integer(parts[[2]])]

  rsa_cols <- intersect(c("rsa", "secondary_structure", "plddt", "asa"), names(rsa))
  rsa_long <- merge(gaaid_flat, rsa[, c("orf", "position", rsa_cols), with = FALSE],
                    by = c("orf", "position"), all.x = FALSE)
  data.table::setkeyv(rsa_long, "gUID")
  cbe_data_annot_id$rsa_long <- rsa_long

  ## most buried (lowest RSA) per row; pLDDT from same residue
  rsa_sum <- rsa_long[order(rsa), {
    res <- list(
      rsa                 = rsa[1],
      secondary_structure = secondary_structure[1]
    )
    if ("plddt" %in% names(rsa_long)) res$af2_plddt <- plddt[1]
    res
  }, by = gUID]

  cbe_data_annot_id$df <- merge(df, rsa_sum, by = "gUID", all.x = TRUE)
  cbe_data_annot_id
}
