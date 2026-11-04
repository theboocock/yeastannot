## load_foldx.R
##
## Load FoldX ΔΔG results and join to cbe_data_annot_id.
##
## Canonical output: results/foldx/foldx_ddg_all.tsv
## Produced by:      tools/foldx/06_collect_and_merge_results.R
## Columns:          orf, wt_aa, position, mut_aa, ddg, n_replicates, foldx_mutation
##
## Join key: gene_aa_id = "orf:position:wt_aa:mut_aa" matches the CBE
## gene_aa_id format (GENEID:POS_AA:REF_AA:ALT_AA).

.load_foldx_sequence_qc <- function(path = "results/foldx/sequence_mismatch_qc.tsv") {
  if (!file.exists(path)) {
    message("FoldX sequence QC table not found at: ", path)
    message("Run tools/foldx/00_check_sequence_compatibility.R to enable FoldX QC filtering.")
    return(NULL)
  }

  qc <- data.table::fread(path)
  keep_orf <- qc[status %in% "match", .(orf, af_len = as.integer(NA))]
  keep_prefix <- qc[status %in% "length_only", .(orf, af_len = as.integer(af_len))]
  list(match = keep_orf, length_only = keep_prefix)
}

.filter_foldx_by_sequence_qc <- function(dt, qc) {
  if (is.null(qc) || is.null(dt) || nrow(dt) == 0) return(dt)

  keep_match <- qc$match
  keep_prefix <- qc$length_only

  match_rows <- if (!is.null(keep_match) && nrow(keep_match) > 0) {
    merge(dt, keep_match[, .(orf)], by = "orf")
  } else {
    dt[0]
  }

  prefix_rows <- if (!is.null(keep_prefix) && nrow(keep_prefix) > 0) {
    x <- merge(dt, keep_prefix, by = "orf")
    x[position <= af_len]
  } else {
    dt[0]
  }

  filtered <- data.table::rbindlist(list(match_rows, prefix_rows), use.names = TRUE, fill = TRUE)
  if ("af_len" %in% names(filtered)) {
    filtered[, af_len := NULL]
  }
  unique(filtered)
}

#' Load FoldX ΔΔG table.
#'
#' @param path         Path to foldx_ddg_all.tsv
#' @param seq_qc_path  Path to sequence_mismatch_qc.tsv
#' @param screen_cache Path to screened qs cache
#' @return data.table with columns: gene_aa_id, foldx_ddg, foldx_n_replicates,
#'   or NULL when the file is absent.
load_foldx <- function(path = "results/foldx/foldx_ddg_all.tsv",
                       seq_qc_path = "results/foldx/sequence_mismatch_qc.tsv",
                       screen_cache = ya_cache("foldx_screen_qc.qs"),
                       full_table = NULL) {
  res <- NULL
  if (!is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered FoldX ddG from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
  }

  if (is.null(res)) {
    if (!file.exists(path)) {
      message("FoldX ddG table not found at: ", path)
      message("Run tools/foldx/06_collect_and_merge_results.R to generate it.")
      return(NULL)
    }
    message("Loading FoldX ddG from: ", path)
    dt <- data.table::fread(path)
    qc <- .load_foldx_sequence_qc(seq_qc_path)
    n_before <- nrow(dt)
    dt <- .filter_foldx_by_sequence_qc(dt, qc)
    message("FoldX QC filter retained ", nrow(dt), " / ", n_before, " rows")
    dt[, gene_aa_id := paste(orf, position, wt_aa, mut_aa, sep = ":")]
    res <- dt[, .(gene_aa_id, foldx_ddg = ddg, foldx_n_replicates = n_replicates)]
    attr(res, "was_cached") <- FALSE
  }

  if (!is.null(res) && !attr(res, "was_cached")) {
    if (!is.null(full_table)) {
      res <- screen_foldx(res, as_full_export_container(full_table), screen_cache)
    }
  }

  res
}

#' Screen FoldX table to CBE-relevant variants and save cache.
#'
#' @param foldx             Output of load_foldx()
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param screen_cache      Path to write the screened cache
#' @return Screened data.table or NULL
screen_foldx <- function(foldx, cbe_data_annot_id,
                         screen_cache = ya_cache("foldx_screen_qc.qs")) {
  if (is.null(foldx)) return(NULL)
  gene_aa_ids <- unique(unlist(cbe_data_annot_id$df$gene_aa_id))
  gene_aa_ids <- gene_aa_ids[!is.na(gene_aa_ids)]
  screened <- foldx[foldx$gene_aa_id %in% gene_aa_ids, ]
  dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(screened, screen_cache)
  message("foldx_screen saved to: ", screen_cache, " (", nrow(screened), " rows)")
  screened
}

#' Join FoldX ΔΔG into cbe_data_annot_id$df.
#'
#' Uses the gene_aa_id list-column; takes the most destabilising ddG per row
#' when multiple AA changes fall in the edit window.
#'
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param foldx             Output of load_foldx() or screen_foldx()
#' @return cbe_data_annot_id with foldx_ddg, foldx_ddg_destab columns added
join_foldx <- function(cbe_data_annot_id, foldx) {
  if (is.null(foldx)) return(cbe_data_annot_id)
  df    <- data.table::as.data.table(cbe_data_annot_id$df)
  foldx <- data.table::as.data.table(foldx)
  stop_rows <- df$CONSEQUENCE %in% "stop_gained"

  gaaid_flat <- data.table::data.table(
    gUID       = rep(df$gUID, lengths(df$gene_aa_id)),
    gene_aa_id = unlist(df$gene_aa_id)
  )

  foldx_long <- merge(gaaid_flat, foldx, by = "gene_aa_id", all.x = FALSE)
  data.table::setkeyv(foldx_long, "gUID")
  cbe_data_annot_id$foldx_long <- foldx_long

  ## worst (max ddG) per row
  foldx_sum <- foldx_long[order(-foldx_ddg), .(
    foldx_ddg          = foldx_ddg[1],
    foldx_ddg_destab   = foldx_ddg[1] >= 2,
    foldx_n_replicates = foldx_n_replicates[1]
  ), by = gUID]

  cbe_data_annot_id$df <- merge(df, foldx_sum, by = "gUID", all.x = TRUE)
  cbe_data_annot_id$df[
    stop_rows,
    `:=`(
      foldx_ddg = NA_real_,
      foldx_ddg_destab = NA,
      foldx_n_replicates = NA_integer_
    )
  ]

  report_join_coverage(cbe_data_annot_id$df, "foldx_ddg", "FoldX",
                       target_consequences = "nonsynonymous")

  cbe_data_annot_id
}
