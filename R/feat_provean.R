## load_provean.R
##
## Loader and join for PROVEAN scores.
##   - load_provean()        — flatten list-of-matrices to data.table with gene_pos_altaa key
##   - save_provean_screen() — write screened cache
##   - join_provean()        — attach provean_score_min to cbe_data_annot_id

.provean_first_stop_pos <- function(pos_list, alt_list) {
  vapply(seq_along(pos_list), function(i) {
    pos <- pos_list[[i]]
    alt <- alt_list[[i]]
    if (length(pos) == 0L || length(alt) == 0L) return(NA_integer_)
    stop_idx <- which(alt %in% "*")
    if (length(stop_idx) == 0L) return(NA_integer_)
    as.integer(min(pos[stop_idx], na.rm = TRUE))
  }, integer(1))
}

.provean_stop_proxy <- function(df, provean) {
  if (!all(c("GENEID", "POSAA.delta", "VARAA.delta") %in% names(df)) || is.null(provean)) {
    return(data.table::data.table(gUID = character(), provean_stop_proxy = numeric()))
  }

  stop_rows <- df$CONSEQUENCE %in% "stop_gained"
  if (!any(stop_rows, na.rm = TRUE)) {
    return(data.table::data.table(gUID = character(), provean_stop_proxy = numeric()))
  }

  stop_pos <- .provean_first_stop_pos(df$POSAA.delta[stop_rows], df$VARAA.delta[stop_rows])
  stop_dt <- data.table::data.table(
    gUID = df$gUID[stop_rows],
    gene = df$GENEID[stop_rows],
    stop_pos = stop_pos
  )
  stop_dt <- stop_dt[!is.na(stop_pos) & !is.na(gene)]
  if (nrow(stop_dt) == 0L) {
    return(data.table::data.table(gUID = character(), provean_stop_proxy = numeric()))
  }

  prov_dt <- provean[, .(gene, pos, provean_score)]
  stop_long <- merge(stop_dt, prov_dt, by = "gene", all.x = FALSE, allow.cartesian = TRUE)
  stop_long <- stop_long[pos >= stop_pos]
  if (nrow(stop_long) == 0L) {
    return(data.table::data.table(gUID = character(), provean_stop_proxy = numeric()))
  }

  stop_long[, .(provean_stop_proxy = min(provean_score, na.rm = TRUE)), by = gUID]
}


#' Load PROVEAN scores and flatten to a data.table.
#'
#' The raw RDS is a named list (gene -> matrix), where rows are protein
#' positions (row index = position), columns are alt AAs, and values are scores.
#' Returns a data.table keyed by gene_pos_altaa (GENE:POS:ALTAA).
#'
#' @param path         Path to provean_scores.RDS
#' @param screen_cache Path to screened qs2 cache
#' @return data.table with columns: gene, pos, altaa, provean_score, gene_pos_altaa
screen_provean <- function(provean, full_table) {
  full_df <- get_full_export_df(full_table)
  gene_aa_ids <- unique(unlist(full_df$gene_aa_id))
  gene_aa_ids <- gene_aa_ids[!is.na(gene_aa_ids)]
  parts <- data.table::tstrsplit(gene_aa_ids, ":", fixed = TRUE)
  gene_pos_altaas <- unique(paste(parts[[1]], parts[[2]], parts[[4]], sep = ":"))
  provean[provean$gene_pos_altaa %in% gene_pos_altaas, ]
}

load_provean <- function(path = "data/provean/provean_scores.RDS",
                         screen_cache = ya_cache("provean_screen.qs"),
                         full_table = NULL) {
  res <- NULL
  if (!is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered provean_screen from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
  }

  if (is.null(res)) {
    raw <- readRDS(path)
    dt_list <- lapply(names(raw), function(gene) {
      mat <- raw[[gene]]
      if (is.null(mat) || nrow(mat) == 0L) return(NULL)
      altaas <- colnames(mat)
      idx    <- which(!is.na(mat), arr.ind = TRUE)
      if (nrow(idx) == 0L) return(NULL)
      data.table::data.table(
        gene          = gene,
        pos           = idx[, 1],
        altaa         = altaas[idx[, 2]],
        provean_score = mat[idx]
      )
    })
    res <- data.table::rbindlist(dt_list)
    res[, gene_pos_altaa := paste(gene, pos, altaa, sep = ":")]
    attr(res, "was_cached") <- FALSE
  }

  if (!is.null(res) && !attr(res, "was_cached")) {
    if (!is.null(full_table)) {
      res <- screen_provean(res, full_table)
      save_provean_screen(res, screen_cache)
    }
  }

  res[]
}

save_provean_screen <- function(provean_screen,
                                screen_cache = ya_cache("provean_screen.qs")) {
  dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(provean_screen, screen_cache)
  message("provean_screen saved to: ", screen_cache)
}

#' Join PROVEAN scores into cbe_data_annot_id.
#'
#' Matches on GENE:POS:ALTAA (dropping refaa from gene_aa_id) and adds
#' provean_score_min (most deleterious missense score per row) to $df.
#' For stop_gained rows, provean_score_min is masked to NA and
#' provean_stop_proxy stores the minimum downstream substitution score
#' at or after the first stop position.
#'
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param provean           data.table from load_provean(), pre-filtered
#' @return cbe_data_annot_id with provean_score_min and provean_stop_proxy added to $df
join_provean <- function(cbe_data_annot_id, provean) {
  df <- data.table::as.data.table(cbe_data_annot_id$df)
  excluded_genes <- c("YDR420W", "YEL066W", "YIL064W", "YJR012C", "YMR147W", "YNL260C")
  stop_rows <- df$CONSEQUENCE %in% "stop_gained"

  # gene_aa_id is GENE:POS:REFAA:ALTAA — drop refaa to get GENE:POS:ALTAA
  gaaid_flat <- data.table::data.table(
    gUID          = rep(df$gUID, lengths(df$gene_aa_id)),
    gene_aa_id    = unlist(df$gene_aa_id)
  )
  gaaid_flat[, gene_pos_altaa := {
    parts <- data.table::tstrsplit(gene_aa_id, ":", fixed = TRUE)
    paste(parts[[1]], parts[[2]], parts[[4]], sep = ":")
  }]

  prov_dt   <- provean[, .(gene_pos_altaa, provean_score)]
  prov_long <- merge(gaaid_flat, prov_dt, by = "gene_pos_altaa", all.x = FALSE)
  prov_sum  <- prov_long[, .(provean_score_min = min(provean_score, na.rm = TRUE)), by = gUID]
  prov_stop <- .provean_stop_proxy(df, provean)

  cbe_data_annot_id$df <- merge(df, prov_sum, by = "gUID", all.x = TRUE)
  cbe_data_annot_id$df <- merge(cbe_data_annot_id$df, prov_stop, by = "gUID", all.x = TRUE)
  cbe_data_annot_id$df[stop_rows, provean_score_min := NA_real_]

  report_join_coverage(cbe_data_annot_id$df, "provean_score_min", "PROVEAN",
                       target_scope = "custom",
                       target_consequences = "nonsynonymous")

  # Mask genes with confirmed or suspected PROVEAN/reference-sequence mismatches
  # until their scores are regenerated against the current ORF translation FASTA.
  cbe_data_annot_id$df[
    GENEID %in% excluded_genes,
    `:=`(provean_score_min = NA_real_, provean_stop_proxy = NA_real_)
  ]
  cbe_data_annot_id
}
