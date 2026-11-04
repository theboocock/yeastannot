load_blosum <- function() {
  data("BLOSUM62", package = "pwalign", envir = environment())
  blosum_long <- BLOSUM62 %>%
    as.matrix() %>%
    as.data.frame() %>%
    tibble::rownames_to_column("aa_ref") %>%
    tidyr::pivot_longer(cols = -aa_ref, names_to = "aa_alt", values_to = "score")
  blosum_long$aa_str <- paste(blosum_long$aa_ref, blosum_long$aa_alt, sep = "_")
  blosum_long
}

#' Join BLOSUM62 scores into cbe_data_annot_id.
#'
#' Explodes REFAA.delta / VARAA.delta list columns to one row per AA change,
#' looks up BLOSUM62 scores, and adds blosum_score_min (most deleterious score
#' across all AA changes per variant) to $df.
#'
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param blosum_long       Output of load_blosum()
#' @return cbe_data_annot_id with blosum_score_min added to $df
join_blosum <- function(cbe_data_annot_id, blosum_long) {
  df <- data.table::as.data.table(cbe_data_annot_id$df)

  ref_lens    <- lengths(df$REFAA.delta)
  blosum_flat <- data.table::data.table(
    gUID   = rep(df$gUID, ref_lens),
    aa_str = paste(unlist(df$REFAA.delta), unlist(df$VARAA.delta), sep = "_")
  )

  blosum_dt  <- data.table::as.data.table(blosum_long)[, .(aa_str, blosum_score = score)]
  blosum_flat <- merge(blosum_flat, blosum_dt, by = "aa_str", all.x = TRUE)

  blosum_sum <- blosum_flat[!is.na(blosum_score), .(blosum_score_min = min(blosum_score)), by = gUID]
  cbe_data_annot_id$df <- merge(df, blosum_sum, by = "gUID", all.x = TRUE)

  cbe_data_annot_id
}
