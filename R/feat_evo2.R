## load_evo2.R
##
## Load Evo2 zero-shot variant scores and join to cbe_data_annot_id.
##
## Canonical output: results/evo2/variants_scored.csv
## Produced by:      tools/evo2/score_yeast_variants.py
## Key columns:      gUID, ref_score, alt_score, delta_score
##
## delta_score = alt_score - ref_score.
## More negative delta_score → more deleterious by convention.
## gUID matches cbe_data_annot_id$df$gUID directly.

#' Load Evo2 zero-shot variant scores.
#'
#' @param path         Path to variants_scored.csv
#' @param screen_cache Path to qs cache (skips file if present)
#' @return data.table with columns: gUID, evo2_delta_score, evo2_ref_score,
#'   evo2_alt_score, or NULL when the file is absent.
load_evo2 <- function(path = "results/evo2/variants_scored.csv",
                      screen_cache = ya_cache("evo2_screen.qs")) {
  if (!is_cache_stale(screen_cache, path)) {
    message("Loading Evo2 scores from cache: ", screen_cache)
    return(qs2::qs_read(screen_cache))
  }
  if (!file.exists(path)) {
    message("Evo2 scores not found at: ", path)
    message("Run tools/evo2/score_yeast_variants.py to generate them.")
    return(NULL)
  }
  message("Loading Evo2 scores from: ", path)
  dt <- data.table::fread(path)
  dt[, .(
    gUID             = as.character(gUID),
    evo2_delta_score = delta_score,
    evo2_ref_score   = ref_score,
    evo2_alt_score   = alt_score
  )]
}

#' Save Evo2 screen cache.
#'
#' @param evo2         Output of load_evo2()
#' @param screen_cache Path to write the cache
save_evo2_screen <- function(evo2, screen_cache = ya_cache("evo2_screen.qs")) {
  if (is.null(evo2)) return(invisible(NULL))
  dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(evo2, screen_cache)
  message("evo2_screen saved to: ", screen_cache, " (", nrow(evo2), " rows)")
}

#' Join Evo2 zero-shot scores into cbe_data_annot_id$df.
#'
#' Joins on gUID — one Evo2 score per unique genomic variant.
##
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param evo2              Output of load_evo2()
#' @return cbe_data_annot_id with evo2_delta_score, evo2_ref_score,
#'   evo2_alt_score columns added
join_evo2 <- function(cbe_data_annot_id, evo2) {
  if (is.null(evo2)) return(cbe_data_annot_id)
  df   <- data.table::as.data.table(cbe_data_annot_id$df)
  evo2 <- data.table::as.data.table(evo2)
  cbe_data_annot_id$df <- merge(df, evo2, by = "gUID", all.x = TRUE)

  report_join_coverage(
    cbe_data_annot_id$df,
    "evo2_delta_score",
    "Evo2",
    target_scope = "genomic"
  )

  cbe_data_annot_id
}
