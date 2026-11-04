#' ESM1b yeast proteome-scan loader + joiner.
#'
#' Mirrors `load_esm()` / `join_esm()` for the proteome_scan branch but
#' targets `results/esm1b/esm1b_proteome_scan.tsv` and emits `esm1b_*`
#' columns so the two language models can sit side-by-side on cbe_df.
#'
#' Aggregation logic is shared with ESM2 via `aggregate_proteome_scan_to_variants()`
#' — only the source path and the column rename differ.

#' Load + aggregate the ESM1b proteome scan to per-variant rows.
#'
#' @param path        Path to the ESM1b proteome scan TSV (default
#'                    `results/esm1b/esm1b_proteome_scan.tsv`).
#' @param screen_cache Optional cache path (default
#'                    `data/cache/esm1b_proteome_scan_screen.qs`).
#' @param use_cache   Whether to use existing cache.
#' @param full_table  cbe_full_export-shaped object (required for aggregation).
#' @return data.frame with variant_id, total_llr, mean_llr, min_llr,
#'         n_mutations, per_position (same shape as ESM2 proteome_scan loader).
load_esm1b <- function(path = "results/esm1b/esm1b_proteome_scan.tsv",
                       screen_cache = ya_cache("esm1b_proteome_scan_screen.qs"),
                       use_cache = TRUE,
                       full_table = NULL) {
  if (use_cache && !is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered esm1b_screen from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
    return(res)
  }

  if (is.null(full_table)) {
    stop("load_esm1b() requires full_table for per-variant aggregation.")
  }

  message("Reading ESM1b proteome scan: ", path)
  df <- readr::read_tsv(path, show_col_types = FALSE)
  df <- aggregate_proteome_scan_to_variants(df, full_table)

  if (use_cache) {
    dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
    qs2::qs_save(df, screen_cache)
    message("esm1b_screen saved to: ", screen_cache)
  }
  attr(df, "was_cached") <- FALSE
  df
}

#' Join ESM1b per-variant scores into cbe_data_annot_id.
#'
#' Adds columns: esm1b_total_llr, esm1b_mean_llr, esm1b_score_min,
#' esm1b_n_mutations. Stop-gained rows get NA (same convention as ESM2).
#'
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param esm1b_screen      Per-variant ESM1b frame from load_esm1b()
#' @return cbe_data_annot_id with ESM1b-derived columns added
join_esm1b <- function(cbe_data_annot_id, esm1b_screen) {
  df <- data.table::as.data.table(cbe_data_annot_id$df)
  stop_rows <- df$CONSEQUENCE %in% "stop_gained"

  esm1b_dt <- data.table::as.data.table(esm1b_screen)[
    , .(
        gUID             = as.character(variant_id),
        esm1b_total_llr  = total_llr,
        esm1b_mean_llr   = mean_llr,
        esm1b_score_min  = if ("min_llr" %in% names(esm1b_screen)) min_llr else NA_real_,
        esm1b_n_mutations = n_mutations
      )
  ]

  cbe_data_annot_id$esm1b_long <- esm1b_dt
  cbe_data_annot_id$df <- merge(df, esm1b_dt, by = "gUID", all.x = TRUE)
  cbe_data_annot_id$df[stop_rows, esm1b_score_min := NA_real_]

  report_join_coverage(cbe_data_annot_id$df, "esm1b_mean_llr", "ESM1b",
                       target_consequences = "nonsynonymous")
  cbe_data_annot_id
}

#' Per-gene ESM1b statistics from the proteome scan.
#'
#' Mirrors `load_esm_gene_stat(preset = "proteome_scan")` but for ESM1b.
#' Computes mean / median / sd / min LLR across all non-synonymous
#' substitutions per gene; annotates with SGD ORF status.
#'
#' @param path       Path to ESM1b proteome scan TSV.
#' @param cache_path Optional cache path.
#' @param use_cache  Whether to use existing cache.
#' @return data.frame keyed by GENEID with mean_esm / median_esm / sd_esm / min_esm / n_substitutions / orf annotation.
load_esm1b_gene_stat <- function(path = "results/esm1b/esm1b_proteome_scan.tsv",
                                 cache_path = ya_cache("esm1b_proteome_scan_gene_stat.qs"),
                                 use_cache = TRUE) {
  if (use_cache && !is_cache_stale(cache_path, path)) {
    message("Loading esm1b_gene_stat from cache: ", cache_path)
    cached <- qs2::qs_read(cache_path)
    if (all(c("essential", "orf_classification") %in% names(cached))) return(cached)
    message("esm1b_gene_stat cache missing annotation columns; rebuilding.")
  }

  message("Computing ESM1b per-gene stats from: ", path)
  scan <- data.table::as.data.table(readr::read_tsv(path, show_col_types = FALSE))
  gs <- scan[REFAA != VARAA, .(
    mean_esm        = mean(llr,   na.rm = TRUE),
    median_esm      = stats::median(llr, na.rm = TRUE),
    sd_esm          = stats::sd(llr,   na.rm = TRUE),
    min_esm         = min(llr,    na.rm = TRUE),
    n_substitutions = .N
  ), by = .(GENEID)]
  gs <- as.data.frame(gs)

  sgd_orf_status <- load_sgd_orf_status()
  res <- dplyr::left_join(
    gs,
    sgd_orf_status[, c("GENEID", "orf_classification", "uncharacterized_orf", "essential")],
    by = "GENEID"
  )
  if (use_cache) {
    dir.create(dirname(cache_path), showWarnings = FALSE, recursive = TRUE)
    qs2::qs_save(res, cache_path)
    message("esm1b_gene_stat saved to: ", cache_path)
  }
  res
}
