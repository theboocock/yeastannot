#' Resolve ESM preset paths and cache locations.
#'
#' @param preset       One of "legacy", "orf_trans_all", or "custom".
#' @param path         Optional explicit path for "custom" preset.
#' @param screen_cache Optional explicit screen cache path.
#' @return List with $path and $screen_cache.
resolve_esm_preset <- function(preset = c("legacy", "orf_trans_all", "proteome_scan", "custom"),
                               path = NULL,
                               screen_cache = NULL) {
  preset <- match.arg(preset)

  if (preset == "legacy") {
    return(list(
      path = "data/esm/esm_out_121.RDS",
      screen_cache = if (is.null(screen_cache)) ya_cache("esm_screen.qs") else screen_cache
    ))
  }

  if (preset == "proteome_scan") {
    default_path <- "results/esm2/esm2_proteome_scan.tsv"
    return(list(
      path = if (is.null(path)) default_path else path,
      screen_cache = if (is.null(screen_cache)) {
        ya_cache("esm2_proteome_scan_screen.qs")
      } else {
        screen_cache
      }
    ))
  }

  if (preset == "orf_trans_all") {
    default_path <- "results/esm2/esm2_nonsynonymous_scores.rds"
    cache_stub <- gsub("\\.[Rr][Dd][Ss]$|\\.(tsv|csv)$", "", basename(default_path))
    return(list(
      path = if (is.null(path)) default_path else path,
      screen_cache = if (is.null(screen_cache)) {
        ya_cache(paste0(cache_stub, "_screen.qs"))
      } else {
        screen_cache
      }
    ))
  }

  if (is.null(path)) {
    stop("For preset = 'custom', provide an explicit path.")
  }

  cache_stub <- gsub("\\.[Rr][Dd][Ss]$|\\.(tsv|csv)$", "", basename(path))
  list(
    path = path,
    screen_cache = if (is.null(screen_cache)) {
      ya_cache(paste0(cache_stub, "_screen.qs"))
    } else {
      screen_cache
    }
  )
}

#' Screen ESM results to variants present in the master design.
#'
#' @param esm        Raw ESM data frame.
#' @param full_table Master export container or data frame.
#' @return Screened data frame.
screen_esm <- function(esm, full_table) {
  full_df <- get_full_export_df(full_table)
  if ("yeast_edit_str_w_alt" %in% names(esm)) {
    gene_aa_ids <- unique(unlist(full_df$gene_aa_id))
    return(esm[esm$yeast_edit_str_w_alt %in% gene_aa_ids, ])
  }
  if ("variant_id" %in% names(esm)) {
    guids <- as.character(full_df$gUID)
    return(esm[esm$variant_id %in% guids, ])
  }
  esm
}

#' Load ESM scores from file or cache.
#'
#' @param path         Path to raw scores.
#' @param screen_cache Optional path to screened cache.
#' @param use_cache     Whether to use existing cache.
#' @param preset       ESM format preset.
#' @param full_table   Master export table for screening.
#' @return ESM data frame.
load_esm <- function(path = NULL,
                     screen_cache = NULL,
                     use_cache = TRUE,
                     preset = c("legacy", "orf_trans_all", "proteome_scan", "custom"),
                     full_table = NULL) {
  preset <- match.arg(preset)
  resolved <- resolve_esm_preset(preset = preset, path = path, screen_cache = screen_cache)
  path <- resolved$path
  screen_cache <- resolved$screen_cache

  if (is.null(screen_cache)) {
    cache_stub <- gsub("\\.[Rr][Dd][Ss]$|\\.(tsv|csv)$", "", basename(path))
    screen_cache <- ya_cache(paste0(cache_stub, "_screen.qs"))
  }

  if (use_cache && !is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered esm_screen from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
    return(res)
  }

  if (grepl("\\.tsv$|\\.csv$", path, ignore.case = TRUE)) {
    df <- readr::read_tsv(path, show_col_types = FALSE)
  } else {
    df <- readRDS(path)
  }

  # Legacy screen format from data/esm/esm_out_121.RDS
  if (all(c("seq_id", "number", "letter1", "letter2") %in% names(df))) {
    df <- df %>%
      dplyr::mutate(
        yeast_edit_str_w_alt = paste(seq_id, number, letter1, letter2, sep = ":")
      )
    if (!is.null(full_table)) df <- screen_esm(df, full_table)
    if (use_cache) save_esm_screen(df, screen_cache)
    attr(df, "was_cached") <- FALSE
    return(df)
  }

  # New additive multi-AA ESM2 output from tools/esm2/02_score_nonsynonymous_variants.R
  if (all(c("variant_id", "variant", "total_llr", "mean_llr") %in% names(df))) {
    if (!is.null(full_table)) df <- screen_esm(df, full_table)
    if (use_cache) save_esm_screen(df, screen_cache)
    attr(df, "was_cached") <- FALSE
    return(df)
  }

  # Proteome-wide masked-marginal scan (per-substitution long format) from
  # tools/esm2/05_score_proteome_scan.py. Aggregate to per-variant shape so
  # downstream join_esm() can consume it unchanged.
  if (all(c("GENEID", "PROTEINLOC", "REFAA", "VARAA", "llr") %in% names(df))) {
    if (is.null(full_table)) {
      stop("preset='proteome_scan' requires full_table to aggregate per-variant.")
    }
    df <- aggregate_proteome_scan_to_variants(df, full_table)
    if (use_cache) save_esm_screen(df, screen_cache)
    attr(df, "was_cached") <- FALSE
    return(df)
  }

  stop("Unrecognized ESM file format: ", path)
}

#' Aggregate per-substitution ESM2 proteome scan to per-variant llr summaries.
#'
#' Joins the long-format per-(GENEID, PROTEINLOC, REFAA, VARAA, llr) scan
#' against each variant's AA-change list columns (POSAA.delta, REFAA.delta,
#' VARAA.delta on full_table$df) and emits the per-variant shape consumed by
#' join_esm()'s "new additive multi-AA" branch: variant_id, variant,
#' total_llr, mean_llr, min_llr, n_mutations, per_position.
#'
#' @param scan_dt    data.table with columns GENEID, PROTEINLOC, REFAA, VARAA, llr
#' @param full_table cbe_full_export-shaped object (has $df with list-cols)
#' @return data.frame matching the "new additive" ESM2 variant-level schema
aggregate_proteome_scan_to_variants <- function(scan_dt, full_table) {
  full_df <- get_full_export_df(full_table)
  scan_dt <- data.table::as.data.table(scan_dt)
  data.table::setkey(scan_dt, GENEID, PROTEINLOC, VARAA)

  fd <- data.table::as.data.table(full_df)
  needed <- c("gUID", "GENEID", "POSAA.delta", "VARAA.delta")
  miss <- setdiff(needed, names(fd))
  if (length(miss)) {
    stop("full_table$df missing columns required for proteome-scan aggregation: ",
         paste(miss, collapse = ", "))
  }

  # Flatten variants into per-substitution rows, then look up llr.
  fd <- fd[lengths(POSAA.delta) > 0 & !is.na(GENEID)]
  flat <- data.table::data.table(
    gUID       = rep(fd$gUID,   lengths(fd$POSAA.delta)),
    GENEID     = rep(fd$GENEID, lengths(fd$POSAA.delta)),
    PROTEINLOC = as.integer(unlist(fd$POSAA.delta)),
    VARAA      = as.character(unlist(fd$VARAA.delta))
  )
  flat <- merge(flat, scan_dt[, .(GENEID, PROTEINLOC, VARAA, llr)],
                by = c("GENEID", "PROTEINLOC", "VARAA"),
                all.x = TRUE, sort = FALSE)

  per_var <- flat[!is.na(llr), .(
    total_llr   = sum(llr),
    mean_llr    = mean(llr),
    min_llr     = min(llr),
    n_mutations = .N,
    per_position = list(data.frame(PROTEINLOC = PROTEINLOC, VARAA = VARAA, llr = llr,
                                   stringsAsFactors = FALSE))
  ), by = gUID]

  out <- data.frame(
    variant_id   = as.character(per_var$gUID),
    variant      = as.character(per_var$gUID),  # alias; downstream only uses variant_id
    total_llr    = per_var$total_llr,
    mean_llr     = per_var$mean_llr,
    min_llr      = per_var$min_llr,
    n_mutations  = per_var$n_mutations,
    stringsAsFactors = FALSE
  )
  out$per_position <- per_var$per_position
  out
}

#' Resolve ESM gene statistics cache path.
#'
#' @param path            Path to raw ESM scores.
#' @param gene_stat_cache Optional explicit cache path.
#' @return Cache file path.
resolve_esm_gene_stat_cache <- function(path, gene_stat_cache = NULL) {
  if (!is.null(gene_stat_cache)) {
    return(gene_stat_cache)
  }

  cache_stub <- gsub("\\.[Rr][Dd][Ss]$|\\.(tsv|csv)$", "", basename(path))
  ya_cache(paste0(cache_stub, "_gene_stat.qs"))
}

#' Identify the gene column in an ESM data frame.
#'
#' @param esm ESM data frame.
#' @return Column name or NULL.
resolve_esm_gene_col <- function(esm) {
  gene_candidates <- c("GENEID", "seq_id", "matched_protein_gene")
  for (col in gene_candidates) {
    if (col %in% names(esm) && any(!is.na(esm[[col]]))) {
      return(col)
    }
  }

  NULL
}

#' Identify the primary metric column in an ESM data frame.
#'
#' @param esm ESM data frame.
#' @return Column name or NULL.
resolve_esm_metric_col <- function(esm) {
  metric_candidates <- c("esm_score", "mean_llr", "min_llr", "total_llr")
  for (col in metric_candidates) {
    if (col %in% names(esm) && any(!is.na(esm[[col]]))) {
      return(col)
    }
  }

  NULL
}

#' Compute per-gene ESM statistics (mean, median, SD).
#'
#' @param esm        ESM data frame.
#' @param gene_col   Optional explicit gene column.
#' @param metric_col Optional explicit metric column.
#' @return data.table with gene statistics.
compute_esm_gene_stat <- function(esm,
                                  gene_col = NULL,
                                  metric_col = NULL) {
  if (is.null(gene_col)) {
    gene_col <- resolve_esm_gene_col(esm)
  }
  if (is.null(metric_col)) {
    metric_col <- resolve_esm_metric_col(esm)
  }

  if (is.null(gene_col) || is.null(metric_col)) {
    return(data.table::data.table())
  }

  esm_dt <- data.table::as.data.table(esm)
  esm_dt <- esm_dt[!is.na(get(gene_col)) & !is.na(get(metric_col))]
  if (nrow(esm_dt) == 0L) {
    return(data.table::data.table())
  }

  gene_stat <- esm_dt[
    ,
    .(
      n_variants = .N,
      mean_esm = mean(get(metric_col), na.rm = TRUE),
      median_esm = stats::median(get(metric_col), na.rm = TRUE),
      sd_esm = stats::sd(get(metric_col), na.rm = TRUE)
    ),
    by = gene_col
  ]
  data.table::setnames(gene_stat, gene_col, "GENEID")
  gene_stat[, esm_metric := metric_col]
  data.table::setcolorder(gene_stat, c("GENEID", "n_variants", "mean_esm", "median_esm", "sd_esm", "esm_metric"))
  gene_stat[]
}

#' Save ESM gene statistics to cache.
#'
#' @param esm_gene_stat   Output of compute_esm_gene_stat().
#' @param gene_stat_cache Cache file path.
save_esm_gene_stat <- function(esm_gene_stat, gene_stat_cache) {
  dir.create(dirname(gene_stat_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(esm_gene_stat, gene_stat_cache)
  message("esm_gene_stat saved to: ", gene_stat_cache)
}

#' Load or compute ESM gene statistics.
#'
#' @param path            Path to raw ESM scores.
#' @param gene_stat_cache Optional explicit cache path.
#' @param use_cache       Whether to use existing cache.
#' @param preset          ESM format preset.
#' @return data.frame with annotated gene statistics.
load_esm_gene_stat <- function(path = NULL,
                               gene_stat_cache = NULL,
                               use_cache = TRUE,
                               preset = c("legacy", "orf_trans_all", "proteome_scan", "custom")) {
  preset <- match.arg(preset)
  resolved <- resolve_esm_preset(preset = preset, path = path, screen_cache = NULL)
  path <- resolved$path
  gene_stat_cache <- resolve_esm_gene_stat_cache(path, gene_stat_cache = gene_stat_cache)

  res <- NULL
  if (use_cache && !is_cache_stale(gene_stat_cache, path)) {
    message("Loading esm_gene_stat from cache: ", gene_stat_cache)
    cached <- qs2::qs_read(gene_stat_cache)
    required_cols <- c("essential", "orf_classification")
    if (all(required_cols %in% names(cached))) {
      res <- cached
      attr(res, "was_cached") <- TRUE
    } else {
      message("esm_gene_stat cache missing annotation columns; rebuilding.")
    }
  }

  if (is.null(res)) {
    if (preset == "proteome_scan") {
      # Aggregate per-gene over the full proteome scan (every substitution),
      # not just screen-targetable variants. Excludes synonymous (llr == 0).
      scan <- data.table::as.data.table(
        readr::read_tsv(path, show_col_types = FALSE)
      )
      esm_gene_stat <- scan[REFAA != VARAA, .(
        mean_esm   = mean(llr, na.rm = TRUE),
        median_esm = stats::median(llr, na.rm = TRUE),
        sd_esm     = stats::sd(llr,   na.rm = TRUE),
        min_esm    = min(llr,  na.rm = TRUE),
        n_substitutions = .N
      ), by = .(GENEID)]
      esm_gene_stat <- as.data.frame(esm_gene_stat)
    } else {
      esm <- load_esm(path = path, use_cache = FALSE, preset = preset)
      esm_gene_stat <- compute_esm_gene_stat(esm)
    }
    sgd_orf_status <- load_sgd_orf_status()
    res <- dplyr::left_join(
      esm_gene_stat,
      sgd_orf_status[, c("GENEID", "orf_classification", "uncharacterized_orf", "essential")],
      by = "GENEID"
    )
    attr(res, "was_cached") <- FALSE
  }

  if (use_cache && !is.null(res) && !attr(res, "was_cached")) {
    save_esm_gene_stat(res, gene_stat_cache)
  }

  res
}

#' Save ESM screened cache.
#'
#' @param esm_screen   Output of screen_esm().
#' @param screen_cache Cache file path.
save_esm_screen <- function(esm_screen, screen_cache = ya_cache("esm_screen.qs")) {
  dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(esm_screen, screen_cache)
  message("esm_screen saved to: ", screen_cache)
}

#' Join ESM scores into cbe_data_annot_id.
#'
#' Legacy screen format:
#' - builds $esm_long keyed by AA-change identifier
#' - adds esm_score_min to $df
#'
#' New additive multi-AA ESM2 format:
#' - joins one row per variant_id/gUID
#' - adds esm_total_llr, esm_mean_llr, esm_score_min, esm_stop_proxy,
#'   esm_n_mutations to $df
#'
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param esm_screen        Filtered ESM data frame (from load_esm())
#' @return cbe_data_annot_id with ESM-derived columns added
join_esm <- function(cbe_data_annot_id, esm_screen) {
  df <- data.table::as.data.table(cbe_data_annot_id$df)
  stop_rows <- df$CONSEQUENCE %in% "stop_gained"

  # Legacy flat AA-change screen
  if ("yeast_edit_str_w_alt" %in% names(esm_screen)) {
    gaaid_flat <- data.table::data.table(
      gUID       = rep(df$gUID, lengths(df$gene_aa_id)),
      gene_aa_id = unlist(df$gene_aa_id)
    )

    esm_dt <- data.table::as.data.table(esm_screen)[
      , .(gene_aa_id = yeast_edit_str_w_alt, seq_id, mut_name, esm_score)
    ]

    esm_long <- merge(gaaid_flat, esm_dt, by = "gene_aa_id", all.x = FALSE)
    data.table::setkeyv(esm_long, "gUID")
    cbe_data_annot_id$esm_long <- esm_long

    esm_sum <- esm_long[order(esm_score), .(esm_score_min = esm_score[1]), by = gUID]
    cbe_data_annot_id$df <- merge(df, esm_sum, by = "gUID", all.x = TRUE)
    cbe_data_annot_id$df[stop_rows, esm_score_min := NA_real_]

    report_join_coverage(cbe_data_annot_id$df, "esm_score_min", "ESM Legacy",
                         target_consequences = "nonsynonymous")

    return(cbe_data_annot_id)
  }

  # New additive multi-AA variant-level screen
  if (all(c("variant_id", "total_llr", "mean_llr") %in% names(esm_screen))) {
    esm_dt <- data.table::as.data.table(esm_screen)[
      , .(
          gUID = as.character(variant_id),
          esm_total_llr = total_llr,
          esm_mean_llr = mean_llr,
          esm_score_min = if ("min_llr" %in% names(esm_screen)) min_llr else NA_real_,
          esm_stop_proxy = if ("stop_llr" %in% names(esm_screen)) stop_llr else NA_real_,
          esm_n_mutations = n_mutations
        )
    ]

    cbe_data_annot_id$esm_long <- esm_dt
    cbe_data_annot_id$df <- merge(df, esm_dt, by = "gUID", all.x = TRUE)
    cbe_data_annot_id$df[stop_rows, esm_score_min := NA_real_]

    report_join_coverage(cbe_data_annot_id$df, "esm_total_llr", "ESM2",
                         target_consequences = "nonsynonymous")

    return(cbe_data_annot_id)
  }

  stop("Unsupported ESM object passed to join_esm().")
}
