## annotation_utils.R
##
## Shared utility functions for variant annotation and data table derivation.

#' Report the coverage of an annotation join.
#'
#' @param df                  The data frame after joining.
#' @param column              The key column to check for NAs.
#' @param label               Human-readable name for the tool.
#' @param target_scope        Coverage denominator to use. One of "coding"
#'                            (default), "genomic", or "custom".
#' @param target_consequences Optional character vector of consequences to restrict
#'                            the report to (e.g. c("nonsynonymous", "stop_gained")).
report_join_coverage <- function(df,
                                 column,
                                 label,
                                 target_scope = c("coding", "genomic", "custom"),
                                 target_consequences = NULL) {
  if (missing(target_scope) && !is.null(target_consequences)) {
    target_scope <- "custom"
  } else {
    target_scope <- match.arg(target_scope)
  }

  if (!column %in% names(df)) {
    message(sprintf("[%s] Coverage: 0%% (Column '%s' not found)", label, column))
    return(invisible(NULL))
  }

  # 1. Calculate coverage for the target subset (the "realistic" part)
  if (target_scope == "genomic") {
    target_rows <- !(df$CONSEQUENCE %in% c("randomer"))
    sub_label <- "all genomic"
  } else if (target_scope == "coding") {
    target_rows <- !(df$CONSEQUENCE %in% c("non-coding", "noncoding", "randomer"))
    sub_label <- "all coding"
  } else {
    if (is.null(target_consequences)) {
      stop("target_consequences must be provided when target_scope = 'custom'")
    }
    target_rows <- df$CONSEQUENCE %in% target_consequences
    sub_label <- paste(target_consequences, collapse = "/")
  }

  n_target_total <- sum(target_rows, na.rm = TRUE)
  if (n_target_total == 0) return(invisible(NULL))

  n_target_present <- sum(!is.na(df[[column]][target_rows]))
  target_pct <- (n_target_present / n_target_total) * 100

  # 2. Identify missingness context (which genes are affected?)
  missing_genes <- character(0)
  if (n_target_present < n_target_total) {
    missing_genes <- unique(df$GENEID[target_rows & is.na(df[[column]])])
    missing_genes <- missing_genes[!is.na(missing_genes)]
  }

  # 3. Informational: How much is unscored?
  unscored_rows <- !target_rows & !(df$CONSEQUENCE %in% c("randomer"))
  n_unscored <- sum(unscored_rows, na.rm = TRUE)

  # 4. Construct the message
  msg <- sprintf("[%s] Coverage (%s): %.1f%% (%d/%d)",
                 label, sub_label, target_pct, n_target_present, n_target_total)

  if (length(missing_genes) > 0) {
    gene_context <- if (length(missing_genes) <= 3) {
      paste(missing_genes, collapse = ", ")
    } else {
      sprintf("%d genes (inc. %s...)", length(missing_genes), paste(head(missing_genes, 2), collapse = ", "))
    }
    msg <- sprintf("%s -- %d missing in %s", msg, n_target_total - n_target_present, gene_context)
  }

  if (n_unscored > 0) {
    msg <- sprintf("%s | %d variants not applicable", msg, n_unscored)
  }

  message(msg)
}

#' Flatten a list-column of character vectors into a single character column.
#'
#' @param x   List of character vectors.
#' @param sep Separator for joining elements.
#' @return Character vector.
flatten_listcol_chr <- function(x, sep = ";") {
  vapply(x, function(v) {
    if (length(v) == 0 || all(is.na(v))) "" else paste(v, collapse = sep)
  }, character(1))
}

#' Flatten amino acid change details into a single character column.
#'
#' @param pos List of position vectors.
#' @param ref List of reference AA vectors.
#' @param alt List of alternate AA vectors.
#' @param sep Separator for joining elements.
#' @return Character vector (e.g., "A12B;C34D").
flatten_aa_change <- function(pos, ref, alt, sep = ";") {
  vapply(seq_along(pos), function(i) {
    p <- pos[[i]]
    r <- ref[[i]]
    a <- alt[[i]]

    if (length(p) == 0 || all(is.na(p))) {
      return("")
    }

    paste0(r, p, a, collapse = sep)
  }, character(1))
}

#' Load CDS and protein lengths from the yeast reference FASTA.
#'
#' @param cds_fasta_path Path to orf_coding_all FASTA.
#' @return Tibble with GENEID, cds_length_nt, and protein_length_codons.
load_cds_lengths <- function(
  cds_fasta_path = ya_extdata("orf_coding_all_R64-5-1_20240529.fasta.gz")
) {
  if (!file.exists(cds_fasta_path)) {
    message("CDS FASTA not found: ", cds_fasta_path)
    return(NULL)
  }

  cds_orf <- Biostrings::readDNAStringSet(cds_fasta_path)
  tibble::tibble(
    GENEID = sub(" .*", "", names(cds_orf)),
    cds_length_nt = nchar(as.character(cds_orf)),
    protein_length_codons = nchar(as.character(cds_orf)) %/% 3L
  )
}

#' Apply shared annotation joins to a CBE variant data container.
#'
#' @param cbe_data_annot_id CBE variant data container (list with $df)
#' @param ... Arguments passed to apply_shared_annotation_joins_df
#' @return Updated cbe_data_annot_id
apply_shared_annotation_joins <- function(cbe_data_annot_id, ...) {
  cbe_data_annot_id$df <- apply_shared_annotation_joins_df(cbe_data_annot_id$df, ...)
  cbe_data_annot_id
}

#' Apply shared annotation joins to a CBE variant data frame.
#'
#' @param df                   CBE variant data frame
#' @param phylop               PhastCons scores
#' @param phastcons            PhastCons scores
#' @param costanzo             Costanzo fitness data
#' @param codonfm              CodonFM scores
#' @param gene_pnps            Gene pN/pS scores
#' @param sgd_orf_status       SGD ORF status
#' @param gene_expr            Gene expression data
#' @param cds_lengths          CDS lengths (from load_cds_lengths)
#' @param biogrid              BioGRID per-gene PPI summary (output of load_biogrid)
#' @return Updated data frame
apply_shared_annotation_joins_df <- function(
  df,
  phylop = NULL,
  phastcons = NULL,
  costanzo = NULL,
  codonfm = NULL,
  gene_pnps = NULL,
  sgd_orf_status = NULL,
  gene_expr = NULL,
  cds_lengths = NULL,
  biogrid = NULL,
  esm_gene_stat = NULL,
  esm1b_gene_stat = NULL,
  bystander_consequences = NULL,
  gene_overlap = NULL
) {
  if (!is.null(phylop)) {
    df <- dplyr::left_join(df, phylop, by = c("chr", "pos"))
    df$phylop_score[is.na(df$phylop_score)] <- 0
  }

  if (!is.null(phastcons)) {
    df <- join_phastcons(df, phastcons)
  }

  if (!is.null(costanzo)) {
    df <- dplyr::left_join(
      df,
      costanzo[, c("GENEID", "costanzo_ypd_fitness", "costanzo_gal_fitness", "costanzo_is_ts_allele")],
      by = c("model_gene_id" = "GENEID")
    )
    # Imputation moved below the essential join — see "essential-gated costanzo
    # imputation" block.
  }

  if (!is.null(codonfm)) {
    df <- dplyr::left_join(df, codonfm, by = "gUID")
  }

  if (!is.null(gene_pnps)) {
    pnps_cols <- c("GENEID", intersect(c("pnps", "pN", "pS", "n_syn", "n_nonsyn"),
                                       names(gene_pnps)))
    df <- dplyr::left_join(
      df,
      gene_pnps[, pnps_cols, with = FALSE],
      by = c("model_gene_id" = "GENEID")
    )
  }

  if (!is.null(sgd_orf_status)) {
    sgd_cols <- setdiff(names(sgd_orf_status), "GENEID")
    df <- df %>%
      dplyr::select(-dplyr::any_of(sgd_cols)) %>%
      dplyr::left_join(sgd_orf_status, by = c("model_gene_id" = "GENEID")) %>%
      dplyr::mutate(essential = dplyr::coalesce(essential, FALSE))
  }

  # Essential-gated costanzo imputation.
  #   Policy: gate on SGD `essential` flag (NOT on costanzo_is_ts_allele).
  #     - essential genes -> impute fitness to min (worst non-TS fitness)
  #     - non-essential genes -> keep measured value or NA (xgboost handles NA)
  #   The ts_allele flag stays as a feature; NA-for-missing genes stays NA.
  #   Min is computed from non-TS-allele genes only so unreliable semi-permissive
  #   TS measurements don't bias the floor.
  if (!is.null(costanzo) && "essential" %in% names(df)) {
    ypd_min <- min(costanzo$costanzo_ypd_fitness[!costanzo$costanzo_is_ts_allele],
                   na.rm = TRUE)
    gal_min <- min(costanzo$costanzo_gal_fitness[!costanzo$costanzo_is_ts_allele],
                   na.rm = TRUE)
    df$costanzo_ypd_fitness <- ifelse(df$essential %in% TRUE,
                                      ypd_min, df$costanzo_ypd_fitness)
    df$costanzo_gal_fitness <- ifelse(df$essential %in% TRUE,
                                      gal_min, df$costanzo_gal_fitness)
  }

  # Strand-agnostic gene-extent overlap with Verified ORFs. Runs after the
  # essential join so any_overlap_is_essential can use the populated flag.
  if (!is.null(gene_overlap)) {
    df <- join_gene_overlap_meta(df, gene_overlap)
  }

  if (!is.null(biogrid)) {
    # Joins by model_gene_id (= ORF). model_gene_id is coalesce(GENEID,
    # nearest_GENEID), so noncoding variants get the nearest gene's PPI
    # info — same convention as expression/Costanzo/pN-pS joins above.
    df <- join_biogrid(df, biogrid, by_col = "model_gene_id")
  }

  if (!is.null(esm_gene_stat)) {
    # Per-gene ESM tolerance summary as a gene-essentiality prior.
    # median_esm = central tendency of AA-change damage; sd_esm = how
    # heterogeneous the gene's positions are (high sd → some critical sites).
    df <- dplyr::left_join(
      df,
      data.frame(model_gene_id = esm_gene_stat$GENEID,
                 gene_esm_median = esm_gene_stat$median_esm,
                 gene_esm_sd     = esm_gene_stat$sd_esm,
                 stringsAsFactors = FALSE),
      by = "model_gene_id"
    )
  }

  if (!is.null(esm1b_gene_stat)) {
    # Per-gene ESM1b tolerance summary, parallel to esm_gene_stat above.
    df <- dplyr::left_join(
      df,
      data.frame(model_gene_id = esm1b_gene_stat$GENEID,
                 gene_esm1b_median = esm1b_gene_stat$median_esm,
                 gene_esm1b_sd     = esm1b_gene_stat$sd_esm,
                 stringsAsFactors = FALSE),
      by = "model_gene_id"
    )
  }

  if (!is.null(bystander_consequences)) {
    # Per-guide bystander single-edit consequence counts (built by
    # tools/bystander_consequences/01_build.R). 16 columns:
    # bystander_<missense|syn|stop|noncoding>_count_<canonical|high|other|outer>.
    df <- dplyr::left_join(df, bystander_consequences, by = "gUID")
    bcols <- setdiff(names(bystander_consequences), "gUID")
    for (col in bcols) df[[col]][is.na(df[[col]])] <- 0L
  }

  if (!is.null(gene_expr)) {
    df <- dplyr::left_join(df, gene_expr, by = c("GENEID" = "gene_id"))
    nearest_gene_expr <- gene_expr %>%
      dplyr::rename(
        nearest_GENEID = gene_id,
        nearest_gene_gal_2pct_mean_fpkm = gal_2pct_mean_fpkm,
        nearest_gene_gal_2pct_log2_mean_fpkm = gal_2pct_log2_mean_fpkm
      )
    df <- dplyr::left_join(df, nearest_gene_expr, by = "nearest_GENEID") %>%
      dplyr::mutate(
        gene_gal_2pct_log2_mean_fpkm = dplyr::coalesce(
          gal_2pct_log2_mean_fpkm,
          nearest_gene_gal_2pct_log2_mean_fpkm
        )
      )
  }

  if (!is.null(cds_lengths)) {
    df <- dplyr::left_join(df, cds_lengths, by = "GENEID")
    if ("PROTEINLOC" %in% names(df)) {
      df <- df %>%
        dplyr::mutate(
          codon_position = vapply(PROTEINLOC, function(x) {
            if (length(x) == 0L || is.na(x[1])) return(NA_real_)
            mean(as.integer(x))
          }, numeric(1)),
          codon_position_rel = dplyr::if_else(
            !is.na(codon_position) & !is.na(protein_length_codons) & protein_length_codons > 0,
            codon_position / protein_length_codons,
            NA_real_
          ),
          log_codon_position = log1p(codon_position)
        )
    }
  }

  df
}


## ---- cache staleness -------------------------------------------------------
##
## Moved here from cache.R on 2026-10-21, unchanged. Eleven annotation and loader
## files call it, while cache.R itself calls six of those files' save_* functions,
## so the two formed a cycle rather than a dependency. With these 15 lines on this
## side the direction flips and the cycle is gone.

#' Check if a cache file is older than its source file.
#'
#' @param cache_path  Path to the .qs cache file.
#' @param source_path Path to the raw source file (e.g. .tsv or .rds).
#' @return Logical. TRUE if the source is newer than the cache (or cache is missing).
is_cache_stale <- function(cache_path, source_path) {
  if (!file.exists(cache_path)) return(TRUE)
  if (is.null(source_path) || !file.exists(source_path)) return(FALSE)

  # mtime returns a POSIXct object
  cache_mtime  <- file.info(cache_path)$mtime
  source_mtime <- file.info(source_path)$mtime

  # If source was modified AFTER cache, it's stale
  is_stale <- source_mtime > cache_mtime
  if (is_stale) {
    message(sprintf("Cache is stale: %s (source %s is newer)",
                    basename(cache_path), basename(source_path)))
  }
  is_stale
}
