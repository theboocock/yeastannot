#' Return standard VEP output header columns for yeast.
#' @return Character vector of column names.
yeast_variant_annotation_header <- function() {
  c(
    "Uploaded_variation",
    "Location",
    "Allele",
    "Gene",
    "Feature",
    "Feature_type",
    "Consequence",
    "cDNA_position",
    "CDS_position",
    "Protein_position",
    "Amino_acids",
    "Codons",
    "Existing_variation",
    "Extra"
  )
}

#' Add severity factors and allele IDs to raw yeast variant annotations.
#'
#' @param variant_annotations_yeast data.table from read_yeast_variant_annotations()
#' @return Updated data.table.
annotate_yeast_variant_annotations <- function(variant_annotations_yeast) {
  severity_levels <- c("HIGH", "MODERATE", "LOW", "MODIFIER")
  severity_map <- list(
    HIGH = c(
      "transcript_ablation",
      "splice_acceptor_variant",
      "splice_donor_variant",
      "stop_gained",
      "frameshift_variant",
      "stop_lost",
      "start_lost"
    ),
    MODERATE = c(
      "inframe_insertion",
      "inframe_deletion",
      "missense_variant",
      "protein_altering_variant"
    ),
    LOW = c(
      "synonymous_variant",
      "stop_retained_variant",
      "incomplete_terminal_codon_variant"
    ),
    MODIFIER = c(
      "splice_region_variant",
      "coding_sequence_variant",
      "5_prime_UTR_variant",
      "3_prime_UTR_variant",
      "intron_variant",
      "upstream_gene_variant",
      "downstream_gene_variant",
      "intergenic_variant",
      "non_coding_transcript_exon_variant"
    )
  )

  make_consequence_pattern <- function(terms) {
    escaped_terms <- gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", terms, perl = TRUE)
    paste0("(^|&)(", paste(escaped_terms, collapse = "|"), ")(&|$)")
  }
  severity_patterns <- lapply(severity_map, make_consequence_pattern)

  consequence <- variant_annotations_yeast$Consequence
  severity_chr <- data.table::fcase(
    !is.na(consequence) & grepl(severity_patterns$HIGH, consequence, perl = TRUE), "HIGH",
    !is.na(consequence) & grepl(severity_patterns$MODERATE, consequence, perl = TRUE), "MODERATE",
    !is.na(consequence) & grepl(severity_patterns$LOW, consequence, perl = TRUE), "LOW",
    !is.na(consequence) & grepl(severity_patterns$MODIFIER, consequence, perl = TRUE), "MODIFIER",
    default = NA_character_
  )
  variant_annotations_yeast[,
    severity := factor(severity_chr, levels = severity_levels, ordered = TRUE)
  ]

  variant_annotations_yeast$allele_id <- paste(
    variant_annotations_yeast$Uploaded_variation,
    variant_annotations_yeast$Allele,
    sep = "_"
  )

  variant_annotations_yeast
}

#' Read raw VEP output for yeast variants.
#'
#' @param path Path to variant_effect_output.txt
#' @return data.table with severity and allele_id added.
read_yeast_variant_annotations <- function(path = "data/yeast_population/variant_effect_output.txt") {
  variant_annotations_yeast <- data.table::fread(path, comment.char = "#", header = FALSE)
  colnames(variant_annotations_yeast) <- yeast_variant_annotation_header()
  annotate_yeast_variant_annotations(variant_annotations_yeast)
}

#' Build a summary of the best-severity annotation per variant.
#'
#' @param variant_annotations_yeast data.table with severity and allele_id.
#' @return List with $df_picked and $best_severity_conflicts.
build_yeast_variant_annotation_summary <- function(variant_annotations_yeast) {
  dt <- data.table::as.data.table(data.table::copy(variant_annotations_yeast))

  dt[, n_annotations := .N, by = allele_id]
  dt[, severity_rank := as.integer(severity)]
  dt[, best_severity_rank := {
    ranks <- severity_rank[!is.na(severity_rank)]
    if (length(ranks) == 0L) NA_integer_ else min(ranks)
  }, by = allele_id]
  dt[, is_best_severity := !is.na(best_severity_rank) & severity_rank == best_severity_rank]

  best_rows <- dt[is_best_severity == TRUE]
  best_rows[, n_best_annotations := .N, by = allele_id]
  best_rows[, best_severity_conflict := n_best_annotations > 1L]

  # Keep a deterministic representative row per allele_id, but retain all tied
  # best-severity rows separately so ambiguous VEP outcomes are inspectable.
  df_picked <- best_rows[, .SD[1], by = allele_id]
  best_severity_conflicts <- best_rows[best_severity_conflict == TRUE]

  drop_cols <- c("severity_rank", "best_severity_rank", "is_best_severity")
  dt[, (drop_cols) := NULL]
  df_picked[, (drop_cols) := NULL]
  best_severity_conflicts[, (drop_cols) := NULL]

  ref <- sub("^([^_]*_){3}([^_]+).*", "\\2", df_picked$allele_id)
  df_picked$allele_id_match <- paste(df_picked$Location, ref, df_picked$Allele, sep = ":")
  ref_conflict <- sub("^([^_]*_){3}([^_]+).*", "\\2", best_severity_conflicts$allele_id)
  best_severity_conflicts$allele_id_match <- paste(
    best_severity_conflicts$Location, ref_conflict, best_severity_conflicts$Allele, sep = ":"
  )

  list(
    df_picked = df_picked,
    best_severity_conflicts = best_severity_conflicts
  )
}

#' Build a summary of the best-severity annotation per (variant, gene) pair.
#'
#' @param variant_annotations_yeast data.table with severity, allele_id, and Gene.
#' @return data.table with one row per variant-gene pair.
build_yeast_variant_annotation_gene_summary <- function(variant_annotations_yeast) {
  dt <- data.table::as.data.table(data.table::copy(variant_annotations_yeast))
  dt <- dt[Feature_type == "Transcript"]

  dt[, n_annotations := .N, by = .(allele_id, Gene)]
  dt[, severity_rank := as.integer(severity)]
  dt[, best_severity_rank := {
    ranks <- severity_rank[!is.na(severity_rank)]
    if (length(ranks) == 0L) NA_integer_ else min(ranks)
  }, by = .(allele_id, Gene)]
  dt[, is_best_severity := !is.na(best_severity_rank) & severity_rank == best_severity_rank]

  best_rows <- dt[is_best_severity == TRUE]
  best_rows[, n_best_annotations := .N, by = .(allele_id, Gene)]
  best_rows[, best_severity_conflict := n_best_annotations > 1L]

  summary_dt <- best_rows[, .SD[1], by = .(allele_id, Gene)]

  drop_cols <- c("severity_rank", "best_severity_rank", "is_best_severity")
  summary_dt[, (drop_cols) := NULL]

  ref <- sub("^([^_]*_){3}([^_]+).*", "\\2", summary_dt$allele_id)
  summary_dt$allele_id_match <- paste(summary_dt$Location, ref, summary_dt$Allele, sep = ":")
  summary_dt
}

ensure_yeast_variant_annotation_caches <- function(
  path = "data/yeast_population/variant_effect_output.txt",
  summary_cache = ya_cache("yeast_var_annot_summary.qs"),
  gene_summary_cache = ya_cache("yeast_var_annot_gene_summary.qs")
) {
  need_summary <- is_cache_stale(summary_cache, path)
  need_gene_summary <- is_cache_stale(gene_summary_cache, path)

  if (!need_summary && !need_gene_summary) {
    return(invisible(NULL))
  }

  variant_annotations_yeast <- read_yeast_variant_annotations(path = path)
  dir.create(dirname(summary_cache), showWarnings = FALSE, recursive = TRUE)

  if (need_summary) {
    summary <- build_yeast_variant_annotation_summary(variant_annotations_yeast)
    qs2::qs_save(summary, summary_cache)
    message("yeast_var_annot_summary saved to: ", summary_cache)
  }

  if (need_gene_summary) {
    gene_summary <- build_yeast_variant_annotation_gene_summary(variant_annotations_yeast)
    qs2::qs_save(gene_summary, gene_summary_cache)
    message("yeast_var_annot_gene_summary saved to: ", gene_summary_cache)
  }

  invisible(NULL)
}

load_yeast_variant_annotation_gene_summary <- function(
  path = "data/yeast_population/variant_effect_output.txt",
  gene_summary_cache = ya_cache("yeast_var_annot_gene_summary.qs")
) {
  if (!is_cache_stale(gene_summary_cache, path)) {
    message("Loading yeast variant gene summary from cache: ", gene_summary_cache)
    return(qs2::qs_read(gene_summary_cache))
  }

  ensure_yeast_variant_annotation_caches(
    path = path,
    gene_summary_cache = gene_summary_cache
  )
  qs2::qs_read(gene_summary_cache)
}

load_yeast_variant_annotations <- function(
  path = "data/yeast_population/variant_effect_output.txt",
  summary_cache = ya_cache("yeast_var_annot_summary.qs"),
  screen_cache = ya_cache("yeast_var_annot_screen.qs"),
  full_table = NULL
) {
  res <- NULL
  if (!is.null(full_table) && !is_cache_stale(screen_cache, path)) {
    message("Loading screened yeast variant annotations from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
  }

  if (is.null(res)) {
    if (file.exists(summary_cache)) {
      message("Loading yeast variant annotation summary from cache: ", summary_cache)
      res <- qs2::qs_read(summary_cache)
    } else {
      ensure_yeast_variant_annotation_caches(
        path = path,
        summary_cache = summary_cache
      )
      res <- qs2::qs_read(summary_cache)
    }
    attr(res, "was_cached") <- FALSE
  }

  if (!is.null(res) && !attr(res, "was_cached")) {
    if (!is.null(full_table)) {
      prot_df_allele <- get_full_variant_lookup(full_table, "prot_df_allele")
      res <- screen_yeast_variant_annotations(res, prot_df_allele)
      save_yeast_variant_annotation_screen(res, screen_cache)
    }
  }

  res
}

#' Screen yeast variant annotations to CBE-relevant protein variants and save cache.
#'
#' Filters df_picked to gene_aa_id values present in prot_df_allele so only
#' variants matchable to the CBE screen are retained. Saves to screen_cache for
#' fast loading on subsequent runs.
#'
#' @param yeast_var_annot  Output of load_yeast_variant_annotations()
#' @param prot_df_allele   Named list from cbe_data_annot_id$prot_df_allele
#' @param screen_cache     Path to write the screened cache
#' @return Screened df_picked data.table
save_yeast_variant_annotation_screen <- function(
  yeast_var_annot,
  screen_cache = ya_cache("yeast_var_annot_screen.qs")
) {
  dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(yeast_var_annot, screen_cache)
  message("yeast_var_annot_screen saved to: ", screen_cache)
}

filter_yeast_variant_annotation_dt <- function(dp, prot_df_allele) {
  dp <- data.table::as.data.table(dp)
  dp <- dp[!is.na(Amino_acids) & grepl("/", Amino_acids) & Amino_acids != "-"]
  dp[, c("ref_aa", "alt_aa") := data.table::tstrsplit(Amino_acids, "/", fixed = TRUE)]
  dp$gene_aa_id <- paste(dp$Gene, dp$Protein_position, dp$ref_aa, dp$alt_aa, sep = ":")
  dp[gene_aa_id %in% names(prot_df_allele)]
}

screen_yeast_variant_annotations <- function(yeast_var_annot, prot_df_allele) {
  if (data.table::is.data.table(yeast_var_annot)) {
    return(filter_yeast_variant_annotation_dt(yeast_var_annot, prot_df_allele))
  }

  out <- yeast_var_annot
  out$df_picked <- filter_yeast_variant_annotation_dt(yeast_var_annot$df_picked, prot_df_allele)
  if ("best_severity_conflicts" %in% names(out) && !is.null(out$best_severity_conflicts)) {
    out$best_severity_conflicts <- filter_yeast_variant_annotation_dt(
      out$best_severity_conflicts, prot_df_allele
    )
  }
  out
}
