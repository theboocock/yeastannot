## annotation_yeast_population.R
##
## Join yeast population allele frequencies to CBE variant tables.
## Two-pass strategy:
##   Pass 1 (SNP)  — exact vcf_id match via snp_df
##   Pass 2 (AA)   — protein-level match via prot_df_allele + VEP annotations,
##                   for nonsynonymous/stop variants where the population carries
##                   the same amino acid change via a different SNP
##
## Produces three match flags plus fallback-collapsed population fields:
##   in_yeast_population_snp — matched at SNP level
##   in_yeast_population_aa  — matched at amino acid level only
##   in_yeast_population     — either match

#' Join yeast population allele frequencies to a CBE variant data container.
#'
#' @param cbe_data_annot_id   CBE variant data container (list with $df and
#'   $variant_lookups)
#' @param allele_frequencies  Output of load_yeast_af()
#' @param yeast_var_annot     df_picked from load_yeast_variant_annotations() (optional)
#' @return cbe_data_annot_id with updated $df containing population fields
join_yeast_population <- function(cbe_data_annot_id,
                                  allele_frequencies,
                                  yeast_var_annot = NULL) {
  df             <- cbe_data_annot_id$df
  snp_df         <- get_full_variant_lookup(cbe_data_annot_id, "snp_df")
  prot_df_allele <- get_full_variant_lookup(cbe_data_annot_id, "prot_df_allele")

  af_dt   <- data.table::as.data.table(allele_frequencies)
  af_cols <- setdiff(names(af_dt), c("allele_id", "CHROM", "POS", "REF", "ALT"))

  ## ── Pass 1: exact SNP match ───────────────────────────────────────────────
  common <- intersect(names(snp_df), af_dt$allele_id)
  ## Force explicit types so empty `common` doesn't drop the gUID column
  ## (data.table silently drops NULL-valued columns at construction).
  flat1 <- data.table::data.table(
    gUID      = if (length(common)) unlist(snp_df[common]) else character(0),
    allele_id = if (length(common)) rep(common, lengths(snp_df[common])) else character(0)
  )
  flat1 <- flat1[af_dt, on = "allele_id", nomatch = 0]
  flat1 <- flat1[gUID %in% df$gUID]

  ## ── Pass 2: protein-level fallback ───────────────────────────────────────
  flat2 <- data.table::data.table()
  if (!is.null(prot_df_allele) && !is.null(yeast_var_annot)) {
    va <- data.table::as.data.table(
      if (is.list(yeast_var_annot) && "df_picked" %in% names(yeast_var_annot)) {
        yeast_var_annot$df_picked
      } else {
        yeast_var_annot
      }
    )
    va <- va[grepl("missense_variant|stop_gained", Consequence) &
               Amino_acids != "-" & grepl("/", Amino_acids)]
    va[, c("ref_aa", "alt_aa") := data.table::tstrsplit(Amino_acids, "/", fixed = TRUE)]
    va$gene_aa_id <- paste(va$Gene, va$Protein_position, va$ref_aa, va$alt_aa, sep = ":")
    va <- va[af_dt, on = c(allele_id_match = "allele_id"), nomatch = 0]

    common_prot <- intersect(va$gene_aa_id, names(prot_df_allele))
    if (length(common_prot) > 0) {
      flat2 <- data.table::data.table(
        gUID       = unlist(prot_df_allele[common_prot]),
        gene_aa_id = rep(common_prot, lengths(prot_df_allele[common_prot]))
      )
      va_best <- va[gene_aa_id %in% common_prot][order(-AF),
                    lapply(.SD, function(x) x[1]), by = gene_aa_id, .SDcols = af_cols]
      flat2 <- flat2[va_best, on = "gene_aa_id", nomatch = 0]
      flat2 <- flat2[gUID %in% df$gUID & !gUID %in% flat1$gUID]
      flat2[, gene_aa_id := NULL]
    }
  }

  ## ── Summarise each pass, suffix AF columns ────────────────────────────────
  summarise_pass <- function(flat, suffix) {
    if (nrow(flat) == 0) return(data.table::data.table(gUID = character(0)))
    cols <- intersect(af_cols, names(flat))
    s <- flat[order(-AF), lapply(.SD, function(x) x[1]), by = gUID, .SDcols = cols]
    data.table::setnames(s, cols, paste0(cols, suffix))
    s
  }

  snp_sum <- summarise_pass(flat1, "_snp")
  aa_sum  <- summarise_pass(flat2, "_aa")

  ## ── Match-cleanness counts ────────────────────────────────────────────────
  ## n_edit_bases: total SNVs in this gUID's edit (1 for single-base edits,
  ##   >1 for multi-base edits). n_snp_matched: how many of those SNVs are
  ##   present in the population. Same for AA: n_aa_changes vs n_aa_matched.
  ## natural_*_match_type ∈ {none, single_clean, full_multi, partial_multi}.
  snp_matched_counts <- if (nrow(flat1)) {
    flat1[, .(n_snp_matched = data.table::uniqueN(allele_id)), by = gUID]
  } else data.table::data.table(gUID = character(0), n_snp_matched = integer(0))

  aa_matched_counts <- if (nrow(flat2)) {
    flat2[, .(n_aa_matched = .N), by = gUID]   # already de-duped per gUID×gene_aa_id
  } else data.table::data.table(gUID = character(0), n_aa_matched = integer(0))

  edit_counts <- data.table::data.table(
    gUID         = df$gUID,
    n_edit_bases = lengths(df$vcf_id),
    n_aa_changes = vapply(df$gene_aa_id, function(x) {
      if (is.null(x) || (length(x) == 1L && is.na(x[[1]]))) 0L else length(x)
    }, integer(1))
  )
  edit_counts <- edit_counts[snp_matched_counts, on = "gUID"][
    , n_snp_matched := data.table::fifelse(is.na(n_snp_matched), 0L, n_snp_matched)]
  edit_counts <- edit_counts[aa_matched_counts, on = "gUID"][
    , n_aa_matched := data.table::fifelse(is.na(n_aa_matched), 0L, n_aa_matched)]
  classify_match <- function(n_edit, n_matched) {
    data.table::fcase(
      n_matched == 0L,                       "none",
      n_edit == 1L & n_matched == 1L,        "single_clean",
      n_edit  > 1L & n_matched == n_edit,    "full_multi",
      n_edit  > 1L & n_matched <  n_edit,    "partial_multi",
      default = "none"
    )
  }
  edit_counts[, natural_snp_match_type := classify_match(n_edit_bases, n_snp_matched)]
  edit_counts[, natural_aa_match_type  := classify_match(n_aa_changes, n_aa_matched)]
  # n_aa_changes is set upstream in make_full_cbe_export(); drop to avoid join clash
  edit_counts[, n_aa_changes := NULL]

  out <- df %>%
    dplyr::left_join(snp_sum, by = "gUID") %>%
    dplyr::left_join(aa_sum,  by = "gUID") %>%
    dplyr::left_join(as.data.frame(edit_counts), by = "gUID")

  for (col in af_cols) {
    snp_col <- paste0(col, "_snp")
    aa_col  <- paste0(col, "_aa")
    if (snp_col %in% names(out) || aa_col %in% names(out)) {
      out[[col]] <- dplyr::coalesce(out[[snp_col]], out[[aa_col]])
    }
  }

  aa_cols <- paste0(af_cols, "_aa")
  aa_cols <- aa_cols[aa_cols %in% names(out)]

  cbe_data_annot_id$df <- out %>%
    dplyr::mutate(
      in_yeast_population_snp = !is.na(AF_snp),
      in_yeast_population_aa  = !is.na(AF) & !in_yeast_population_snp,
      in_yeast_population     = !is.na(AF),
      AF_effective            = AF
    ) %>%
    dplyr::select(-dplyr::any_of(aa_cols))

  cbe_data_annot_id
}
