## annotation_synonymous_codon.R
##
## Annotate synonymous and coding variants with codon usage metrics (TAI/CAI).

#' Build per-codon TAI and CAI weight lookup tables using cubar's built-in yeast data.
#'
#' @return Named list with:
#'   \item{tai}{named numeric vector, codon → normalised TAI weight (0–1)}
#'   \item{cai}{named numeric vector, codon → CAI weight (0–1)}
build_yeast_codon_weights <- function() {
  ctab     <- cubar::get_codon_table(gcid = "1")
  trna_w   <- cubar::est_trna_weight(trna_level = cubar::yeast_trna_gcn,
                                     codon_table = ctab)
  tai_vec  <- setNames(trna_w$w, trna_w$codon)

  yeast_cf  <- cubar::count_codons(cubar::check_cds(cubar::yeast_cds))
  exp_dt    <- data.table::as.data.table(cubar::yeast_exp)
  heg_ids   <- intersect(
    head(exp_dt[order(-fpkm), gene_id], 500L),
    rownames(yeast_cf)
  )
  rscu_heg  <- cubar::est_rscu(yeast_cf[heg_ids, ], codon_table = ctab)
  cai_vec   <- setNames(rscu_heg$w_cai, rscu_heg$codon)

  list(tai = tai_vec, cai = cai_vec)
}

#' Load or compute synonymous codon usage deltas for a full table.
#'
#' @param full_table   CBE variant data container or data frame.
#' @param cache_path    Where to save the computed scores.
#' @param force_rebuild Ignore existing cache.
#' @return data.table with gUID and codon usage delta columns.
load_synonymous_codon_scores <- function(
  full_table,
  cache_path = ya_cache("synonymous_codon_scores.qs"),
  force_rebuild = FALSE
) {
  # Use the base cache as the source for the stale check
  base_cache_path <- ya_cache("annotation_base.qs")

  if (!force_rebuild && !is_cache_stale(cache_path, base_cache_path)) {
    message("Loading synonymous codon scores from cache: ", cache_path)
    return(qs2::qs_read(cache_path))
  }

  df <- get_full_export_df(full_table)
  message("Computing synonymous codon usage deltas for ", nrow(df), " variants...")

  # Filter to rows that actually have codons to score
  score_idx <- which(!is.na(df$REFCODON) & !is.na(df$VARCODON) &
                     nchar(df$REFCODON) > 0 & nchar(df$VARCODON) > 0)

  if (length(score_idx) == 0) {
    return(data.table::data.table(gUID = character(0)))
  }

  weights <- build_yeast_codon_weights()
  tai_vec <- weights$tai
  cai_vec <- weights$cai

  #' Split a sequence string into a vector of 3-nt codons.
  #' @param x Sequence string.
  #' @return Character vector of codons.
  split_codons <- function(x) {
    if (length(x) == 0L || is.na(x) || nchar(x) == 0L || nchar(x) %% 3 != 0L) {
      return(character())
    }
    starts <- seq.int(1L, nchar(x), by = 3L)
    substring(toupper(x), starts, starts + 2L)
  }

  #' Compute TAI/CAI weights for a pair of reference/alternate codon blocks.
  #' @param ref_seq Reference sequence.
  #' @param alt_seq Alternate sequence.
  #' @param lookup  Named numeric vector of weights.
  #' @return Numeric vector (ref, alt, delta, min_delta).
  score_codon_pair <- function(ref_seq, alt_seq, lookup) {
    ref_codons <- split_codons(ref_seq)
    alt_codons <- split_codons(alt_seq)
    if (length(ref_codons) == 0L || length(ref_codons) != length(alt_codons)) {
      return(c(ref = NA_real_, alt = NA_real_, delta = NA_real_, min_delta = NA_real_))
    }
    ref_vals <- unname(lookup[ref_codons])
    alt_vals <- unname(lookup[alt_codons])
    delta_vals <- alt_vals - ref_vals
    c(ref = sum(ref_vals, na.rm = TRUE),
      alt = sum(alt_vals, na.rm = TRUE),
      delta = sum(delta_vals, na.rm = TRUE),
      min_delta = min(delta_vals, na.rm = TRUE))
  }

  # Only compute for relevant rows
  sub_df <- df[score_idx, ]
  tai_scores <- t(vapply(seq_len(nrow(sub_df)),
                         function(i) score_codon_pair(sub_df$REFCODON[i], sub_df$VARCODON[i], tai_vec),
                         numeric(4)))
  cai_scores <- t(vapply(seq_len(nrow(sub_df)),
                         function(i) score_codon_pair(sub_df$REFCODON[i], sub_df$VARCODON[i], cai_vec),
                         numeric(4)))

  res <- data.table::data.table(
    gUID         = sub_df$gUID,
    tai_ref      = tai_scores[, "ref"],
    tai_alt      = tai_scores[, "alt"],
    delta_tai    = tai_scores[, "delta"],
    tai_min_delta = tai_scores[, "min_delta"],
    cai_ref      = cai_scores[, "ref"],
    cai_alt      = cai_scores[, "alt"],
    delta_cai    = cai_scores[, "delta"],
    cai_min_delta = cai_scores[, "min_delta"]
  )

  # ΔGC: change in GC content
  #' Compute the GC content of a sequence.
  #' @param seq_vec Vector of sequence strings.
  #' @return Numeric vector of GC percentages.
  gc_content <- function(seq_vec) {
    vapply(seq_vec, function(x) {
      codons <- split_codons(x)
      if (length(codons) == 0L) return(NA_real_)
      mean(nchar(gsub("[^GCgc]", "", codons)) / nchar(codons))
    }, numeric(1))
  }
  res$gc_ref   <- gc_content(sub_df$REFCODON)
  res$gc_alt   <- gc_content(sub_df$VARCODON)
  res$delta_gc <- res$gc_alt - res$gc_ref

  # Codon position and absolute position
  stopifnot("PROTEINLOC missing from variant table — was annotation_pc_tracker.R run?" =
              "PROTEINLOC" %in% names(sub_df))
  res$codon_position <- vapply(sub_df$PROTEINLOC, function(x) {
    if (length(x) == 0L) NA_real_ else mean(as.integer(x))
  }, numeric(1))

  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(res, cache_path)
  res
}

#' Join synonymous codon usage scores into a CBE data container.
#'
#' @param cbe_data_annot_id Container with $df
#' @param codon_scores      Table from load_synonymous_codon_scores()
#' @return Updated container
join_synonymous_codon_scores <- function(cbe_data_annot_id, codon_scores) {
  if (is.null(codon_scores)) return(cbe_data_annot_id)

  df <- cbe_data_annot_id$df
  cols <- setdiff(names(codon_scores), "gUID")

  cbe_data_annot_id$df <- df %>%
    dplyr::select(-dplyr::any_of(cols)) %>%
    dplyr::left_join(codon_scores, by = "gUID")

  cbe_data_annot_id
}
