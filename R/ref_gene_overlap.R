#' Compute per-gene gene-extent overlap with Verified ORFs.
#'
#' Strand-agnostic gene-range intersection. Built so downstream analyses can
#' flag Dubious-essential / Uncharacterized-essential calls that are really
#' deletion-collection artifacts (Dubious deletion cassette removes an
#' overlapping Verified essential gene in another reading frame).
#'
#' The upstream `overlappingORFs` column in CBE_variant_statistic.csv is a
#' per-base coincident-CDS flag (very sparse, ~5k/340k variants TRUE) and
#' doesn't capture this — see logs / memory for context.
#'
#' @param gff_yeast GRanges from `rtracklayer::import.gff3()` on the SGD GFF.
#'                  Must have `type` and `orf_classification` mcols and an
#'                  `ID` field to use as GENEID.
#' @return data.frame with columns:
#'   - `GENEID`                  : gene id from GFF
#'   - `verified_overlap_genes`  : semicolon-joined GENEIDs of Verified ORFs
#'                                  whose gene-extent overlaps this gene
#'                                  (strand-agnostic, self excluded). "" if none.
#'   - `n_verified_overlap`      : count of overlapping Verified ORFs.
compute_gene_overlap_meta <- function(gff_yeast) {
  gene_rows <- gff_yeast[gff_yeast$type == "gene"]
  gene_rows$gene_id <- gene_rows$ID
  gene_rows <- gene_rows[!is.na(gene_rows$gene_id) &
                          !is.na(gene_rows$orf_classification)]

  verified <- gene_rows[gene_rows$orf_classification == "Verified"]
  all_g    <- gene_rows

  hits <- GenomicRanges::findOverlaps(all_g, verified, ignore.strand = TRUE)
  ov <- data.frame(
    GENEID          = all_g$gene_id[S4Vectors::queryHits(hits)],
    overlap_GENEID  = verified$gene_id[S4Vectors::subjectHits(hits)],
    stringsAsFactors = FALSE
  )
  ov <- ov[ov$GENEID != ov$overlap_GENEID, , drop = FALSE]

  agg <- dplyr::group_by(ov, GENEID) %>%
    dplyr::summarise(
      verified_overlap_genes = paste(sort(unique(overlap_GENEID)), collapse = ";"),
      n_verified_overlap     = dplyr::n_distinct(overlap_GENEID),
      .groups = "drop"
    )

  # Genes with no Verified overlap: include as "", count 0.
  all_geneids <- unique(all_g$gene_id)
  miss <- setdiff(all_geneids, agg$GENEID)
  if (length(miss)) {
    agg <- dplyr::bind_rows(
      agg,
      data.frame(GENEID = miss,
                 verified_overlap_genes = "",
                 n_verified_overlap     = 0L,
                 stringsAsFactors = FALSE)
    )
  }
  as.data.frame(agg)
}

#' Attach `verified_overlap_genes` / `n_verified_overlap` /
#' `any_overlap_is_essential` to a per-variant data.frame.
#'
#' Call from inside `apply_shared_annotation_joins_df` after the `essential`
#' join is in place (we need the per-gene essential lookup to compute
#' `any_overlap_is_essential`).
#'
#' @param df             per-variant data.frame with `model_gene_id` and
#'                       `essential` columns.
#' @param gene_overlap   output of `compute_gene_overlap_meta()`.
join_gene_overlap_meta <- function(df, gene_overlap) {
  essential_genes <- df %>%
    dplyr::filter(!is.na(model_gene_id), !is.na(essential), essential) %>%
    dplyr::distinct(model_gene_id) %>%
    dplyr::pull(model_gene_id)

  df <- df %>%
    dplyr::select(-dplyr::any_of(c("verified_overlap_genes",
                                     "n_verified_overlap",
                                     "any_overlap_is_essential"))) %>%
    dplyr::left_join(gene_overlap, by = c("model_gene_id" = "GENEID")) %>%
    dplyr::mutate(
      verified_overlap_genes = dplyr::coalesce(verified_overlap_genes, ""),
      n_verified_overlap     = dplyr::coalesce(n_verified_overlap, 0L),
      any_overlap_is_essential = vapply(
        strsplit(verified_overlap_genes, ";", fixed = TRUE),
        function(x) any(x %in% essential_genes),
        logical(1)
      )
    )
  df
}
