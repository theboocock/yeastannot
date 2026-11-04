## load_biogrid.R
## Loads a BioGRID yeast tab3 TSV and aggregates per-gene PPI metrics.
##
## Source TSV: produced by the curl/unzip step in tools/biogrid/01_download.sh
## (or just curl ...BIOGRID-ORGANISM-LATEST.tab3.zip then unzip the yeast file).
##
## For each yeast ORF the loader returns:
##   ppi_degree_physical   number of distinct physical-interaction partners
##   ppi_degree_genetic    number of distinct genetic-interaction partners
##   ppi_degree_total      union of partners across both
##   ppi_n_evidences       count of all interaction records (proxy for hubness)
##   ppi_in_complex        TRUE if any "Affinity Capture-MS" or "Co-fractionation"
##                         partner exists (cheap proxy for "in some complex")

#' Load BioGRID yeast tab3 file and return per-ORF interaction summary.
#'
#' @param path Path to the BIOGRID-ORGANISM-Saccharomyces_cerevisiae_S288c
#'   tab3 TSV (already unzipped).
#' @return data.table keyed on `orf` with PPI summary columns.
load_biogrid <- function(path = "data/biogrid/biogrid_yeast.tab3.tsv") {
  if (!file.exists(path)) {
    message("BioGRID file not found: ", path)
    return(NULL)
  }
  message("Loading BioGRID interactions: ", path)
  raw <- data.table::fread(path, sep = "\t", quote = "", fill = TRUE,
                           na.strings = c("-", "", "NA"))

  # tab3 column names start with a leading "#" on the first column; normalize
  data.table::setnames(raw,
    old = c("Systematic Name Interactor A", "Systematic Name Interactor B",
            "Experimental System", "Experimental System Type"),
    new = c("orf_a", "orf_b", "experiment", "interaction_type"),
    skip_absent = TRUE)

  # Drop self-interactions and rows missing either ORF
  raw <- raw[!is.na(orf_a) & !is.na(orf_b) & orf_a != orf_b]
  if (nrow(raw) == 0L) {
    message("BioGRID file parsed but no interactions remain after filtering.")
    return(NULL)
  }

  # "in_complex_evidence" = experiments that imply complex membership
  COMPLEX_EVIDENCE <- c(
    "Affinity Capture-MS", "Affinity Capture-Western",
    "Affinity Capture-Luminescence", "Affinity Capture-RNA",
    "Co-fractionation", "Co-purification", "Reconstituted Complex",
    "Two-hybrid"  # weaker but still complex-suggesting
  )
  raw[, complex_evidence := experiment %in% COMPLEX_EVIDENCE]

  # Symmetrize: every interaction contributes to both partners
  edges_a <- raw[, .(orf = orf_a, partner = orf_b,
                     interaction_type, complex_evidence)]
  edges_b <- raw[, .(orf = orf_b, partner = orf_a,
                     interaction_type, complex_evidence)]
  edges <- data.table::rbindlist(list(edges_a, edges_b))

  # Per-ORF aggregations: distinct partners by interaction type
  phys <- edges[interaction_type == "physical",
                .(ppi_degree_physical = data.table::uniqueN(partner)),
                by = orf]
  gen  <- edges[interaction_type == "genetic",
                .(ppi_degree_genetic = data.table::uniqueN(partner)),
                by = orf]
  tot  <- edges[, .(ppi_degree_total = data.table::uniqueN(partner)),
                by = orf]
  ev   <- edges[, .(ppi_n_evidences = .N), by = orf]
  cplx <- edges[complex_evidence == TRUE,
                .(ppi_in_complex = TRUE,
                  ppi_n_complex_partners = data.table::uniqueN(partner)),
                by = orf]

  # Merge all summaries; default missing to 0 / FALSE
  summary <- Reduce(function(x, y) merge(x, y, by = "orf", all = TRUE),
                    list(phys, gen, tot, ev, cplx))
  summary[is.na(ppi_degree_physical),     ppi_degree_physical := 0L]
  summary[is.na(ppi_degree_genetic),      ppi_degree_genetic  := 0L]
  summary[is.na(ppi_degree_total),        ppi_degree_total    := 0L]
  summary[is.na(ppi_n_evidences),         ppi_n_evidences     := 0L]
  summary[is.na(ppi_in_complex),          ppi_in_complex      := FALSE]
  summary[is.na(ppi_n_complex_partners),  ppi_n_complex_partners := 0L]

  message(sprintf("  parsed %d interactions across %d genes (max degree=%d)",
                  nrow(raw), nrow(summary), max(summary$ppi_degree_total)))
  summary
}

#' Join BioGRID per-gene metrics onto a variant-level table that has
#' `model_gene_id` (or any other ORF column).
#'
#' @param df Variant-level data.table or tibble with an ORF column.
#' @param biogrid Output of `load_biogrid()`.
#' @param by_col Name of the ORF column on `df` (default `model_gene_id`).
#' @return `df` with PPI columns appended; missing genes get 0/FALSE.
join_biogrid <- function(df, biogrid, by_col = "model_gene_id") {
  if (is.null(biogrid)) return(df)
  by_arg <- setNames("orf", by_col)
  out <- df %>% dplyr::left_join(as.data.frame(biogrid), by = by_arg)
  # Fill defaults for genes absent from BioGRID
  ppi_cols <- c("ppi_degree_physical", "ppi_degree_genetic",
                "ppi_degree_total", "ppi_n_evidences",
                "ppi_n_complex_partners")
  for (col in ppi_cols) if (col %in% names(out))
    out[[col]] <- ifelse(is.na(out[[col]]), 0L, out[[col]])
  if ("ppi_in_complex" %in% names(out))
    out$ppi_in_complex <- ifelse(is.na(out$ppi_in_complex), FALSE,
                                 out$ppi_in_complex)
  out
}
