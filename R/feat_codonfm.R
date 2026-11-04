#' Load CodonFM synonymous variant scores.
#'
#' Reads per-codon CodonFM masked mutation scores and aggregates them to one row
#' per unique variant position (`gUID`).
#'
#' Run \code{tools/codonfm/score_synonymous_variants.py} to regenerate scores.
#'
#' @param path Path to the CodonFM scores TSV
#' @return data.frame with columns: gUID, codonfm_delta_score, codonfm_min_score,
#'   codonfm_mean_score, codonfm_max_score, codonfm_n_scored_codons
load_codonfm <- function(
  path = "results/codonfm/codonfm_synonymous_scores.tsv"
) {
  if (!file.exists(path)) {
    message("CodonFM scores not found at: ", path)
    message("Run: python tools/codonfm/score_synonymous_variants.py")
    return(NULL)
  }
  scores <- readr::read_tsv(path, show_col_types = FALSE)
  scores |>
    dplyr::group_by(gUID) |>
    dplyr::summarise(
      codonfm_delta_score = sum(delta_score, na.rm = TRUE),
      codonfm_min_score = min(delta_score, na.rm = TRUE),
      codonfm_mean_score = mean(delta_score, na.rm = TRUE),
      codonfm_max_score = max(delta_score, na.rm = TRUE),
      codonfm_n_scored_codons = dplyr::n(),
      .groups = "drop"
    )
}
