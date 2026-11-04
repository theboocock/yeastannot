#' Load local synonymous RNAfold scores.
#'
#' Reads pre-computed local RNA folding scores and returns one row per unique
#' variant position (`gUID`), keeping the mean delta and absolute delta.
#'
#' Run \code{tools/rnafold_mrna/02_score_local_mfe.py} to regenerate scores.
#'
#' @param path Path to the RNAfold scores TSV
#' @return data.frame with columns: gUID, rnafold_delta_mfe, rnafold_abs_delta_mfe
load_rnafold_mrna <- function(
  path = "results/rnafold_mrna/rnafold_synonymous_scores.tsv"
) {
  if (!file.exists(path)) {
    message("RNAfold scores not found at: ", path)
    message("Run: python tools/rnafold_mrna/02_score_local_mfe.py")
    return(NULL)
  }
  scores <- readr::read_tsv(path, show_col_types = FALSE)
  scores |>
    dplyr::group_by(gUID) |>
    dplyr::summarise(
      rnafold_delta_mfe = mean(delta_mfe, na.rm = TRUE),
      rnafold_abs_delta_mfe = mean(abs_delta_mfe, na.rm = TRUE),
      .groups = "drop"
    )
}
