#' Load collapsed signed TF features for non-coding variants.
load_noncoding_tf_signed <- function(
  path = "results/noncoding_tf/tf_signed_summary.tsv",
  required = FALSE
) {
  if (!file.exists(path)) {
    if (!required) {
      return(NULL)
    }
    stop("Signed non-coding TF features not found at: ", path)
  }

  readr::read_tsv(path, show_col_types = FALSE)
}
