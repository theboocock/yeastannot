#' Load SGD ORF classification status.
#'
#' Reads the local SGD features table and returns one row per ORF with the
#' high-level SGD classification used for flags such as dubious and
#' uncharacterized / putative ORFs, plus essential-gene status from the
#' packaged essential ORF list.
#'
#' @param path Path to the local SGD feature table.
#' @param essential_path Path to the essential ORF list.
#' @return data.frame with columns: GENEID, orf_classification,
#'   uncharacterized_orf, essential
#' @export
load_sgd_orf_status <- function(
  path = ya_extdata("SGD_features.tab"),
  essential_path = ya_extdata("Essential_ORFs.txt")
) {
  raw <- utils::read.delim(
    path,
    header = FALSE,
    sep = "\t",
    quote = "",
    fill = TRUE,
    comment.char = "",
    stringsAsFactors = FALSE
  )

  colnames(raw)[c(2, 3, 4)] <- c("feature_type", "orf_classification", "GENEID")

  essential_orfs <- utils::read.delim(
    essential_path,
    header = TRUE,
    sep = "\t",
    quote = "",
    fill = TRUE,
    comment.char = "",
    stringsAsFactors = FALSE,
    check.names = FALSE
  ) |>
    dplyr::filter(ORF_name != "=========", !is.na(ORF_name), ORF_name != "") |>
    dplyr::transmute(GENEID = as.character(trimws(ORF_name)), essential = TRUE) |>
    dplyr::distinct(GENEID, .keep_all = TRUE)

  raw |>
    dplyr::filter(feature_type %in% "ORF", !is.na(GENEID), GENEID != "") |>
    dplyr::transmute(
      GENEID = as.character(GENEID),
      orf_classification = dplyr::na_if(as.character(orf_classification), ""),
      uncharacterized_orf = orf_classification %in% "Uncharacterized"
    ) |>
    dplyr::distinct(GENEID, .keep_all = TRUE) |>
    dplyr::left_join(essential_orfs, by = "GENEID") |>
    dplyr::mutate(
      # SGD's Essential_ORFs.txt is the deletion-collection essential list.
      # Some Dubious ORFs appear there because they antisense-overlap a
      # verified essential gene — knocking out the dubious ORF disrupts the
      # overlapping essential gene's cassette. That's a database artifact,
      # not real biology, so never flag a Dubious ORF as essential.
      essential = dplyr::coalesce(essential, FALSE) &
                  !(orf_classification %in% "Dubious")
    )
}
