#' Load Costanzo et al. 2021 single-mutant fitness scores.
#'
#' Returns a data frame with one row per gene containing:
#'   - \code{costanzo_ypd_fitness}  : mean fitness in the reference (YPD) condition
#'   - \code{costanzo_gal_fitness}  : fitness in galactose (2%)
#'   - \code{costanzo_is_ts_allele} : TRUE for essential genes measured via TS allele
#'
#' Nonessential genes are measured as homozygous deletions; essential genes as
#' temperature-sensitive alleles at semi-permissive temperature — scores are not
#' directly comparable across these two groups.
#'
#' @param path Path to the Costanzo 2021 Data File 1 xlsx
#' @return data.frame with columns: GENEID, costanzo_ypd_fitness,
#'   costanzo_gal_fitness, costanzo_is_ts_allele
load_costanzo <- function(
  path = "data/constanza_2021_gx/Costanzo_et_al_Data_File_1_Conditions_Strains_Fitness.xlsx"
) {
  safe_min <- function(x) {
    if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
  }

  ref <- readxl::read_xlsx(path, sheet = "Mutant Fitness_Reference", skip = 1,
                            col_names = FALSE)
  cond <- readxl::read_xlsx(path, sheet = "Mutant Fitness_Conditions", skip = 1,
                             col_names = FALSE)

  col_header <- as.character(
    readxl::read_xlsx(path, sheet = "Mutant Fitness_Conditions",
                      col_names = FALSE, n_max = 1)[1, ]
  )

  names(ref)  <- c("GENEID", "gene_name", "allele", "strain_id", "on_array",
                    "ypd_rep1", "ypd_rep2")
  names(cond) <- col_header

  per_gene <- data.frame(
    GENEID                  = as.character(ref$GENEID),
    costanzo_ypd_fitness    = rowMeans(cbind(as.numeric(ref$ypd_rep1),
                                             as.numeric(ref$ypd_rep2)), na.rm = TRUE),
    costanzo_gal_fitness    = as.numeric(cond$Galactose),
    costanzo_is_ts_allele   = !is.na(ref$allele),
    stringsAsFactors = FALSE
  ) |>
    dplyr::group_by(GENEID) |>
    dplyr::summarise(
      costanzo_ypd_fitness  = safe_min(costanzo_ypd_fitness),
      costanzo_gal_fitness  = safe_min(costanzo_gal_fitness),
      costanzo_is_ts_allele = any(costanzo_is_ts_allele),
      .groups = "drop"
    )

  # Impute: TS-allele genes (essential, measured at semi-permissive temp) and
  # genes missing from the dataset both get the global min observed fitness as
  # a "this gene's deletion is severely fitness-deficient" prior. This used to
  # live in each modeling script's prep(); now centralized so cbe_df has
  # ready-to-use Costanzo features without per-script imputation.
  ypd_min <- min(per_gene$costanzo_ypd_fitness[!per_gene$costanzo_is_ts_allele],
                 na.rm = TRUE)
  gal_min <- min(per_gene$costanzo_gal_fitness[!per_gene$costanzo_is_ts_allele],
                 na.rm = TRUE)
  per_gene |>
    dplyr::mutate(
      costanzo_ypd_fitness = ifelse(
        is.na(costanzo_ypd_fitness) | costanzo_is_ts_allele,
        ypd_min, costanzo_ypd_fitness),
      costanzo_gal_fitness = ifelse(
        is.na(costanzo_gal_fitness) | costanzo_is_ts_allele,
        gal_min, costanzo_gal_fitness),
      costanzo_is_ts_allele = ifelse(is.na(costanzo_is_ts_allele),
                                     TRUE, costanzo_is_ts_allele)
    )
}
