load_gal_gene_expr <- function(
  dir = "data/gene_expr/gal",
  pseudocount = 1,
  keep_replicates = FALSE
) {
  files <- c(
    rep1 = file.path(dir, "GSM3814232_MA-1_FPKM.txt.gz"),
    rep2 = file.path(dir, "GSM3814233_MA-2_FPKM.txt.gz"),
    rep3 = file.path(dir, "GSM3814234_MA-3_FPKM.txt.gz")
  )

  missing_files <- files[!file.exists(files)]
  if (length(missing_files) > 0) {
    stop(
      "Missing 2% galactose expression files: ",
      paste(missing_files, collapse = ", "),
      call. = FALSE
    )
  }

  read_gal_fpkm <- function(path, col_name) {
    df <- readr::read_tsv(path, show_col_types = FALSE)
    if (ncol(df) != 2) {
      stop("Expected 2 columns in ", path, "; found ", ncol(df), call. = FALSE)
    }

    names(df) <- c("gene_id", col_name)
    df
  }

  gal_expr <- read_gal_fpkm(files[["rep1"]], "gal_2pct_rep1_fpkm") |>
    dplyr::inner_join(read_gal_fpkm(files[["rep2"]], "gal_2pct_rep2_fpkm"), by = "gene_id") |>
    dplyr::inner_join(read_gal_fpkm(files[["rep3"]], "gal_2pct_rep3_fpkm"), by = "gene_id")

  rep_cols <- c("gal_2pct_rep1_fpkm", "gal_2pct_rep2_fpkm", "gal_2pct_rep3_fpkm")
  rep_mat <- as.matrix(gal_expr[, rep_cols, drop = FALSE])

  gal_expr$gal_2pct_mean_fpkm <- rowMeans(rep_mat, na.rm = TRUE)
  gal_expr$gal_2pct_log2_mean_fpkm <- rowMeans(log2(rep_mat + pseudocount), na.rm = TRUE)

  if (!keep_replicates) {
    gal_expr <- gal_expr[, c("gene_id", "gal_2pct_mean_fpkm", "gal_2pct_log2_mean_fpkm")]
  }

  gal_expr
}
