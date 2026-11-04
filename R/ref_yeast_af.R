load_yeast_af <- function(path = "data/yeast_population/af.txt",
                          screen_cache = ya_cache("yeast_af_screen.qs"),
                          full_table = NULL) {
  res <- NULL
  if (!is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered yeast_af from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    if (!"MAF" %in% names(res) && "AF" %in% names(res)) {
      res$MAF <- pmin(res$AF, 1 - res$AF)
    }
    attr(res, "was_cached") <- TRUE
  }

  if (is.null(res)) {
    af <- data.table::fread(path)
    af$allele_id <- paste(af$CHROM, af$POS, af$REF, af$ALT, sep = ":")
    af$allele_id <- paste("chr", af$allele_id, sep = "")
    af$MAF <- pmin(af$AF, 1 - af$AF)
    res <- af
    attr(res, "was_cached") <- FALSE
  }

  if (!is.null(res) && !attr(res, "was_cached")) {
    if (!is.null(full_table)) {
      snp_df <- get_full_variant_lookup(full_table, "snp_df")
      res <- screen_yeast_af(res, snp_df)
    }
    save_yeast_af_screen(res, screen_cache)
  }

  res
}

screen_yeast_af <- function(allele_frequencies, snp_df) {
  allele_frequencies[allele_frequencies$allele_id %in% names(snp_df), ]
}

save_yeast_af_screen <- function(allele_frequencies,
                                 screen_cache = ya_cache("yeast_af_screen.qs")) {
  dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(allele_frequencies, screen_cache)
  message("yeast_af_screen saved to: ", screen_cache)
}
