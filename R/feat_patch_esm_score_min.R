# Deprecated: superseded by load_esm(preset = "proteome_scan"). The proteome-wide
# masked-marginal aggregator already emits a correct per-variant `min_llr` that
# flows through join_esm() as `esm_score_min`, so this in-session patch is no
# longer needed. The body is kept behind `if (FALSE)` so that anything still
# sourcing this file gets a no-op rather than an error; remove the callers and
# then this file.
if (FALSE) {
local({
  cache_path <- ya_cache("esm2_nonsynonymous_scores_screen.qs")
  if (!file.exists(cache_path)) {
    message("[patch_esm_score_min] cache not found at ", cache_path, " — skipping")
    return(invisible(NULL))
  }
  esm <- qs2::qs_read(cache_path)
  if (!"per_position" %in% names(esm) || !"variant_id" %in% names(esm)) {
    message("[patch_esm_score_min] expected columns missing — skipping")
    return(invisible(NULL))
  }

  esm_min <- vapply(esm$per_position, function(p) {
    if (is.null(p) || !nrow(p)) NA_real_ else min(p$llr, na.rm = TRUE)
  }, numeric(1))
  patch_df <- data.frame(gUID = as.character(esm$variant_id),
                         esm_score_min_patched = esm_min,
                         stringsAsFactors = FALSE)

  apply_patch <- function(df, name) {
    if (is.null(df) || !"gUID" %in% names(df)) return(df)
    keyed <- patch_df$esm_score_min_patched[match(df$gUID, patch_df$gUID)]
    if ("esm_score_min" %in% names(df)) {
      n_was_na  <- sum(is.na(df$esm_score_min))
      df$esm_score_min <- keyed
      n_now_na <- sum(is.na(df$esm_score_min))
      message(sprintf("[patch_esm_score_min] %s: %d -> %d NA in esm_score_min (n=%d)",
                      name, n_was_na, n_now_na, nrow(df)))
    } else {
      df$esm_score_min <- keyed
    }
    df
  }

  if (exists("cbe_df", envir = .GlobalEnv)) {
    assign("cbe_df", apply_patch(get("cbe_df", envir = .GlobalEnv), "cbe_df"),
           envir = .GlobalEnv)
  }
  if (exists("cbe_full_export", envir = .GlobalEnv)) {
    cfe <- get("cbe_full_export", envir = .GlobalEnv)
    if (is.list(cfe) && !is.null(cfe$df)) {
      cfe$df <- apply_patch(cfe$df, "cbe_full_export$df")
      assign("cbe_full_export", cfe, envir = .GlobalEnv)
    }
  }
  invisible(NULL)
})
}  # end of the disabled body
