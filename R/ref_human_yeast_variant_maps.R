## load_human_yeast_variant_maps.R
##
## Loaders for human-yeast conserved variant maps:
##   - obtain_yeast_variant_maps()      — load conserved yeast-human sites (internal)
##   - load_human_yeast_variant_map()   — load human-yeast variant map (internal)
##   - load_human_yeast_variant_maps()  — two-pass cached loader for both sources


obtain_yeast_variant_maps <- function() {
  conserved_yeast_sites <- readRDS("data/variant_annotations/yeast_human_conserved_sites_11232026.RDS")
  conserved_yeast_sites_match <- conserved_yeast_sites %>%
    dplyr::mutate(yeast_edit_site = paste(yeast_id, yeast_pos, yeast_aa, sep = ":")) %>%
    dplyr::filter(yeast_aa == human_aa)
  conserved_yeast_sites_match %>%
    dplyr::group_by(yeast_edit_site) %>%
    dplyr::summarise(human_id = list(human_id), n = dplyr::n())
}

load_human_yeast_variant_map <- function() {
  x <- readRDS("data/variant_annotations/human_yeast_variant_map_1182026.RDS")
  x$full_human_variant_list <- x$full_human_variant_list %>%
    dplyr::filter(ac_floor >= 1) %>%
    dplyr::mutate(yeast_edit_str_w_alt = paste(yeast_edit_str, aaalt, sep = ":"))
  x
}

#' Load human-yeast variant maps with two-pass cache strategy.
#'
#' On first run loads raw RDS files and returns the full objects.
#' On subsequent runs returns the pre-screened cache written by
#' save_human_yeast_variant_maps_screen().
#'
#' @param screen_cache Path to the screened qs2 cache file
#' @return Named list: $human_variant_list (from load_human_yeast_variant_map),
#'         $conserved_sites (from obtain_yeast_variant_maps)
load_human_yeast_variant_maps <- function(screen_cache = ya_cache("human_yeast_variant_maps_screen.qs"),
                                          full_table = NULL) {
  source_path <- "data/variant_annotations/human_yeast_variant_map_1182026.RDS"
  if (!is_cache_stale(screen_cache, source_path)) {
    message("Loading pre-screened human-yeast variant maps from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
    return(res)
  }
  raw <- list(
    human_variant_list = load_human_yeast_variant_map()$full_human_variant_list,
    conserved_sites    = obtain_yeast_variant_maps()
  )
  if (!is.null(full_table)) {
    raw <- screen_human_yeast_variant_maps(
      raw,
      get_full_variant_lookup(full_table, "prot_df_allele"),
      get_full_variant_lookup(full_table, "prot_df_no_allele")
    )
    save_human_yeast_variant_maps_screen(raw, screen_cache)
  }
  attr(raw, "was_cached") <- FALSE
  raw
}
