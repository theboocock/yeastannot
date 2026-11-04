normalize_bloom_chr <- function(chr) {
  out <- as.character(chr)
  out <- sub("^chr", "", out)
  out[out %in% c("", "NA")] <- NA_character_
  out
}

build_bloom_allele_id <- function(chr, pos, ref, alt) {
  paste(normalize_bloom_chr(chr), pos, ref, alt, sep = ":")
}

parse_bloom_marker <- function(marker) {
  marker <- as.character(marker)
  marker[marker %in% c("", "NA")] <- NA_character_

  m <- stringr::str_match(marker, "^(chr[^_]+)_([0-9]+)_([^_]+)_(.+?)(?:_\\d+)?$")
  data.frame(
    bloom_marker = marker,
    bloom_chr = normalize_bloom_chr(m[, 2]),
    bloom_pos = as.integer(m[, 3]),
    bloom_ref = m[, 4],
    bloom_alt = m[, 5],
    stringsAsFactors = FALSE
  ) %>%
    dplyr::mutate(
      bloom_allele_id = dplyr::if_else(
        is.na(bloom_chr) | is.na(bloom_pos) | is.na(bloom_ref) | is.na(bloom_alt),
        NA_character_,
        build_bloom_allele_id(bloom_chr, bloom_pos, bloom_ref, bloom_alt)
      )
    )
}

split_bloom_marker_set <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == ""] <- NA_character_
  parts <- strsplit(x, " ", fixed = TRUE)
  tibble::tibble(
    source_value = rep(x, lengths(parts)),
    bloom_marker = unlist(parts, use.names = FALSE)
  ) %>%
    dplyr::filter(!is.na(bloom_marker), bloom_marker != "")
}

load_bloom <- function(
  qtl_path = "data/bloom/qtl_bloom.csv",
  causal_path = "data/bloom/bloom_causal_variant_mapping.csv"
) {
  qtl <- readr::read_csv(qtl_path, show_col_types = FALSE) %>%
    dplyr::rename(
      bloom_trait = trait,
      qtl_chr = chr,
      qtl_pos = pos,
      qtl_cross = cross,
      qtl_p_value = `p-value`,
      qtl_q_value = `q-value`,
      qtl_lod = LOD,
      qtl_peak_marker = relocalized_peak,
      qtl_ci_left = `1.5 LOD drop CI, left`,
      qtl_ci_right = `1.5 LOD drop CI, right`,
      qtl_variance_explained = `variance explained`,
      qtl_beta = Beta
    ) %>%
    dplyr::mutate(
      qtl_chr = normalize_bloom_chr(qtl_chr)
    )

  causal <- readr::read_csv(causal_path, show_col_types = FALSE) %>%
    dplyr::rename(
      bloom_chr = `chr...4`,
      bloom_start = start,
      bloom_end = end,
      bloom_width = width,
      bloom_strand = strand,
      bloom_orf = ORF,
      bloom_gene = NAME,
      bloom_trait = trait,
      bloom_effect = effect,
      bloom_local_fdr = localFDR,
      bloom_jointmax_ppc = jointmaxPPC,
      bloom_jointmax_marker = whichjointmaxPPC,
      bloom_cross = shared.parent,
      bloom_peak_lod = LOD,
      bloom_peak_marker = pmarker,
      bloom_ci_left = CI.l,
      bloom_ci_right = CI.r,
      bloom_beta = betas,
      bloom_variance_explained = vexp,
      bloom_max_ppc = maxPPC,
      bloom_max_marker = whichmaxPPC
    ) %>%
    dplyr::mutate(
      bloom_chr = normalize_bloom_chr(bloom_chr)
    )

  causal_markers <- causal %>%
    dplyr::select(
      bloom_trait,
      bloom_orf,
      bloom_gene,
      bloom_cross,
      bloom_effect,
      bloom_jointmax_ppc,
      bloom_jointmax_marker,
      bloom_max_ppc,
      bloom_max_marker
    ) %>%
    dplyr::mutate(row_id = dplyr::row_number()) %>%
    dplyr::select(row_id, dplyr::everything()) %>%
    tidyr::pivot_longer(
      cols = c(bloom_jointmax_marker, bloom_max_marker),
      names_to = "marker_type",
      values_to = "bloom_marker"
    ) %>%
    dplyr::filter(!is.na(bloom_marker), bloom_marker != "") %>%
    dplyr::bind_cols(
      parse_bloom_marker(dplyr::pull(., bloom_marker)) %>%
        dplyr::select(-bloom_marker)
    ) %>%
    dplyr::distinct()

  qtl_peaks <- qtl %>%
    dplyr::bind_cols(parse_bloom_marker(qtl$qtl_peak_marker)) %>%
    dplyr::select(-bloom_marker) %>%
    dplyr::rename(
      qtl_peak_chr = bloom_chr,
      qtl_peak_pos = bloom_pos,
      qtl_peak_ref = bloom_ref,
      qtl_peak_alt = bloom_alt,
      qtl_peak_allele_id = bloom_allele_id
    )

  causal_orf_summary <- causal %>%
    dplyr::filter(!is.na(bloom_orf), bloom_orf != "") %>%
    dplyr::group_by(bloom_orf) %>%
    dplyr::summarise(
      bloom_gene = dplyr::first(stats::na.omit(bloom_gene)),
      bloom_trait_n = dplyr::n_distinct(bloom_trait),
      bloom_causal_hit_n = dplyr::n(),
      bloom_traits = paste(sort(unique(bloom_trait)), collapse = "; "),
      bloom_effects = paste(sort(unique(stats::na.omit(bloom_effect))), collapse = "; "),
      bloom_max_jointmax_ppc = suppressWarnings(max(bloom_jointmax_ppc, na.rm = TRUE)),
      bloom_max_max_ppc = suppressWarnings(max(bloom_max_ppc, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      bloom_max_jointmax_ppc = dplyr::if_else(is.infinite(bloom_max_jointmax_ppc), NA_real_, bloom_max_jointmax_ppc),
      bloom_max_max_ppc = dplyr::if_else(is.infinite(bloom_max_max_ppc), NA_real_, bloom_max_max_ppc)
    )

  qtl_trait_summary <- qtl_peaks %>%
    dplyr::group_by(bloom_trait) %>%
    dplyr::summarise(
      bloom_qtl_n = dplyr::n(),
      bloom_qtl_chr_n = dplyr::n_distinct(qtl_chr),
      bloom_top_qtl_lod = max(qtl_lod, na.rm = TRUE),
      bloom_top_qtl_ve = max(qtl_variance_explained, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      bloom_top_qtl_lod = dplyr::if_else(is.infinite(bloom_top_qtl_lod), NA_real_, bloom_top_qtl_lod),
      bloom_top_qtl_ve = dplyr::if_else(is.infinite(bloom_top_qtl_ve), NA_real_, bloom_top_qtl_ve)
    )

  list(
    qtl = qtl_peaks,
    causal = causal,
    causal_markers = causal_markers,
    causal_orf_summary = causal_orf_summary,
    qtl_trait_summary = qtl_trait_summary
  )
}

join_bloom_causal_orf <- function(df, bloom) {
  bloom_orf_summary <- if (is.list(bloom)) bloom$causal_orf_summary else bloom
  if (is.null(bloom_orf_summary) || nrow(bloom_orf_summary) == 0L) return(df)

  dplyr::left_join(
    df,
    bloom_orf_summary,
    by = c("GENEID" = "bloom_orf")
  )
}

join_bloom_causal_alleles <- function(df, bloom) {
  causal_markers <- if (is.list(bloom)) bloom$causal_markers else bloom
  if (is.null(causal_markers) || nrow(causal_markers) == 0L) return(df)

  marker_summary <- causal_markers %>%
    dplyr::filter(!is.na(bloom_allele_id)) %>%
    dplyr::group_by(bloom_allele_id) %>%
    dplyr::summarise(
      bloom_causal_marker_n = dplyr::n(),
      bloom_causal_orf_n = dplyr::n_distinct(bloom_orf),
      bloom_causal_traits = paste(sort(unique(bloom_trait)), collapse = "; "),
      bloom_causal_orfs = paste(sort(unique(bloom_orf)), collapse = "; "),
      .groups = "drop"
    )

  dplyr::left_join(
    df,
    marker_summary,
    by = c("allele_id" = "bloom_allele_id")
  )
}
