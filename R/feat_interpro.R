## load_interpro.R
##
## Load UniProt-derived domain annotations for the yeast proteome and
## flatten feature text into one row per interval.

.clean_uniprot_id_vec <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x %in% ""] <- NA_character_
  x <- stringr::str_replace_all(x, ";+$", "")
  x
}

.split_uniprot_id_vec <- function(x) {
  x <- .clean_uniprot_id_vec(x)
  lapply(x, function(val) {
    if (is.na(val)) return(character(0))
    parts <- unlist(strsplit(val, ";", fixed = TRUE), use.names = FALSE)
    unique(parts[parts != ""])
  })
}

.parse_uniprot_feature_column <- function(df, col, feature_type) {
  vals <- as.character(df[[col]])
  vals[is.na(vals)] <- ""
  mats <- stringr::str_match_all(
    vals,
    paste0(feature_type, ' ([0-9]+)\\.\\.([0-9]+)(?:; /note="([^"]*)")?(?:; /evidence="([^"]*)")?')
  )

  rows <- lapply(seq_along(mats), function(i) {
    m <- mats[[i]]
    if (nrow(m) == 0) return(NULL)
    data.table::data.table(
      uniprot      = df$uniprot[[i]],
      entry_name   = df$entry_name[[i]],
      protein_name = df$protein_name[[i]],
      gene_primary = df$gene_primary[[i]],
      gene_orf     = df$gene_orf[[i]],
      orf          = df$orf[[i]],
      protein_len  = df$protein_len[[i]],
      feature_type = tolower(feature_type),
      feature_start = as.integer(m[, 2]),
      feature_end   = as.integer(m[, 3]),
      feature_note  = m[, 4],
      feature_evidence = m[, 5],
      interpro_ids  = df$interpro_ids[[i]],
      pfam_ids      = df$pfam_ids[[i]]
    )
  })

  data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

#' Load yeast UniProt / InterPro domain annotations.
#'
#' Reads a TSV downloaded from the UniProt stream endpoint and returns one row
#' per annotated protein interval (`DOMAIN`, `REGION`, `REPEAT`).
#'
#' @param path Path to the downloaded UniProt TSV
#' @return data.table with one row per feature interval
load_interpro <- function(path = "data/interpro/yeast_uniprot_domains.tsv") {
  message("Loading UniProt / InterPro domain annotations: ", path)
  raw <- data.table::fread(path, sep = "\t", quote = "", fill = TRUE)

  data.table::setnames(
    raw,
    old = c(
      "Entry", "Entry Name", "Protein names", "Gene Names (primary)",
      "Gene Names (ORF)", "Length", "Domain [FT]", "Region", "Repeat",
      "InterPro", "Pfam"
    ),
    new = c(
      "uniprot", "entry_name", "protein_name", "gene_primary",
      "gene_orf", "protein_len", "domain_ft", "region_ft", "repeat_ft",
      "interpro_raw", "pfam_raw"
    ),
    skip_absent = TRUE
  )

  raw[, interpro_ids := .split_uniprot_id_vec(interpro_raw)]
  raw[, pfam_ids := .split_uniprot_id_vec(pfam_raw)]

  if (exists("load_mutfunc_orf_to_uniprot", mode = "function")) {
    orf_map <- data.table::as.data.table(load_mutfunc_orf_to_uniprot())
    raw <- merge(raw, orf_map, by.x = "uniprot", by.y = "uniprot", all.x = TRUE)
  } else {
    raw[, orf := NA_character_]
  }

  features <- data.table::rbindlist(
    list(
      .parse_uniprot_feature_column(raw, "domain_ft", "DOMAIN"),
      .parse_uniprot_feature_column(raw, "region_ft", "REGION"),
      .parse_uniprot_feature_column(raw, "repeat_ft", "REPEAT")
    ),
    use.names = TRUE,
    fill = TRUE
  )

  if (nrow(features) == 0) {
    return(data.table::data.table(
      uniprot = character(),
      entry_name = character(),
      protein_name = character(),
      gene_primary = character(),
      gene_orf = character(),
      orf = character(),
      protein_len = integer(),
      feature_type = character(),
      feature_start = integer(),
      feature_end = integer(),
      feature_note = character(),
      feature_evidence = character(),
      is_domain = logical(),
      is_repeat = logical(),
      is_region = logical(),
      is_disordered_region = logical(),
      is_low_complexity_region = logical(),
      domain_class = character(),
      interpro_ids = list(),
      pfam_ids = list()
    ))
  }

  features[, orf := data.table::fifelse(orf %in% "", NA_character_, orf)]
  features[, gene_orf := data.table::fifelse(gene_orf %in% "", NA_character_, gene_orf)]
  features[, gene_primary := data.table::fifelse(gene_primary %in% "", NA_character_, gene_primary)]
  features[, feature_note := data.table::fifelse(feature_note %in% "", NA_character_, feature_note)]
  features[, feature_evidence := data.table::fifelse(feature_evidence %in% "", NA_character_, feature_evidence)]
  features[, is_domain := feature_type %in% "domain"]
  features[, is_repeat := feature_type %in% "repeat"]
  features[, is_region := feature_type %in% "region"]
  features[, note_lower := stringr::str_to_lower(data.table::fifelse(is.na(feature_note), "", feature_note))]
  features[, is_disordered_region := is_region & stringr::str_detect(note_lower, "disorder")]
  features[, is_low_complexity_region := is_region & stringr::str_detect(note_lower, "low complexity")]
  features[, domain_class := data.table::fifelse(
    is_domain, "domain",
    data.table::fifelse(
      is_repeat, "repeat",
      data.table::fifelse(
        is_disordered_region, "disordered_region",
        data.table::fifelse(
          is_low_complexity_region, "low_complexity_region",
          data.table::fifelse(is_region, "region", "other")
        )
      )
    )
  )]
  features[, note_lower := NULL]
  data.table::setorder(features, orf, gene_orf, gene_primary, uniprot, feature_start, feature_end)
  features
}

#' Backward-compatible alias for a common misspelling.
#'
#' @param path Path to the downloaded UniProt TSV
#' @return data.table with one row per feature interval
load_intepro <- function(path = "data/interpro/yeast_uniprot_domains.tsv") {
  load_interpro(path = path)
}

#' Join InterPro / Pfam features into cbe_data_annot_id.
#'
#' Keeps all overlapping feature hits in `interpro_long` and adds compact summary
#' columns to `$df` for quick filtering.
#'
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param interpro Output of load_interpro()
#' @return cbe_data_annot_id with $interpro_long and summary columns in $df
join_interpro <- function(cbe_data_annot_id, interpro) {
  if (is.null(interpro) || nrow(interpro) == 0L) return(cbe_data_annot_id)

  df <- data.table::as.data.table(cbe_data_annot_id$df)

  # Nonsynonymous / stop: use POSAA.delta (changed AA positions)
  nonsyn_flat <- df[
    !is.na(GENEID) & lengths(POSAA.delta) > 0,
    .(
      gUID    = rep(gUID, lengths(POSAA.delta)),
      GENEID  = rep(GENEID, lengths(POSAA.delta)),
      aa_pos  = as.integer(unlist(POSAA.delta))
    )
  ]

  # Synonymous: POSAA.delta is empty but PROTEINLOC holds the codon position
  syn_flat <- if ("PROTEINLOC" %in% names(df)) {
    df[
      !is.na(GENEID) & CONSEQUENCE == "synonymous" & lengths(PROTEINLOC) > 0,
      .(
        gUID    = gUID,
        GENEID  = GENEID,
        aa_pos  = as.integer(vapply(PROTEINLOC, function(x) x[[1L]], integer(1)))
      )
    ]
  } else {
    data.table::data.table(gUID = character(), GENEID = character(), aa_pos = integer())
  }

  pos_flat <- data.table::rbindlist(list(nonsyn_flat, syn_flat), use.names = TRUE)

  if (nrow(pos_flat) == 0L) {
    cbe_data_annot_id$df <- df
    return(cbe_data_annot_id)
  }
  interpro_dt <- data.table::as.data.table(interpro)
  interpro_dt <- interpro_dt[!is.na(orf) & !is.na(feature_start) & !is.na(feature_end)]
  if (nrow(interpro_dt) == 0L) {
    cbe_data_annot_id$df <- df
    return(cbe_data_annot_id)
  }

  interpro_long <- merge(
    pos_flat,
    interpro_dt,
    by.x = "GENEID",
    by.y = "orf",
    all.x = FALSE,
    allow.cartesian = TRUE
  )
  interpro_long <- interpro_long[aa_pos >= feature_start & aa_pos <= feature_end]
  if (nrow(interpro_long) == 0L) {
    df[, has_domain_hit := FALSE]
    df[, domain_hit_n := 0L]
    df[, has_strict_domain_hit := FALSE]
    df[, strict_domain_hit_n := 0L]
    cbe_data_annot_id$df <- df
    return(cbe_data_annot_id)
  }

  data.table::setkeyv(interpro_long, "gUID")
  cbe_data_annot_id$interpro_long <- interpro_long

  collapse_unique_chr <- function(x, sep = ";") {
    x <- unique(as.character(x))
    x <- x[!is.na(x) & x != ""]
    if (length(x) == 0L) NA_character_ else paste(x, collapse = sep)
  }
  collapse_unique_ids <- function(lst, sep = ";") {
    vals <- unique(unlist(lst, use.names = FALSE))
    vals <- vals[!is.na(vals) & vals != ""]
    if (length(vals) == 0L) NA_character_ else paste(vals, collapse = sep)
  }

  interpro_sum <- interpro_long[, .(
    has_domain_hit        = TRUE,
    domain_hit_n          = .N,
    has_strict_domain_hit = any(domain_class %in% c("domain", "repeat")),
    strict_domain_hit_n   = sum(domain_class %in% c("domain", "repeat")),
    domain_classes        = collapse_unique_chr(domain_class),
    domain_notes          = collapse_unique_chr(feature_note),
    domain_evidence       = collapse_unique_chr(feature_evidence),
    interpro_ids          = collapse_unique_ids(interpro_ids),
    pfam_ids              = collapse_unique_ids(pfam_ids)
  ), by = gUID]

  df <- merge(df, interpro_sum, by = "gUID", all.x = TRUE)
  df[is.na(has_domain_hit), has_domain_hit := FALSE]
  df[is.na(domain_hit_n), domain_hit_n := 0L]
  df[is.na(has_strict_domain_hit), has_strict_domain_hit := FALSE]
  df[is.na(strict_domain_hit_n), strict_domain_hit_n := 0L]

  cbe_data_annot_id$df <- df
  cbe_data_annot_id
}
