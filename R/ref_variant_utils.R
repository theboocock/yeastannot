## annotation_variant_utils.R
##
## Utility functions for variant annotation:
##   - obtain_variant_ids_for_matching() — build vcf/protein ID columns + lookup tables
##   - screen_human_yeast_variant_maps() — filter to CBE-relevant variants
##   - save_human_yeast_variant_maps_screen() — write screened cache
##   - join_human_yeast_variant_maps()   — attach map columns to cbe_data_annot_id
##   - split_new_aa_columns()            — parse yeast_edit_str into aapos/aaref/aaalt
##   - append_new_aa_columns()           — join amino-acid columns from aaT
##   - enrichment_test()                 — relative risk test by consequence category


# ── obtain_variant_ids_for_matching ──────────────────────────────────────────

#' Add vcf_id and gene_aa_id columns to cbe_data_in, and build lookup tables.
#'
#' @param master  Annotated CBE data frame (output of annotated_be_coding)
#' @return list with $df, $prot_df_no_allele, $prot_df_allele, $snp_df
obtain_variant_ids_for_matching <- function(master) {
  vectorized_mismatch <- function(x, y) {
    stopifnot(length(x) == length(y))
    mapply(function(a, b) {
      n <- min(nchar(a), nchar(b))
      which(substring(a, 1:n, 1:n) != substring(b, 1:n, 1:n))
    }, x, y, SIMPLIFY = FALSE)
  }

  idx_mismatch <- vectorized_mismatch(master$REF, master$ALT)

  chrom_vec <- if (!is.null(master$chrom)) master$chrom else master$chr

  snpids <- Map(function(a, b, pos, genome_pos, chrom) {
    if (length(pos) == 0) return(character(0))
    position_genome <- genome_pos - 1 + pos
    paste(chrom, position_genome, substring(a, pos, pos), substring(b, pos, pos), sep = ":")
  }, master$REF, master$ALT, idx_mismatch, master$pos, chrom_vec)

  master$vcf_id <- snpids

  master <- master %>%
    dplyr::mutate(
      gene_aa_id = mapply(function(g, pos, ref_aa, alt_aa) {
        if (length(pos) == 0) return(character(0))
        paste(g, pos, ref_aa, alt_aa, sep = ":")
      }, GENEID, POSAA.delta, REFAA.delta, VARAA.delta, SIMPLIFY = FALSE)
    )

  master$gene_aa_id_no_allele <- lapply(master$gene_aa_id, function(x) {
    sapply(x, function(y) {
      z <- stringr::str_split(y, ":")[[1]]
      paste(z[1], z[2], z[3], sep = ":")
    })
  })

  idx_not_protein <- !(master$CONSEQUENCE %in% c("nonsynonymous", "stop_gained"))
  master$gene_aa_id[idx_not_protein]           <- NA
  master$gene_aa_id_no_allele[idx_not_protein] <- NA

  list(
    df                = master,
    prot_df_no_allele = build_protein_lookup(master),
    prot_df_allele    = build_protein_lookup_allele(master),
    snp_df            = build_vcf_lookup(master)
  )
}

#' Inverted index: vcf_id string -> gUIDs
build_vcf_lookup <- function(master) {
  idx <- rep(master$gUID, lengths(master$vcf_id))
  ids <- unlist(master$vcf_id)
  split(idx, ids)
}

#' Inverted index: "GENEID:POSAA:REFAA" -> gUIDs (for ESM matching)
build_protein_lookup <- function(master) {
  valid <- !is.na(master$gene_aa_id_no_allele)
  idx   <- rep(master$gUID[valid], lengths(master$gene_aa_id_no_allele[valid]))
  ids   <- unlist(master$gene_aa_id_no_allele[valid])
  split(idx, ids)
}

#' Inverted index: "GENEID:POSAA:REFAA:VARAA" -> gUIDs
build_protein_lookup_allele <- function(master) {
  valid <- !sapply(master$gene_aa_id, function(x) is.null(x) || all(is.na(x)) || length(x) == 0)
  idx   <- rep(master$gUID[valid], lengths(master$gene_aa_id[valid]))
  ids   <- unlist(master$gene_aa_id[valid])
  split(idx, ids)
}


#' Filter human-yeast variant maps to CBE-relevant variants.
#'
#' Screens full_human_variant_list to alleles present in prot_df_allele
#' (gene:pos:ref:alt) and conserved_sites to positions present in
#' prot_df_no_allele (gene:pos:ref).
#'
#' @param human_yeast_variant_maps  Output of load_human_yeast_variant_maps()
#' @param prot_df_allele            Named list from cbe_data_annot_id$prot_df_allele (keys are gene_aa_id, values are gUIDs)
#' @param prot_df_no_allele         Named list from cbe_data_annot_id$prot_df_no_allele (keys are gene_aa_id_no_allele, values are gUIDs)
#' @return Named list: $human_variant_list (filtered), $conserved_sites (filtered)
screen_human_yeast_variant_maps <- function(human_yeast_variant_maps, prot_df_allele, prot_df_no_allele) {
  hvl <- human_yeast_variant_maps$human_variant_list
  cs  <- human_yeast_variant_maps$conserved_sites
  list(
    human_variant_list = hvl[hvl$yeast_edit_str_w_alt %in% names(prot_df_allele), ],
    conserved_sites    = cs[cs$yeast_edit_site %in% names(prot_df_no_allele), ]
  )
}

#' Save screened human-yeast variant maps to cache.
#'
#' Call after screen_human_yeast_variant_maps() so load_human_yeast_variant_maps()
#' returns the filtered subset on subsequent runs.
#'
#' @param human_yeast_variant_maps_screen  Output of screen_human_yeast_variant_maps()
#' @param screen_cache                     Path to write the cache
save_human_yeast_variant_maps_screen <- function(
  human_yeast_variant_maps_screen,
  screen_cache = ya_cache("human_yeast_variant_maps_screen.qs")
) {
  dir.create(dirname(screen_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(human_yeast_variant_maps_screen, screen_cache)
  message("human_yeast_variant_maps_screen saved to: ", screen_cache)
}

#' Join human-yeast variant maps into cbe_data_annot_id.
#'
#' Allele-level join: matches full_human_variant_list on gene_aa_id
#' (yeast_edit_str_w_alt) and adds has_human_variant, ac_floor_max,
#' clinvar_clnsig_best to $df, plus $hvm_long for per-hit detail.
#'
#' Position-level join: matches conserved_sites on gene_aa_id_no_allele
#' (yeast_edit_site) and adds n_conserved_human to $df.
#'
#' @param cbe_data_annot_id               Output of obtain_variant_ids_for_matching()
#' @param human_yeast_variant_maps_screen Output of screen_human_yeast_variant_maps()
#' @return cbe_data_annot_id with $hvm_long added and summary columns in $df
join_human_yeast_variant_maps <- function(cbe_data_annot_id, human_yeast_variant_maps_screen) {
  df  <- data.table::as.data.table(cbe_data_annot_id$df)
  hvl <- data.table::as.data.table(human_yeast_variant_maps_screen$human_variant_list)
  cs  <- data.table::as.data.table(human_yeast_variant_maps_screen$conserved_sites)

  # ── Allele-level: human variant list ─────────────────────────────────────
  gaaid_flat <- data.table::data.table(
    gUID       = rep(df$gUID, lengths(df$gene_aa_id)),
    gene_aa_id = unlist(df$gene_aa_id)
  )

  hvl_dt   <- data.table::copy(hvl)
  hvl_dt[, gene_aa_id := yeast_edit_str_w_alt]
  hvm_long <- merge(gaaid_flat, hvl_dt, by = "gene_aa_id", all.x = FALSE, allow.cartesian = TRUE)
  data.table::setkeyv(hvm_long, "gUID")
  cbe_data_annot_id$hvm_long <- hvm_long

  clnsig_levels <- c("pathogenic", "likely_pathogenic", "uncertain_significance",
                     "likely_benign", "benign")
  hvm_sum <- hvm_long[, .(
    has_human_variant  = TRUE,
    ac_floor_max       = max(ac_floor, na.rm = TRUE),
    clinvar_clnsig_best = {
      sig <- unique(clinvar_clnsig_simple[!is.na(clinvar_clnsig_simple) & clinvar_id != "."])
      if (length(sig) == 0L) NA_character_
      else sig[which.min(match(sig, clnsig_levels, nomatch = length(clnsig_levels) + 1L))]
    }
  ), by = gUID]

  df <- merge(df, hvm_sum, by = "gUID", all.x = TRUE)
  df[is.na(has_human_variant), has_human_variant := FALSE]

  # ── Position-level: conserved sites ──────────────────────────────────────
  gaaid_na_flat <- data.table::data.table(
    gUID                 = rep(df$gUID, lengths(df$gene_aa_id_no_allele)),
    gene_aa_id_no_allele = unlist(df$gene_aa_id_no_allele)
  )

  cs_dt  <- cs[, .(gene_aa_id_no_allele = yeast_edit_site, n_conserved_human = n)]
  cs_sum <- merge(gaaid_na_flat, cs_dt, by = "gene_aa_id_no_allele", all.x = FALSE)[
    , .(n_conserved_human = max(n_conserved_human)), by = gUID
  ]
  df <- merge(df, cs_sum, by = "gUID", all.x = TRUE)
  df[is.na(n_conserved_human), n_conserved_human := 0L]

  cbe_data_annot_id$df <- df
  cbe_data_annot_id
}


# ── Column utilities ──────────────────────────────────────────────────────────

#' Parse yeast_edit_str ("GENE:POS:REF:ALT") into aapos, aaref, aaalt columns.
split_new_aa_columns <- function(df) {
  parts       <- stringr::str_split_fixed(df$yeast_edit_str, ":", 4)
  df$aapos    <- as.numeric(parts[, 2])
  df$aaref    <- parts[, 3]
  df$aaalt    <- parts[, 4]
  df
}

#' Join amino-acid delta columns from aaT onto cbe_data_in by gUID.
#'
#' @param cbe_data_in  CBE data frame
#' @param aaT          Guide annotation table (from otable$aaT)
append_new_aa_columns <- function(cbe_data_in, aaT) {
  aa_cols <- aaT[c("gUID", "POSAA.delta", "VARAA.delta", "REFAA.delta",
                   "proveanEffects", "proveanEffects_min")] %>% as.data.frame()
  cbe_data_in %>%
    dplyr::select(-dplyr::any_of(c("POSAA.delta", "VARAA.delta", "REFAA.delta", "proveanEffects"))) %>%
    dplyr::left_join(aa_cols, by = "gUID")
}



# ── enrichment_test ───────────────────────────────────────────────────────────

#' Relative-risk enrichment test for significant guides by variant category.
#'
#' @param df       CBE data frame with CONSEQUENCE, FDR, essential_consequence columns
#' @param target   Category to test
#' @param baseline Reference category
#' @param type     "consequence" or "essential_consequence"
enrichment_test <- function(df, target, baseline, type = "consequence") {
  if (type == "consequence") {
    df_sub <- df %>%
      dplyr::filter(CONSEQUENCE %in% c(target, baseline)) %>%
      dplyr::mutate(sig = FDR < 0.01)
    df_sub$CONSEQUENCE <- factor(df_sub$CONSEQUENCE, levels = c(target, baseline))
    tab <- table(df_sub$CONSEQUENCE, df_sub$sig)
    rr  <- epitools::riskratio(tab, rev = "rows")
  } else if (type == "essential_consequence") {
    df_sub <- df %>%
      dplyr::filter(essential_consequence %in% c(target, baseline)) %>%
      dplyr::mutate(sig = FDR < 0.01)
    df_sub$essential_consequence <- factor(df_sub$essential_consequence, levels = c(target, baseline))
    tab <- table(df_sub$essential_consequence, df_sub$sig)
    rr  <- epitools::riskratio(tab, rev = "rows")
  }
  tibble::tibble(
    target   = target,
    baseline = baseline,
    measure  = rr$measure[2, "estimate"],
    rr_lower = rr$measure[2, "lower"],
    rr_upper = rr$measure[2, "upper"],
    p_value  = rr$p.value[2, "fisher.exact"]
  )
}


## ---- full-export container accessors --------------------------------------
##
## Moved here from full_cbe_export_table.R on 2026-10-21, unchanged. They were the
## only reason ten annotation and loader files reached back into the screen-side
## export builder, which made the dependency look circular. They are not screen
## code: build_full_variant_lookups() calls only build_protein_lookup_allele(),
## build_protein_lookup() and build_vcf_lookup(), all three defined above in this
## file. Moving a function between files in one package is invisible to
## devtools::load_all(); nothing about behaviour changes.

#' Convert a data.frame or list to a full export container.
#'
#' @param full_export A data.frame or a list containing a data.frame in `$df`.
#' @return A list with at least `$df`.
as_full_export_container <- function(full_export) {
  if (is.list(full_export) && "df" %in% names(full_export)) {
    return(full_export)
  }

  out <- list(df = full_export)

  variant_lookups <- attr(full_export, "variant_lookups", exact = TRUE)
  if (!is.null(variant_lookups)) {
    out$variant_lookups <- variant_lookups
  }

  conflict_raw <- attr(full_export, "conflict_raw", exact = TRUE)
  if (!is.null(conflict_raw)) {
    out$conflict_raw <- conflict_raw
  }

  long_tables <- attr(full_export, "long_tables", exact = TRUE)
  if (!is.null(long_tables)) {
    out$long_tables <- long_tables
  }

  out
}

#' Extract the main data.frame from a full export container.
#'
#' @param full_export A data.frame or a list containing a data.frame in `$df`.
#' @return A data.frame.
get_full_export_df <- function(full_export) {
  if (is.list(full_export) && "df" %in% names(full_export)) {
    return(full_export$df)
  }
  full_export
}

#' Build inverted lookup tables for the full design.
#'
#' @param full_table Master export data frame.
#' @return List of lookup maps (prot_df_allele, prot_df_no_allele, snp_df).
build_full_variant_lookups <- function(full_table) {
  full_table <- get_full_export_df(full_table)
  required_cols <- c("gUID", "vcf_id", "gene_aa_id", "gene_aa_id_no_allele")
  missing_cols <- setdiff(required_cols, names(full_table))
  if (length(missing_cols) > 0L) {
    stop(
      "Full table is missing lookup columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  list(
    prot_df_allele = build_protein_lookup_allele(full_table),
    prot_df_no_allele = build_protein_lookup(full_table),
    snp_df = build_vcf_lookup(full_table)
  )
}

#' Get or rebuild full variant lookups from a container.
#'
#' @param full_export Master container or data frame.
#' @return List of lookup maps.
get_full_variant_lookups <- function(full_export) {
  if (is.list(full_export) && "variant_lookups" %in% names(full_export) &&
      !is.null(full_export$variant_lookups)) {
    return(full_export$variant_lookups)
  }

  full_table <- get_full_export_df(full_export)
  lookups <- attr(full_table, "variant_lookups", exact = TRUE)
  if (!is.null(lookups)) {
    return(lookups)
  }
  build_full_variant_lookups(full_table)
}

#' Get a specific variant lookup from a container.
#'
#' @param full_export Master container or data frame.
#' @param lookup_name Name of the lookup to retrieve.
#' @return The requested lookup map.
get_full_variant_lookup <- function(full_export, lookup_name) {
  if (is.list(full_export) && lookup_name %in% names(full_export) &&
      !("df" %in% names(full_export))) {
    return(full_export[[lookup_name]])
  }

  lookups <- get_full_variant_lookups(full_export)
  if (!(lookup_name %in% names(lookups))) {
    stop("Unknown full-variant lookup: ", lookup_name)
  }

  lookups[[lookup_name]]
}

#' Get conflict rows from a full export container.
#'
#' @param full_export Master container or data frame.
#' @return Data frame of conflict rows or NULL.
get_full_conflict_raw <- function(full_export) {
  if (is.list(full_export) && "conflict_raw" %in% names(full_export)) {
    return(full_export$conflict_raw)
  }

  full_table <- get_full_export_df(full_export)
  attr(full_table, "conflict_raw", exact = TRUE)
}

#' Get long-format sidecar tables from a full export container.
#'
#' @param full_export Master container or data frame.
#' @return List of long-format data tables.
get_full_long_tables <- function(full_export) {
  if (is.list(full_export) && "long_tables" %in% names(full_export)) {
    return(full_export$long_tables)
  }

  full_table <- get_full_export_df(full_export)
  attr(full_table, "long_tables", exact = TRUE)
}

