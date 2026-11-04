## load_mutfunc.R
##
## Loaders for mutfunc_v2 functional consequence annotations.
## Four data types are loaded and pre-processed for joining into cbe_data_annot_id$df:
##
##   load_mutfunc_orf_to_uniprot()  — ORF → UniProt map via org.Sc.sgd.db
##   load_mutfunc_tfbs()            — TFBS disruption (genomic coords → vcf_id)
##   load_mutfunc_psites()          — phosphosite disruption (ORF + AA coords)
##   load_mutfunc_sift()            — SIFT conservation scores (UniProt)
##   load_mutfunc_struct()          — structure stability ddG (UniProt, exp + mod)
##   join_mutfunc()                 — attach all four to cbe_data_annot_id$df

## SGD ↔ UniProt residue-alignment mismatches (any-mismatch criterion from
## tools/proteome_wide/05b_audit_seq_consistency.R, 2026-05-14 audit). Any
## UniProt-keyed predictor (SIFT, mutfunc exp, mutfunc mod) would assign
## scores to the wrong residue for these ORFs and must be filtered out until
## the upstream source is regenerated against current ORF translations.
##   Top 8: >5% mismatch  (likely boundary shifts)
##   Next 12: <5% mismatch (sparse but still suspect)
.UNIPROT_ALIGNMENT_BLOCKLIST <- c(
  "YOR049C", "YEL066W", "YIL064W", "YLL066C", "YDR098C", "YNL260C",
  "YHR214C-B", "YBR012W-B",
  "YBL005W-B", "YMR045C", "YGL033W", "YGR161C-D", "YDR261W-B",
  "YNL103W", "YNL083W", "YML133C", "YGR109W-B", "YOR192C-B",
  "YER160C", "YDR210W-B"
)

## Yeast chromosome number → Roman numeral (for tfbs chr1..chr16 → I..XVI)
.chr_num_to_roman <- c(
  "1" = "I", "2" = "II", "3" = "III", "4" = "IV", "5" = "V",
  "6" = "VI", "7" = "VII", "8" = "VIII", "9" = "IX", "10" = "X",
  "11" = "XI", "12" = "XII", "13" = "XIII", "14" = "XIV", "15" = "XV",
  "16" = "XVI"
)

#' Build ORF → UniProt mapping from org.Sc.sgd.db.
#'
#' @return data.table with columns: orf, uniprot
load_mutfunc_orf_to_uniprot <- function() {
  if (!requireNamespace("org.Sc.sgd.db", quietly = TRUE))
    stop("org.Sc.sgd.db is required; install with BiocManager::install('org.Sc.sgd.db')")
  map <- AnnotationDbi::select(
    org.Sc.sgd.db::org.Sc.sgd.db,
    keys    = AnnotationDbi::keys(org.Sc.sgd.db::org.Sc.sgd.db, "ORF"),
    columns = c("ORF", "UNIPROT"),
    keytype = "ORF"
  )
  data.table::as.data.table(map)[!is.na(UNIPROT), .(orf = ORF, uniprot = UNIPROT)]
}

#' Load TFBS disruption data (one row per variant × TF).
#'
#' Reads tfbs.tab.gz, converts numeric chr names to Roman-numeral vcf_id format,
#' and returns one row per (vcf_id, TF) combination so all disrupted TFs are
#' preserved for later list-column construction in join_mutfunc().
#'
#' @param path Path to tfbs.tab.gz
#' @return data.table with one row per (vcf_id, TF), columns:
#'   vcf_id, tf, downstream, impact, wt_score, mt_score, score_difference,
#'   ic_difference, knockout_pvalue, chip_evidence
load_mutfunc_tfbs <- function(path = "data/mutfunc/mutfunc_v2/tfbs.tab.gz",
                              screen_cache = ya_cache("mutfunc_tfbs_screen.qs"),
                              bypass_cache = FALSE) {
  if (!bypass_cache && !is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered TFBS from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
    return(res)
  }
  message("Loading mutfunc TFBS...")
  tfbs <- data.table::fread(path)
  ## convert chr1 → I to match vcf_id chrom format (yeast uses Roman numerals)
  num <- sub("^chr", "", tfbs$chr)
  roman <- .chr_num_to_roman[num]
  tfbs$vcf_id <- paste(paste0("chr", roman), tfbs$pos, tfbs$ref, tfbs$alt, sep = ":")

  res <- tfbs[, .(vcf_id, tf, downstream, impact,
           wt_score, mt_score, score_difference,
           ic_difference, knockout_pvalue, chip_evidence)]
  attr(res, "was_cached") <- FALSE
  res
}

#' Load and summarise phosphosite disruption data.
#'
#' Reads psites.tab.gz, builds a join key matching cbe gene_aa_id format,
#' and collapses to one row per variant (closest phosphosite if multiple).
#'
#' @param path Path to psites.tab.gz
#' @return data.table with one row per gene_aa_id
load_mutfunc_psites <- function(path = "data/mutfunc/mutfunc_v2/psites.tab.gz",
                                screen_cache = ya_cache("mutfunc_psites_screen.qs"),
                                bypass_cache = FALSE) {
  if (!bypass_cache && !is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered psites from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
    return(res)
  }
  message("Loading mutfunc phosphosites...")
  ps <- data.table::fread(path)
  ## join key: GENEID:POSAA:REFAA:VARAA — matches gene_aa_id in cbe
  ps$gene_aa_id <- paste(ps$gene, ps$mut_pos, ps$ref_aa, ps$alt_aa, sep = ":")

  ## summarise: keep closest phosphosite per variant
  ps[, abs_mut_dist  := abs(mut_dist)]
  ps[, psite_n_sites := .N, by = gene_aa_id]
  data.table::setorder(ps, gene_aa_id, abs_mut_dist)
  ps_sum <- unique(ps, by = "gene_aa_id")[,
    .(gene_aa_id,
      disrupts_psite  = TRUE,
      psite_effect    = effect,
      psite_mut_dist  = mut_dist,
      psite_log_ratio = log_ratio,
      psite_n_sites)
  ]
  attr(ps_sum, "was_cached") <- FALSE
  ps_sum
}

#' Load SIFT conservation scores.
#'
#' Reads sift.tab.gz, joins via UniProt → ORF map, builds gene_aa_id key.
#' Returns one row per gene_aa_id (lowest SIFT score retained if multiple UniProt entries).
#'
#' @param orf_to_uniprot Output of load_mutfunc_orf_to_uniprot()
#' @param path Path to sift.tab.gz
#' @return data.table with one row per gene_aa_id
load_mutfunc_sift <- function(orf_to_uniprot,
                               path = "data/mutfunc/mutfunc_v2/sift.tab.gz",
                               screen_cache = ya_cache("mutfunc_sift_screen.qs"),
                               bypass_cache = FALSE) {
  if (!bypass_cache && !is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered SIFT from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
    return(res)
  }
  message("Loading mutfunc SIFT (large file, may take a moment)...")
  sift <- data.table::fread(cmd = paste("zcat", path, "| grep -v '^#'"))
  colnames(sift)[1] <- "acc"  # strip comment artefact if any

  ## join uniprot → orf (allow.cartesian: some UniProt IDs map to multiple ORFs)
  sift <- merge(sift, orf_to_uniprot, by.x = "acc", by.y = "uniprot", all.x = FALSE, allow.cartesian = TRUE)
  sift$gene_aa_id <- paste(sift$orf, sift$pos, sift$ref, sift$alt, sep = ":")

  n_before <- nrow(sift)
  sift <- sift[!orf %in% .UNIPROT_ALIGNMENT_BLOCKLIST]
  message(sprintf("SIFT blocklist removed %d / %d rows across %d genes",
                  n_before - nrow(sift), n_before, length(.UNIPROT_ALIGNMENT_BLOCKLIST)))

  ## one row per gene_aa_id: keep lowest (most deleterious) SIFT score
  data.table::setorder(sift, gene_aa_id, score)
  sift_sum <- unique(sift, by = "gene_aa_id")[,
    .(gene_aa_id, sift_score = score, sift_deleterious = score < 0.05, sift_median_ic = median_ic)
  ]
  attr(sift_sum, "was_cached") <- FALSE
  sift_sum
}

#' Load structure stability predictions from one source file (exp or mod).
#'
#' Shared reader used by load_mutfunc_exp() and load_mutfunc_mod().
#' Returns one row per (gene_aa_id, pdb_id) so multiple structures per variant
#' are preserved for the long table.
#' ddG >= 2 kcal/mol is considered destabilising (mutfunc convention).
#'
#' @param orf_to_uniprot Output of load_mutfunc_orf_to_uniprot()
#' @param path           Path to exp.tab.gz or mod.tab.gz
#' @return data.table with columns: gene_aa_id, pdb_id, chain, ddG, dG_wt, dG_mt, ddG_sd
.load_struct_file <- function(orf_to_uniprot, path) {
  dt <- data.table::fread(path)
  dt <- merge(dt, orf_to_uniprot, by.x = "uniprot_id", by.y = "uniprot", all.x = FALSE, allow.cartesian = TRUE)
  n_before <- nrow(dt)
  dt <- dt[!orf %in% .UNIPROT_ALIGNMENT_BLOCKLIST]
  message(sprintf("mutfunc struct blocklist removed %d / %d rows across %d genes (%s)",
                  n_before - nrow(dt), n_before,
                  length(.UNIPROT_ALIGNMENT_BLOCKLIST), basename(path)))
  dt$gene_aa_id <- paste(dt$orf, dt$uniprot_pos, dt$aa_wt, dt$aa_mt, sep = ":")
  dt[, .(gene_aa_id, pdb_id, chain, ddG, dG_wt, dG_mt, ddG_sd)]
}

#' Load experimental structure stability predictions (exp.tab.gz).
#'
#' @param orf_to_uniprot Output of load_mutfunc_orf_to_uniprot()
#' @param path           Path to exp.tab.gz
#' @return data.table with one row per (gene_aa_id, pdb_id)
load_mutfunc_exp <- function(orf_to_uniprot,
                              path = "data/mutfunc/mutfunc_v2/exp.tab.gz",
                              screen_cache = ya_cache("mutfunc_exp_screen.qs"),
                              bypass_cache = FALSE) {
  if (!bypass_cache && !is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered exp structures from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
    return(res)
  }
  message("Loading mutfunc experimental structures (exp)...")
  res <- .load_struct_file(orf_to_uniprot, path)
  attr(res, "was_cached") <- FALSE
  res
}

#' Load homology model structure stability predictions (mod.tab.gz).
#'
#' @param orf_to_uniprot Output of load_mutfunc_orf_to_uniprot()
#' @param path           Path to mod.tab.gz
#' @return data.table with one row per (gene_aa_id, pdb_id)
load_mutfunc_mod <- function(orf_to_uniprot,
                              path = "data/mutfunc/mutfunc_v2/mod.tab.gz",
                              screen_cache = ya_cache("mutfunc_mod_screen.qs"),
                              bypass_cache = FALSE) {
  if (!bypass_cache && !is_cache_stale(screen_cache, path)) {
    message("Loading pre-filtered mod structures from cache: ", screen_cache)
    res <- qs2::qs_read(screen_cache)
    attr(res, "was_cached") <- TRUE
    return(res)
  }
  message("Loading mutfunc homology model structures (mod)...")
  res <- .load_struct_file(orf_to_uniprot, path)
  attr(res, "was_cached") <- FALSE
  res
}

#' Screen raw mutfunc tables to only variants present in the CBE screen.
#'
#' Mirrors the esm_screen pattern: call this immediately after
#' obtain_variant_ids_for_matching() so the large raw tables can be freed
#' from memory. The returned list is small enough to cache.
#'
#' @param mutfunc           Raw mutfunc list (load_mutfunc_* outputs)
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @return mutfunc list filtered to CBE-relevant variants only
screen_mutfunc <- function(mutfunc, cbe_data_annot_id) {
  vcf_ids     <- unique(unlist(cbe_data_annot_id$df$vcf_id))
  gene_aa_ids <- unique(unlist(cbe_data_annot_id$df$gene_aa_id))
  gene_aa_ids <- gene_aa_ids[!is.na(gene_aa_ids)]

  screen <- function(dt, key, universe) {
    if (is.null(dt)) return(NULL)
    dt[dt[[key]] %in% universe, ]
  }

  list(
    tfbs   = screen(mutfunc$tfbs,   "vcf_id",     vcf_ids),
    psites = screen(mutfunc$psites, "gene_aa_id", gene_aa_ids),
    sift   = screen(mutfunc$sift,   "gene_aa_id", gene_aa_ids),
    exp    = screen(mutfunc$exp,    "gene_aa_id", gene_aa_ids),
    mod    = screen(mutfunc$mod,    "gene_aa_id", gene_aa_ids)
  )
}

#' Save screened mutfunc tables to per-source cache files.
#'
#' Call this after screen_mutfunc() so subsequent load_mutfunc_*() calls
#' skip the large raw files entirely.
#'
#' @param mutfunc_screen Output of screen_mutfunc()
#' @param cache_dir      Directory to write cache files into
save_mutfunc_screen <- function(mutfunc_screen,
                                cache_dir = ya_cache_dir(),
                                screen_cache_suffix = "") {
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  saves <- list(
    mutfunc_tfbs_screen   = mutfunc_screen$tfbs,
    mutfunc_psites_screen = mutfunc_screen$psites,
    mutfunc_sift_screen   = mutfunc_screen$sift,
    mutfunc_exp_screen    = mutfunc_screen$exp,
    mutfunc_mod_screen    = mutfunc_screen$mod
  )
  for (nm in names(saves)) {
    if (is.null(saves[[nm]])) next
    path <- file.path(cache_dir, paste0(nm, screen_cache_suffix, ".qs"))
    ## NEVER CACHE AN EMPTY SCREEN. A screened table is mutfunc restricted to the
    ## caller's variants, so zero rows means the variant set carried no usable
    ## gene_aa_id / vcf_id -- a fault in the caller, not a result. Writing it is
    ## worse than failing: load_mutfunc_sift() then finds a cache newer than
    ## sift.tab.gz, returns the empty table, and every SIFT and ddG column comes
    ## out NA with no error raised anywhere. That is exactly what happened on
    ## 2026-10-21, when three aborted runs left 0-row screens behind and the next
    ## successful build inherited them, silently losing SIFT on 768 of 1,204
    ## coding rows and all exp/mod ddG.
    if (nrow(saves[[nm]]) == 0L) {
      warning("refusing to cache an empty screen: ", nm, " has 0 rows, so the ",
              "variant set matched nothing. Not writing ", path,
              call. = FALSE, immediate. = TRUE)
      next
    }
    qs2::qs_save(saves[[nm]], path)
    message("Saved ", nm, " to: ", path)
  }
}

#' Join all mutfunc annotations into cbe_data_annot_id$df.
#'
#' Performs left joins so all CBE rows are preserved; unmatched variants get NA.
#' TFBS joins on vcf_id (nucleotide level).
#' psites, sift, struct join on gene_aa_id (protein level; coding variants only).
#'
#' TFBS detail is returned as a separate long table ($tfbs_long) keyed by gUID,
#' with one row per (CBE row × disrupted TF). Summary flag columns are also added
#' to $df for quick filtering.
#'
#' @param cbe_data_annot_id Output of obtain_variant_ids_for_matching()
#' @param mutfunc           List with elements: tfbs, psites, sift, struct
#'                          (outputs of the respective load_mutfunc_* functions)
#' @return cbe_data_annot_id with:
#'   $df          — mutfunc summary columns added
#'   $tfbs_long   — long table (gUID + all TFBS columns), keyed by gUID
join_mutfunc <- function(cbe_data_annot_id, mutfunc) {
  df <- data.table::as.data.table(cbe_data_annot_id$df)

  ## ── TFBS: vcf_id is a list-column; unnest, join ───────────────────────────
  if (!is.null(mutfunc$tfbs)) {
    vcf_flat <- data.table::data.table(
      gUID    = rep(df$gUID, lengths(df$vcf_id)),
      vcf_id  = unlist(df$vcf_id)
    )
    ## tfbs_long: one row per (gUID, tf) — full detail, keyed for lookup
    tfbs_long <- merge(vcf_flat, mutfunc$tfbs, by = "vcf_id", all.x = FALSE)
    data.table::setkeyv(tfbs_long, "gUID")
    cbe_data_annot_id$tfbs_long <- tfbs_long

    ## summary scalars in df: flag + worst hit by |score_difference|
    vcf_sum <- tfbs_long[, .(
      has_tfbs_disruption  = any(impact == 1),
      tfbs_n_hits          = .N,
      tfbs_tf              = tf[which.max(abs(score_difference))][1],
      tfbs_downstream_gene = downstream[which.max(abs(score_difference))][1],
      tfbs_score_diff      = score_difference[which.max(abs(score_difference))][1]
    ), by = gUID]
    df <- merge(df, vcf_sum, by = "gUID", all.x = TRUE)
    df[is.na(has_tfbs_disruption), has_tfbs_disruption := FALSE]
    df[is.na(tfbs_n_hits), tfbs_n_hits := 0L]
    df[is.na(tfbs_score_diff), tfbs_score_diff := 0.0]

    report_join_coverage(df, "tfbs_score_diff", "MutFunc-TFBS")
  }

  ## ── Protein-level joins ────────────────────────────────────────────────────
  ## gene_aa_id is a list-column: one CBE row can have multiple AA changes when
  ## the edit window spans codons. For each annotation type we:
  ##   1. build a long table keyed by gUID (all hits preserved)
  ##   2. summarise back to one row per CBE row with type-appropriate aggregation
  gaaid_flat <- data.table::data.table(
    gUID       = rep(df$gUID, lengths(df$gene_aa_id)),
    gene_aa_id = unlist(df$gene_aa_id)
  )

  ## psites — any disruption; closest phosphosite wins for summary
  if (!is.null(mutfunc$psites)) {
    ps_long <- merge(gaaid_flat, mutfunc$psites, by = "gene_aa_id", all.x = FALSE)
    data.table::setkeyv(ps_long, "gUID")
    cbe_data_annot_id$psites_long <- ps_long

    ps_sum <- ps_long[order(abs(psite_mut_dist)), .(
      disrupts_psite  = TRUE,
      psite_effect    = psite_effect[1],
      psite_mut_dist  = psite_mut_dist[1],
      psite_log_ratio = psite_log_ratio[1],
      psite_n_sites   = .N
    ), by = gUID]
    df <- merge(df, ps_sum, by = "gUID", all.x = TRUE)
    df[is.na(disrupts_psite), disrupts_psite := FALSE]

    report_join_coverage(df, "psite_mut_dist", "MutFunc-Phosphosites",
                         target_scope = "custom",
                         target_consequences = "nonsynonymous")
  }

  ## sift — min score (most deleterious) across all AA changes for summary
  if (!is.null(mutfunc$sift)) {
    sift_long <- merge(gaaid_flat, mutfunc$sift, by = "gene_aa_id", all.x = FALSE)
    data.table::setkeyv(sift_long, "gUID")
    cbe_data_annot_id$sift_long <- sift_long

    sift_sum <- sift_long[order(sift_score), .(
      sift_score       = sift_score[1],
      sift_deleterious = sift_score[1] < 0.05,
      sift_median_ic   = sift_median_ic[1]
    ), by = gUID]
    df <- merge(df, sift_sum, by = "gUID", all.x = TRUE)

    report_join_coverage(df, "sift_score", "MutFunc-SIFT",
                         target_scope = "custom",
                         target_consequences = "nonsynonymous")
  }

  ## exp — max ddG (most destabilising) across all AA changes and PDB models
  if (!is.null(mutfunc$exp)) {
    exp_long <- merge(gaaid_flat, mutfunc$exp, by = "gene_aa_id", all.x = FALSE)
    data.table::setkeyv(exp_long, "gUID")
    cbe_data_annot_id$exp_long <- exp_long

    exp_sum <- exp_long[order(-ddG), .(
      exp_ddG        = ddG[1],
      exp_ddG_destab = ddG[1] >= 2,
      exp_pdb        = pdb_id[1]
    ), by = gUID]
    df <- merge(df, exp_sum, by = "gUID", all.x = TRUE)

    report_join_coverage(df, "exp_ddG", "MutFunc-ExpStructure",
                         target_scope = "custom",
                         target_consequences = "nonsynonymous")
  }

  ## mod — max ddG across all AA changes and homology models
  if (!is.null(mutfunc$mod)) {
    mod_long <- merge(gaaid_flat, mutfunc$mod, by = "gene_aa_id", all.x = FALSE)
    data.table::setkeyv(mod_long, "gUID")
    cbe_data_annot_id$mod_long <- mod_long

    mod_sum <- mod_long[order(-ddG), .(
      mod_ddG        = ddG[1],
      mod_ddG_destab = ddG[1] >= 2,
      mod_pdb        = pdb_id[1]
    ), by = gUID]
    df <- merge(df, mod_sum, by = "gUID", all.x = TRUE)

    report_join_coverage(df, "mod_ddG", "MutFunc-ModStructure",
                         target_scope = "custom",
                         target_consequences = "nonsynonymous")
  }

  cbe_data_annot_id$df <- df
  cbe_data_annot_id
}


#' Load all mutfunc annotation sources and return as a named list.
#'
#' Wraps the individual load_mutfunc_* loaders. Each component respects its own
#' screen_cache so repeated calls are fast after the first run.
#'
#' @return Named list: tfbs, psites, sift, exp, mod
load_mutfunc <- function(full_table = NULL, screen_cache_suffix = "") {
  sc <- function(stem) {
    ya_cache(paste0(stem, screen_cache_suffix, ".qs"))
  }
  orf_to_uniprot <- load_mutfunc_orf_to_uniprot()
  raw <- list(
    tfbs   = load_mutfunc_tfbs(screen_cache   = sc("mutfunc_tfbs_screen")),
    psites = load_mutfunc_psites(screen_cache = sc("mutfunc_psites_screen")),
    sift   = load_mutfunc_sift(orf_to_uniprot, screen_cache = sc("mutfunc_sift_screen")),
    exp    = load_mutfunc_exp(orf_to_uniprot,  screen_cache = sc("mutfunc_exp_screen")),
    mod    = load_mutfunc_mod(orf_to_uniprot,  screen_cache = sc("mutfunc_mod_screen"))
  )

  # Only screen and save if at least one component was freshly loaded from raw
  was_cached <- vapply(raw, function(x) attr(x, "was_cached") %||% FALSE, logical(1))

  if (!is.null(full_table) && !all(was_cached)) {
    raw <- screen_mutfunc(raw, as_full_export_container(full_table))
    save_mutfunc_screen(raw, screen_cache_suffix = screen_cache_suffix)
    attr(raw, "was_cached") <- FALSE
    return(raw)
  }

  attr(raw, "was_cached") <- all(was_cached)
  raw
}

## NULL-coalescing operator (in case not already defined in this package)
`%||%` <- function(a, b) if (!is.null(a)) a else b
