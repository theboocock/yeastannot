#' Load yeast MSA alignment profiles and join to the CBE variant table.
#'
#' Reads profiles produced by \code{tools/yeast_alignments/06_compute_msa_features.R}
#' for one or more panels and returns:
#'
#' \describe{
#'   \item{\code{$features}}{One row per \code{gUID}. Worst-case summary across
#'     all affected AA positions. min() for frequencies and entropy; gap_freq and
#'     nt features from the min-entropy position.}
#'   \item{\code{$long}}{One row per \code{(gUID × aa_position)} with full
#'     per-AA frequencies, codon entropy, and per-codon-position nt frequencies.
#'     Stored as \code{cbe_data_annot_id$yeast_aln_long}.}
#' }
#'
#' Feature columns produced (suffix = \code{_narrow}, \code{_broad}, or
#' \code{_overall}):
#' \itemize{
#'   \item \code{wt_aa_freq}, \code{mut_aa_freq}, \code{gap_aa_freq}, \code{aa_entropy}
#'   \item \code{wt_nt_freq}, \code{mut_nt_freq}, \code{gap_codon_freq}, \code{codon_entropy}
#'     (requires CDS alignment; NA when unavailable)
#' }
#'
#' \code{wt_nt_freq} / \code{mut_nt_freq} use the within-codon position of the
#' edit, derived by comparing \code{REFCODON} and \code{VARCODON} columns.
#'
#' @param narrow_path Path to narrow-panel profile .qs (NULL to skip).
#' @param broad_path  Path to broad-panel profile .qs  (NULL to skip).
#' @param overall_path Path to overall-panel profile .qs (NULL to skip).
#' @param df          data.table with \code{gUID}, \code{GENEID},
#'   \code{aa_pos}, \code{aa_ref}, \code{aa_alt}, \code{REFCODON},
#'   \code{VARCODON}. When NULL, raw profiles are returned.
#' @return list(\$features, \$long) or NULL when no profiles exist.
## SPECIES COUNT: the overall panel spans up to 1,107 species (median 1,012 per
## position; 980 / 890 at codon level). This is NOT the 332-genome Shen et al.
## budding-yeast set -- that one backs phyloP_332.RDS and ref_phylop.R, a
## different pipeline with a different species list. Do not describe these
## features as "332-species".
load_yeast_alignment_features <- function(
  ## OVERALL ONLY, by default (2026-10-21). The narrow and broad panels were last
  ## built 2026-04-21 and exist solely as .rds; only overall was regenerated on
  ## 2026-08-11 as .qs. Because the paths below default to .qs and the reader
  ## silently falls back to .rds, the old defaults mixed August overall data with
  ## April narrow/broad data behind nothing louder than a message(). Defaulting
  ## them to NULL makes the loader return one vintage. ms_final4 already passed
  ## NULL for both, so the manuscript was never affected; everything else was.
  ##
  ## Pass a path explicitly to opt back in.
  narrow_path  = NULL,
  broad_path   = NULL,
  overall_path = "results/yeast_alignments/yeast_alignment_profiles_overall.qs",
  cache_path   = ya_cache("yeast_alignment_features.qs"),
  df           = NULL,
  force_rebuild = FALSE
) {
  ## ── Cache check ──────────────────────────────────────────────────────────────
  if (!is.null(df) && !force_rebuild && file.exists(cache_path)) {
    profile_paths <- Filter(function(p) !is.null(p) && file.exists(p),
                            list(narrow_path, broad_path, overall_path))
    cache_mtime   <- file.mtime(cache_path)
    profile_newer <- any(vapply(profile_paths,
                                function(p) file.mtime(p) > cache_mtime, logical(1)))
    if (!profile_newer) {
      message("Loading yeast alignment features from cache: ", cache_path)
      return(qs2::qs_read(cache_path))
    }
  }
  .read_profile <- function(path) {
    if (grepl("\\.qs$", path, ignore.case = TRUE)) {
      return(data.table::as.data.table(qs2::qs_read(path)))
    }
    data.table::as.data.table(readRDS(path))
  }

  ## ── Resolve which profiles exist ────────────────────────────────────────────
  panels <- list()
  if (!is.null(narrow_path) && file.exists(narrow_path)) {
    message("Loading narrow-panel profiles: ", narrow_path)
    panels[["narrow"]] <- .read_profile(narrow_path)
  } else {
    narrow_rds <- sub("\\.qs$", ".rds", narrow_path)
    if (!is.null(narrow_path) && file.exists(narrow_rds)) {
      message("Loading narrow-panel profiles from legacy RDS: ", narrow_rds)
      panels[["narrow"]] <- .read_profile(narrow_rds)
    }
  }
  if (!is.null(broad_path) && file.exists(broad_path)) {
    message("Loading broad-panel profiles: ", broad_path)
    panels[["broad"]] <- .read_profile(broad_path)
  } else {
    broad_rds <- sub("\\.qs$", ".rds", broad_path)
    if (!is.null(broad_path) && file.exists(broad_rds)) {
      message("Loading broad-panel profiles from legacy RDS: ", broad_rds)
      panels[["broad"]] <- .read_profile(broad_rds)
    }
  }
  if (!is.null(overall_path) && file.exists(overall_path)) {
    message("Loading overall-panel profiles: ", overall_path)
    panels[["overall"]] <- .read_profile(overall_path)
  } else {
    overall_rds <- sub("\\.qs$", ".rds", overall_path)
    if (!is.null(overall_path) && file.exists(overall_rds)) {
      message("Loading overall-panel profiles from legacy RDS: ", overall_rds)
      panels[["overall"]] <- .read_profile(overall_rds)
    }
  }

  ## Legacy: pre-joined TSV
  tsv_path <- "results/yeast_alignments/yeast_alignment_features.tsv"
  if (length(panels) == 0L && file.exists(tsv_path)) {
    message("Loading legacy alignment features TSV: ", tsv_path)
    feat <- data.table::fread(tsv_path)
    return(list(features = feat, long = NULL))
  }
  if (length(panels) == 0L) {
    message("No alignment profiles found. Run tools/yeast_alignments/04-06.")
    return(NULL)
  }
  if (is.null(df)) return(panels)   # raw profiles, no join

  ## ── Expand variant table: one row per (gUID × affected aa_position) ──────

  df <- data.table::as.data.table(df)
  has_proteinloc <- "PROTEINLOC" %in% names(df)

  ## Missense/nonsense: aa_pos from POSAA.delta (which(refAA != varAA))
  var_dt_mis <- df[!is.na(aa_pos) & aa_pos != "" & !is.na(GENEID),
    .(gUID,
      orf       = GENEID,
      aa_pos,
      aa_ref,
      aa_alt,
      refcodon  = if ("REFCODON" %in% names(df)) REFCODON else NA_character_,
      varcodon  = if ("VARCODON" %in% names(df)) VARCODON else NA_character_,
      from_proteinloc = FALSE)]
  var_dt_mis <- unique(var_dt_mis)

  ## Synonymous: aa_pos is empty; fall back to PROTEINLOC for the codon position
  if (has_proteinloc) {
    syn_rows <- df[(is.na(aa_pos) | aa_pos == "") & !is.na(GENEID) &
                   lengths(PROTEINLOC) > 0L, ]
    if (nrow(syn_rows) > 0L) {
      var_dt_syn <- syn_rows[, .(
        gUID             = gUID,
        orf              = GENEID,
        aa_pos           = vapply(PROTEINLOC, function(x) paste(as.integer(x), collapse = ";"), character(1L)),
        aa_ref           = if ("aa_ref" %in% names(syn_rows)) aa_ref else NA_character_,
        aa_alt           = if ("aa_alt" %in% names(syn_rows)) aa_alt else NA_character_,
        refcodon         = if ("REFCODON" %in% names(df)) REFCODON else NA_character_,
        varcodon         = if ("VARCODON" %in% names(df)) VARCODON else NA_character_,
        from_proteinloc  = TRUE
      )]
      var_dt_syn <- unique(var_dt_syn)
    } else {
      var_dt_syn <- var_dt_mis[0L]
    }
  } else {
    var_dt_syn <- var_dt_mis[0L]
  }

  var_dt <- data.table::rbindlist(list(var_dt_mis, var_dt_syn), use.names = TRUE, fill = TRUE)

  var_long <- var_dt[, {
    positions <- suppressWarnings(as.integer(strsplit(aa_pos, ";", fixed = TRUE)[[1L]]))
    refs      <- strsplit(as.character(aa_ref), ";", fixed = TRUE)[[1L]]
    alts      <- strsplit(as.character(aa_alt), ";", fixed = TRUE)[[1L]]
    n         <- max(length(positions), length(refs), length(alts))
    length(positions) <- n; length(refs) <- n; length(alts) <- n
    ## within-codon position of the change: compare REFCODON vs VARCODON
    rc <- refcodon; vc <- varcodon
    wcp <- if (!is.na(rc) && !is.na(vc) && nchar(rc) == 3L && nchar(vc) == 3L) {
      rc_split <- strsplit(rc, "")[[1L]]
      vc_split <- strsplit(vc, "")[[1L]]
      w <- which(rc_split != vc_split)
      if (length(w) == 1L) w else NA_integer_
    } else NA_integer_
    list(aa_position = positions, ref_aa = refs, alt_aa = alts,
         refcodon = rc, varcodon = vc, within_codon_pos = wcp)
  }, by = .(gUID, orf)]
  var_long <- var_long[!is.na(aa_position)]

  .AAS <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1L]]
  .NTS <- c("A", "C", "G", "T")

  ## ── Per-panel join ───────────────────────────────────────────────────────────

  all_features <- list()
  all_long     <- list()

  for (panel in names(panels)) {
    profiles <- panels[[panel]]
    sfx      <- paste0("_", panel)

    merged <- merge(var_long, profiles, by = c("orf", "aa_position"), all.x = TRUE)

    ## AA variant-specific frequencies
    freq_aa_cols <- paste0("freq_", .AAS)
    for (col in freq_aa_cols)
      if (!col %in% names(merged)) merged[, (col) := NA_real_]

    .pull_aa_freq <- function(dt, aa_col) {
      aas <- dt[[aa_col]]
      vapply(seq_len(nrow(dt)), function(i) {
        aa <- aas[i]; if (is.na(aa) || aa == "*") return(NA_real_)
        col <- paste0("freq_", aa)
        if (!col %in% names(dt)) NA_real_ else dt[[col]][i]
      }, numeric(1L))
    }
    merged[, wt_aa_freq  := .pull_aa_freq(merged, "ref_aa")]
    merged[, mut_aa_freq := .pull_aa_freq(merged, "alt_aa")]

    ## Unbiased Gini-Simpson diversity, as a depth-robust companion to aa_entropy.
    ##
    ## aa_entropy is the plug-in ML Shannon estimator over non-gap sequences, which is
    ## biased LOW by about (K-1)/(2n): a shallow column looks more conserved than it is.
    ## That bias is not cosmetic here -- stratifying variants by column gappiness, the
    ## marginal odds ratio of aa_entropy for depletion degrades from 0.53 in the
    ## best-aligned columns to 0.91 in the gappiest, so depth and signal are entangled.
    ##
    ## Gini-Simpson (the probability that two sequences drawn at random differ at this
    ## column) has an EXACTLY unbiased estimator at any n >= 2, unlike Shannon which has
    ## none at finite n:
    ##     1 - sum_i n_i(n_i - 1) / [n(n - 1)]
    ## With n_i = n * p_i this reduces to a closed form in the stored frequencies and
    ## n_species, so no realignment is needed -- it is recomputable from the existing
    ## profile objects. Undefined for n < 2.
    .fm <- as.matrix(merged[, freq_aa_cols, with = FALSE])
    .fm[is.na(.fm)] <- 0
    .sump2 <- rowSums(.fm^2)
    .nsp   <- suppressWarnings(as.numeric(merged[["n_species"]]))
    merged[, aa_simpson := {
      v <- 1 - (.nsp * .sump2 - 1) / (.nsp - 1)
      ## rowSums over an all-NA/absent profile gives sum p^2 = 0; that is a missing
      ## column, not a maximally diverse one, so blank it rather than scoring it 1.
      v[!is.finite(v) | is.na(.nsp) | .nsp < 2 | .sump2 == 0] <- NA_real_
      v
    }]

    ## NT variant-specific frequencies (from per-codon-position columns)
    nt_col_names <- c(outer(paste0("pos", 1:3, "_freq_"), .NTS, paste0))
    has_nt <- all(nt_col_names %in% names(merged))
    if (has_nt) {
      .pull_nt_freq <- function(dt, nt_col, wcp_col) {
        vapply(seq_len(nrow(dt)), function(i) {
          wcp <- dt[[wcp_col]][i]
          if (is.na(wcp) || wcp < 1L || wcp > 3L) return(NA_real_)
          nt <- dt[[nt_col]][i]; if (is.na(nt) || !nt %in% .NTS) return(NA_real_)
          col <- paste0("pos", wcp, "_freq_", nt)
          if (!col %in% names(dt)) NA_real_ else dt[[col]][i]
        }, numeric(1L))
      }
      ## ref nt: position 'within_codon_pos' of REFCODON
      merged[, ref_nt := substr(refcodon, within_codon_pos, within_codon_pos)]
      merged[, alt_nt := substr(varcodon, within_codon_pos, within_codon_pos)]
      merged[, wt_nt_freq  := .pull_nt_freq(merged, "ref_nt", "within_codon_pos")]
      merged[, mut_nt_freq := .pull_nt_freq(merged, "alt_nt", "within_codon_pos")]
    } else {
      merged[, c("wt_nt_freq", "mut_nt_freq") := NA_real_]
    }

    ## Long table: keep full profile + variant-specific columns
    long_cols <- c("gUID", "orf", "aa_position", "ref_aa", "alt_aa",
                   "wt_aa_freq", "mut_aa_freq", "gap_aa_freq", "aa_entropy",
                   "aa_simpson",
                   "wt_nt_freq", "mut_nt_freq", "gap_codon_freq", "codon_entropy",
                   "codon_simpson", "n_codon_species",
                   "n_species", freq_aa_cols,
                   if (has_nt) nt_col_names else character(0L))
    aln_long <- merged[, intersect(long_cols, names(merged)), with = FALSE]
    ## rename panel-agnostic stats to panel-suffixed in long table
    for (col in c("gap_aa_freq", "aa_entropy", "aa_simpson", "gap_codon_freq", "codon_entropy",
                  "codon_simpson", "n_codon_species",
                  "wt_aa_freq", "mut_aa_freq", "wt_nt_freq", "mut_nt_freq")) {
      if (col %in% names(aln_long))
        data.table::setnames(aln_long, col, paste0(col, sfx))
    }
    data.table::setkey(aln_long, gUID)
    all_long[[panel]] <- aln_long

    ## Features: worst-case summary per gUID
    feat <- merged[, {
      min_ent_idx <- which.min(aa_entropy)
      list(
        wt_aa_freq   = min(wt_aa_freq,  na.rm = TRUE),
        mut_aa_freq  = min(mut_aa_freq, na.rm = TRUE),
        aa_entropy   = min(aa_entropy,  na.rm = TRUE),
        ## same worst-case convention as aa_entropy: least diverse = most constrained
        aa_simpson   = min(aa_simpson,  na.rm = TRUE),
        ## effective (non-gap) depth AT the position the summary is taken from, so
        ## depth can enter a model directly instead of being proxied by gap frequency
        n_species    = if (length(min_ent_idx) > 0L) n_species[min_ent_idx[1L]] else NA_real_,
        gap_aa_freq  = if (length(min_ent_idx) > 0L) gap_aa_freq[min_ent_idx[1L]] else NA_real_,
        wt_nt_freq   = if (has_nt) min(wt_nt_freq,  na.rm = TRUE) else NA_real_,
        mut_nt_freq  = if (has_nt) min(mut_nt_freq, na.rm = TRUE) else NA_real_,
        codon_entropy = if ("codon_entropy" %in% names(merged))
                          min(codon_entropy, na.rm = TRUE) else NA_real_,
        ## min() to match codon_entropy: for a multi-codon synonymous allele the most
        ## constrained affected codon is the one that carries the constraint claim.
        codon_simpson = if ("codon_simpson" %in% names(merged))
                          min(codon_simpson, na.rm = TRUE) else NA_real_,
        n_codon_species = if ("n_codon_species" %in% names(merged))
                          min(n_codon_species, na.rm = TRUE) else NA_real_,
        gap_codon_freq = if ("gap_codon_freq" %in% names(merged) && length(min_ent_idx) > 0L)
                           gap_codon_freq[min_ent_idx[1L]] else NA_real_
      )
    }, by = gUID]

    ## Replace Inf from all-NA min()
    ## This list does double duty: Inf cleanup AND the panel-suffix rename below, so a
    ## new column omitted here silently ships without its panel suffix.
    inf_cols <- c("wt_aa_freq", "mut_aa_freq", "aa_entropy", "aa_simpson",
                  "n_species", "gap_aa_freq",
                  "wt_nt_freq", "mut_nt_freq", "codon_entropy", "codon_simpson",
                  "n_codon_species", "gap_codon_freq")
    for (col in inf_cols)
      feat[is.infinite(get(col)), (col) := NA_real_]

    ## Rename with panel suffix
    data.table::setnames(feat, inf_cols, paste0(inf_cols, sfx))
    all_features[[panel]] <- feat

    n_joined <- sum(!is.na(feat[[paste0("aa_entropy", sfx)]]))
    message(sprintf("  [%s] %d variants, %d with AA features (%.1f%%)",
                    panel, nrow(feat), n_joined,
                    100 * n_joined / max(nrow(feat), 1L)))
  }

  ## ── Merge panels ────────────────────────────────────────────────────────────

  features <- Reduce(function(a, b) merge(a, b, by = "gUID", all = TRUE),
                     all_features)

  ## Long tables: one combined table with a 'panel' column
  long <- data.table::rbindlist(
    mapply(function(dt, nm) { dt[, panel := nm]; dt },
           all_long, names(all_long), SIMPLIFY = FALSE),
    use.names = TRUE, fill = TRUE
  )

  result <- list(features = features, long = long)
  if (!is.null(df)) {
    dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
    qs2::qs_save(result, cache_path)
    message("Yeast alignment features cached: ", cache_path)
  }
  result
}
