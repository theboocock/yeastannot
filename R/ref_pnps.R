## stats_pnps.R
##
## Compute gene-level pN/pS from 1002-genomes variants annotated by VEP.
##
## pN = (count of nonsynonymous segregating variants) / (nonsynonymous sites)
## pS = (count of synonymous segregating variants)    / (synonymous sites)
## pN/pS ratio is the returned feature.
##
## Synonymous and nonsynonymous site counts use Nei-Gojobori (1986) counting
## over the S288C CDS — for each codon, each position contributes a fraction
## equal to (number of synonymous single-nt changes) / 3.
##
## Inputs:
##   data/yeast_population/variant_effect_output.txt  (VEP output)
##   data/yeast_population/af.txt                     (1002-genomes AF)
##   data/yeast_ref/.../orf_coding_all_*.fasta.gz     (CDS sequences)

## ── Genetic code helpers ──────────────────────────────────────────────────────

.BASES <- c("A", "C", "G", "T")

## Precompute Nei-Gojobori syn/nonsyn site fractions for all 64 sense codons.
## This lookup table replaces per-codon Biostrings::translate() calls, reducing
## ~27M translate() calls (6k genes × 500 codons × 9 alt changes) to just 64.
.NG_CODON_LUT <- local({
  codons <- do.call(paste0, expand.grid(.BASES, .BASES, .BASES, stringsAsFactors = FALSE)[, 3:1])
  gc     <- Biostrings::GENETIC_CODE          # named char vec, length 64+stop
  lut    <- vapply(codons, function(codon) {
    bases  <- strsplit(codon, "")[[1]]
    ref_aa <- gc[codon]
    if (is.na(ref_aa) || ref_aa == "*") return(c(syn_sites = 0, nonsyn_sites = 0))
    syn <- 0.0
    for (i in 1:3) {
      for (b in setdiff(.BASES, bases[i])) {
        alt        <- bases; alt[i] <- b
        alt_codon  <- paste(alt, collapse = "")
        alt_aa     <- gc[alt_codon]
        if (!is.na(alt_aa) && alt_aa == ref_aa) syn <- syn + 1/3
      }
    }
    c(syn_sites = syn, nonsyn_sites = 3.0 - syn)
  }, numeric(2))
  lut  # 2×64 matrix, colnames are codons
})

#' Compute Nei-Gojobori site counts for all codons in a CDS.
#'
#' Uses a precomputed 64-codon lookup table — O(n_codons) with no translate()
#' calls at runtime.
#'
#' @param cds_seq Character string, length multiple of 3
#' @return Named numeric: total_syn_sites, total_nonsyn_sites
.ng_cds_sites <- function(cds_seq) {
  n      <- nchar(cds_seq)
  starts <- seq(1, n - 2, by = 3)
  codons <- substr(rep(cds_seq, length(starts)), starts, starts + 2)
  valid  <- !grepl("[^ACGT]", codons) & (codons %in% colnames(.NG_CODON_LUT))
  syn    <- sum(.NG_CODON_LUT["syn_sites",    codons[valid]])
  nonsyn <- sum(.NG_CODON_LUT["nonsyn_sites", codons[valid]])
  c(total_syn_sites = syn, total_nonsyn_sites = nonsyn)
}

#' Compute expected syn/nonsyn sites per gene from CDS FASTA.
#'
#' @param cds_fasta_path Path to orf_coding_all FASTA (.gz supported)
#' @param site_cache     Path to qs cache for the site count table
#' @return data.table with columns: GENEID, syn_sites, nonsyn_sites
compute_ng_site_counts <- function(
  cds_fasta_path = ya_extdata("orf_coding_all_R64-5-1_20240529.fasta.gz"),
  site_cache     = ya_cache("ng_site_counts.qs")
) {
  if (file.exists(site_cache)) {
    message("Loading Nei-Gojobori site counts from cache: ", site_cache)
    return(qs2::qs_read(site_cache))
  }
  if (!file.exists(cds_fasta_path)) {
    message("CDS FASTA not found at: ", cds_fasta_path)
    return(NULL)
  }
  message("Computing Nei-Gojobori site counts (slow, ~10 min for full yeast CDS)...")
  cds <- Biostrings::readDNAStringSet(cds_fasta_path)
  genes <- sub(" .*", "", names(cds))

  site_list <- lapply(seq_along(cds), function(i) {
    seq_str <- as.character(cds[[i]])
    ## strip stop codon to avoid counting it
    if (nchar(seq_str) >= 3) seq_str <- substr(seq_str, 1, nchar(seq_str) - 3)
    c(GENEID = genes[i], .ng_cds_sites(seq_str))
  })

  dt <- data.table::rbindlist(lapply(site_list, function(x) {
    data.table::data.table(
      GENEID           = x["GENEID"],
      syn_sites        = as.numeric(x["total_syn_sites"]),
      nonsyn_sites     = as.numeric(x["total_nonsyn_sites"])
    )
  }))

  dir.create(dirname(site_cache), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(dt, site_cache)
  message("Saved Nei-Gojobori site counts to: ", site_cache)
  dt
}

#' Compute gene-level pN/pS from 1002-genomes VEP output.
#'
#' Classifies segregating variants as synonymous or nonsynonymous using VEP
#' consequence terms, counts per gene, normalises by Nei-Gojobori site counts,
#' and returns the pN/pS ratio.
#'
#' @param vep_summary    Optional pre-loaded per-(allele_id, Gene) VEP summary,
#'                       for example from load_yeast_variant_annotation_gene_summary();
#'                       when provided, vep_path is ignored.
#' @param vep_path       Path to variant_effect_output.txt (VEP)
#' @param af_path        Path to af.txt (1002-genomes allele frequencies)
#' @param site_counts    Output of compute_ng_site_counts(); computed if NULL
#' @param min_af         Minimum allele frequency to count a variant as
#'                       segregating (default 0; set >0 to exclude singletons)
#' @param gene_summary_cache Path to qs cache for the per-gene VEP summary
#' @param cache_path     Path to qs cache for the gene pN/pS table
#' @return data.table with columns: GENEID, n_syn, n_nonsyn, syn_sites,
#'   nonsyn_sites, pS, pN, pnps
compute_gene_pnps <- function(
  vep_summary = NULL,
  vep_path = "data/yeast_population/variant_effect_output.txt",
  af_path = "data/yeast_population/af.txt",
  site_counts = NULL,
  min_af = 0,
  gene_summary_cache = ya_cache("yeast_var_annot_gene_summary.qs"),
  cache_path = ya_cache("gene_pnps.qs")
) {
  if (file.exists(cache_path)) {
    message("Loading gene pN/pS from cache: ", cache_path)
    return(qs2::qs_read(cache_path))
  }

  ## ── VEP consequences ─────────────────────────────────────────────────────────
  .SYN_TERMS    <- c("synonymous_variant", "stop_retained_variant")
  .NONSYN_TERMS <- c("missense_variant", "stop_gained", "stop_lost",
                     "start_lost", "protein_altering_variant",
                     "inframe_insertion", "inframe_deletion")

  if (is.null(vep_summary)) {
    vep_summary <- load_yeast_variant_annotation_gene_summary(
      path = vep_path,
      gene_summary_cache = gene_summary_cache
    )
  } else {
    message("Using pre-loaded yeast variant gene summary.")
    vep_summary <- data.table::copy(data.table::as.data.table(vep_summary))
  }
  vep_summary[, consequence_class := data.table::fcase(
    grepl(paste(.SYN_TERMS,    collapse = "|"), Consequence), "syn",
    grepl(paste(.NONSYN_TERMS, collapse = "|"), Consequence), "nonsyn",
    default = NA_character_
  )]
  vep_summary <- vep_summary[!is.na(consequence_class)]

  ## ── AF filter ────────────────────────────────────────────────────────────────
  message("Loading allele frequencies...")
  af <- data.table::fread(af_path)
  af[, af_id := paste(CHROM, POS, REF, ALT, sep = ":")]
  af <- af[AF > min_af]

  vep_summary <- vep_summary[allele_id_match %in% af$af_id]

  gene_counts <- vep_summary[, .(
    n_syn    = sum(consequence_class == "syn"),
    n_nonsyn = sum(consequence_class == "nonsyn")
  ), by = .(GENEID = Gene)]

  ## ── Site counts ──────────────────────────────────────────────────────────────
  if (is.null(site_counts)) {
    site_counts <- compute_ng_site_counts()
  }

  if (is.null(site_counts)) {
    ## fallback: rough proportion (universal code average ~25.5% syn sites)
    message("Using rough syn/nonsyn site proportions (no CDS FASTA).")
    gene_counts[, syn_sites    := NA_real_]
    gene_counts[, nonsyn_sites := NA_real_]
    gene_counts[, pS           := NA_real_]
    gene_counts[, pN           := NA_real_]
    gene_counts[, pnps         := NA_real_]
    return(gene_counts)
  }

  dt <- merge(gene_counts, site_counts, by = "GENEID", all.x = TRUE)
  dt[syn_sites    <= 0, syn_sites    := NA_real_]
  dt[nonsyn_sites <= 0, nonsyn_sites := NA_real_]
  dt[, pS   := n_syn    / syn_sites]
  dt[, pN   := n_nonsyn / nonsyn_sites]
  dt[, pnps := data.table::fifelse(pS > 0, pN / pS, NA_real_)]

  dir.create(dirname(cache_path), showWarnings = FALSE, recursive = TRUE)
  qs2::qs_save(dt, cache_path)
  message("Gene pN/pS saved to: ", cache_path, " (", nrow(dt), " genes)")
  dt
}
