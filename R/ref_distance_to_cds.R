# Per-variant distance-to-CDS-start computation, complementing the existing
# nearest_tss_signed_dist column. CDS-start distance is more meaningful than
# TSS distance for 5'UTR classification because yeast 5'UTRs can be very
# long (TIF-seq-derived UTRs sometimes >1 kb), so a "5'UTR variant 4 kb
# from TSS" can sit anywhere from at-start-codon to far-5'-end depending on
# the gene's actual UTR length.
#
# Convention (matches nearest_tss_signed_dist):
#   negative = upstream of CDS-start (in 5'UTR or further upstream)
#   positive = downstream of CDS-start (within CDS or 3'UTR)
#   in gene orientation (so + and - strand handled symmetrically).

#' Build a per-gene CDS-start lookup from a GFF.
#'
#' @param gff_path path to S. cerevisiae GFF3
#' @return data.frame with GENEID, gene_strand, cds_start_genomic,
#'   cds_end_genomic. cds_start_genomic is the genomic position of the
#'   first base of the CDS (5' end on coding strand: leftmost for +, rightmost for -).
load_cds_bounds <- function(gff_path = ya_extdata("saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz")) {
  if (!requireNamespace("rtracklayer", quietly = TRUE)) {
    stop("rtracklayer required for load_cds_bounds()")
  }
  gff <- rtracklayer::import.gff3(gff_path)

  # Use the existing tx_to_gene mapping logic from annotation_pc_tracker.R
  # (mRNA Parent -> gene_id) — the SGD GFF Parent IDs on CDS records point
  # to mRNA IDs, not gene IDs, so naive parsing misses ~95% of genes.
  tx_to_gene <- build_tx_to_gene_map(gff)
  bounds <- build_gene_cds_bounds(gff, tx_to_gene)

  # Pull gene strand from the gene records
  gene_rows <- gff[gff$type == "gene"]
  strand_lookup <- data.frame(
    GENEID = gene_rows$ID,
    gene_strand = as.character(BiocGenerics::strand(gene_rows)),
    stringsAsFactors = FALSE
  )
  strand_lookup <- strand_lookup[!is.na(strand_lookup$GENEID), ]

  out <- merge(as.data.frame(bounds, stringsAsFactors = FALSE),
               strand_lookup, by = "GENEID", all.x = TRUE, sort = FALSE)
  # Convert (cds_start, cds_end, strand) -> (cds_start_genomic, cds_end_genomic)
  # in gene orientation: cds_start_genomic = leftmost on + strand, rightmost on - strand
  out$cds_start_genomic <- ifelse(out$gene_strand == "+",
                                    out$cds_start, out$cds_end)
  out$cds_end_genomic   <- ifelse(out$gene_strand == "+",
                                    out$cds_end, out$cds_start)
  out <- out[!is.na(out$GENEID) & out$gene_strand %in% c("+", "-"),
             c("GENEID", "gene_strand", "cds_start_genomic", "cds_end_genomic")]
  out
}

#' Signed distance from a variant position to a gene's CDS start, in gene
#' orientation. Negative = upstream of CDS-start (in 5'UTR / promoter);
#' positive = inside CDS or further downstream.
#'
#' @param variant_pos integer
#' @param cds_start_genomic integer
#' @param gene_strand "+" or "-"
signed_dist_to_cds_start <- function(variant_pos, cds_start_genomic, gene_strand) {
  ifelse(gene_strand == "+",
         variant_pos - cds_start_genomic,
         cds_start_genomic - variant_pos)
}

#' Annotate a data.frame with `dist_to_cds_start` and `dist_to_cds_start_bin`.
#' Joins on GENEID (or nearest_GENEID if GENEID is NA, for noncoding rows).
#'
#' @param df data.frame with at least chr/pos/GENEID/nearest_GENEID
#' @param cds_bounds output of load_cds_bounds()
add_distance_to_cds_start <- function(df, cds_bounds = load_cds_bounds()) {
  # Coerce to plain data.frame so $<- and merge() behave predictably
  was_dt <- inherits(df, "data.table")
  df <- as.data.frame(df, stringsAsFactors = FALSE)

  if (!"GENEID" %in% names(df))         df$GENEID <- NA_character_
  if (!"nearest_GENEID" %in% names(df)) df$nearest_GENEID <- NA_character_

  df$.gene_for_dist <- ifelse(!is.na(df$GENEID),
                                as.character(df$GENEID),
                                as.character(df$nearest_GENEID))

  cds_bounds <- as.data.frame(cds_bounds, stringsAsFactors = FALSE)
  cds_bounds <- cds_bounds[!duplicated(cds_bounds$GENEID), ]

  m <- match(df$.gene_for_dist, cds_bounds$GENEID)
  df$cds_start_genomic <- cds_bounds$cds_start_genomic[m]
  df$gene_strand       <- cds_bounds$gene_strand[m]

  pos_num <- suppressWarnings(as.numeric(df$pos))
  df$dist_to_cds_start <- as.numeric(signed_dist_to_cds_start(
    pos_num, df$cds_start_genomic, df$gene_strand))
  df$abs_dist_to_cds_start <- abs(df$dist_to_cds_start)
  df$dist_to_cds_start_bin <- cut(df$abs_dist_to_cds_start,
    breaks = c(-1, 50, 250, 1000, Inf),
    labels = c("0-50 (Kozak/start)",
               "50-250 (mid 5'UTR/early CDS)",
               "250-1k (far 5'UTR/upstream)",
               ">1k (distal)"))

  df$.gene_for_dist <- NULL
  if (was_dt) df <- data.table::as.data.table(df)
  df
}
