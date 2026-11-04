## annotation_pc_tracker.R
##
## Functions for running and organising the predictCoding() pipeline.
##
## 1. annotated_be_coding() — top-level: run predictCoding on CBE data
## 2. organize_pc()         — group by gUID, collapse/flag conflicts
## 3. find_nearest_genes()  — nearest gene for non-coding variants
## 4. combine_results()     — merge coding + non-coding into master table
## 5. report_pc() / report_noncoding() — console summaries
## 6. Accessor helpers

FLAG_COLS   <- c("GENEID", "REFAA", "VARAA", "CONSEQUENCE")
DETAIL_COLS <- c("REFCODON", "VARCODON")
ANNOT_KEEP_COLS <- c(
  "GENEID", "REFAA", "VARAA", "CONSEQUENCE",
  "REFCODON", "VARCODON",
  "POSAA.delta", "REFAA.delta", "VARAA.delta",
  "PROTEINLOC", "CDSID", "TXID", "TXNAME", "PROTEINID",
  "dubious"
)

#' Extract the first ID from a comma-separated parent field.
#' @param x Character vector or List.
#' @return Character vector.
first_parent_id <- function(x) {
  x <- scalar_character(x)
  x <- sub(",.*$", "", x)
  x[x %in% c("", "NA")] <- NA_character_
  x
}

#' Convert various S4 types to a standard character vector.
#' @param x Input vector (character, List, XStringSet, etc.)
#' @return Character vector.
scalar_character <- function(x) {
  if (methods::is(x, "XStringSet")) {
    return(as.character(x))
  }
  if (methods::is(x, "List")) {
    return(vapply(x, function(elt) {
      if (length(elt) == 0L) return(NA_character_)
      vals <- as.character(elt)
      if (length(vals) == 0L) return(NA_character_)
      vals[1]
    }, character(1)))
  }
  as.character(x)
}

#' Build a map from transcript IDs to parent Gene IDs.
#' @param gff_yeast GRanges of the yeast GFF.
#' @return Named character vector.
build_tx_to_gene_map <- function(gff_yeast) {
  tx_rows <- gff_yeast[gff_yeast$type == "mRNA"]
  stats::setNames(
    first_parent_id(tx_rows$Parent),
    scalar_character(tx_rows$ID)
  )
}

#' Compute the genomic bounds (start/end) for each gene's CDS.
#' @param gff_yeast   GRanges of the yeast GFF.
#' @param tx_to_gene Named map from build_tx_to_gene_map().
#' @return data.frame with GENEID, cds_start, cds_end.
build_gene_cds_bounds <- function(gff_yeast, tx_to_gene) {
  cds_rows <- gff_yeast[gff_yeast$type == "CDS"]
  if (length(cds_rows) == 0) {
    return(data.frame(
      GENEID = character(0),
      cds_start = integer(0),
      cds_end = integer(0),
      stringsAsFactors = FALSE
    ))
  }

  cds_df <- data.frame(
    tx_id = first_parent_id(cds_rows$Parent),
    cds_start = BiocGenerics::start(cds_rows),
    cds_end = BiocGenerics::end(cds_rows),
    stringsAsFactors = FALSE
  )
  cds_df$GENEID <- unname(tx_to_gene[cds_df$tx_id])
  cds_df <- cds_df[!is.na(cds_df$GENEID), ]
  if (nrow(cds_df) == 0) {
    return(data.frame(
      GENEID = character(0),
      cds_start = integer(0),
      cds_end = integer(0),
      stringsAsFactors = FALSE
    ))
  }

  cds_df %>%
    dplyr::group_by(GENEID) %>%
    dplyr::summarise(
      cds_start = min(cds_start, na.rm = TRUE),
      cds_end = max(cds_end, na.rm = TRUE),
      .groups = "drop"
    )
}

#' Build a GRanges of all introns in the yeast genome.
#' @param gff_yeast   GRanges of the yeast GFF.
#' @param tx_to_gene Named map from build_tx_to_gene_map().
#' @return GRanges with GENEID and intron_class mcols.
build_gene_intron_ranges <- function(gff_yeast, tx_to_gene) {
  intron_rows <- gff_yeast[gff_yeast$type %in% c("intron", "five_prime_UTR_intron")]
  if (length(intron_rows) == 0) {
    return(NULL)
  }

  intron_tx <- first_parent_id(intron_rows$Parent)
  intron_gene <- unname(tx_to_gene[intron_tx])
  keep <- !is.na(intron_gene)
  if (!any(keep)) {
    return(NULL)
  }

  intron_rows <- intron_rows[keep]
  intron_rows$GENEID <- intron_gene[keep]
  intron_rows$noncoding_class <- ifelse(
    as.character(intron_rows$type) == "five_prime_UTR_intron",
    "five_prime_UTR_intron",
    "intron"
  )
  intron_rows
}

classify_noncoding_variant <- function(pos, nearest_dist, gene_start, gene_end, gene_strand,
                                       cds_start, cds_end, intron_class,
                                       five_prime_hits = 0L, three_prime_hits = 0L) {
  if (!is.na(five_prime_hits) && five_prime_hits > 0) {
    return("five_prime_UTR")
  }
  if (!is.na(three_prime_hits) && three_prime_hits > 0) {
    return("three_prime_UTR")
  }
  if (!is.na(intron_class) && intron_class != "") {
    return(intron_class)
  }

  if (is.na(nearest_dist) || is.na(gene_start) || is.na(gene_end)) {
    return("intergenic")
  }

  within_gene <- pos >= gene_start && pos <= gene_end
  if (!within_gene && nearest_dist > 0) {
    if (is.na(gene_strand) || gene_strand == "*") {
      return("intergenic")
    }
    if (gene_strand == "+") {
      return(ifelse(pos < gene_start, "upstream", "downstream"))
    }
    return(ifelse(pos > gene_end, "upstream", "downstream"))
  }

  if (is.na(cds_start) || is.na(cds_end)) {
    return("noncoding_gene")
  }

  if (gene_strand == "+") {
    if (pos < cds_start) return("five_prime_UTR")
    if (pos > cds_end) return("three_prime_UTR")
  } else if (gene_strand == "-") {
    if (pos > cds_end) return("five_prime_UTR")
    if (pos < cds_start) return("three_prime_UTR")
  }

  "genic_noncoding"
}

#' Classify non-coding variants based on relative genomic position (Vectorized).
#'
#' @param pos             Genomic coordinate.
#' @param nearest_dist   Distance to gene body.
#' @param gene_start,gene_end,gene_strand,cds_start,cds_end Genomic bounds.
#' @param intron_class   Class from intron GRanges.
#' @param five_prime_hits,three_prime_hits Overlap counts.
#' @return Character vector of classes (promoter, intron, 5' UTR, etc.).
classify_noncoding_variants_vec <- function(pos, nearest_dist, gene_start, gene_end, gene_strand,
                                             cds_start, cds_end, intron_class,
                                             five_prime_hits = 0L, three_prime_hits = 0L) {
  outside_gene <- (is.na(gene_start) | is.na(gene_end) | pos < gene_start | pos > gene_end) &
                  !is.na(nearest_dist) & nearest_dist > 0
  dplyr::case_when(
    !is.na(five_prime_hits)  & five_prime_hits  > 0              ~ "five_prime_UTR",
    !is.na(three_prime_hits) & three_prime_hits > 0              ~ "three_prime_UTR",
    !is.na(intron_class)     & intron_class     != ""            ~ intron_class,
    is.na(nearest_dist) | is.na(gene_start) | is.na(gene_end)   ~ "intergenic",
    outside_gene & (is.na(gene_strand) | gene_strand == "*")     ~ "intergenic",
    outside_gene & gene_strand == "+" & pos < gene_start         ~ "upstream",
    outside_gene & gene_strand == "+"                            ~ "downstream",
    outside_gene & gene_strand == "-" & pos > gene_end           ~ "upstream",
    outside_gene & gene_strand == "-"                            ~ "downstream",
    outside_gene                                                  ~ "intergenic",
    is.na(cds_start) | is.na(cds_end)                           ~ "noncoding_gene",
    gene_strand == "+" & pos < cds_start                         ~ "five_prime_UTR",
    gene_strand == "+" & pos > cds_end                           ~ "three_prime_UTR",
    gene_strand == "-" & pos > cds_end                           ~ "five_prime_UTR",
    gene_strand == "-" & pos < cds_start                         ~ "three_prime_UTR",
    TRUE                                                          ~ "genic_noncoding"
  )
}

build_promoter_ranges <- function(gene_gr, upstream_bp = 500L) {
  starts <- BiocGenerics::start(gene_gr)
  ends <- BiocGenerics::end(gene_gr)
  strands <- as.character(BiocGenerics::strand(gene_gr))

  prom_start <- ifelse(strands == "+", pmax(1L, starts - upstream_bp), ends)
  prom_end <- ifelse(strands == "+", starts, ends + upstream_bp)

  GenomicRanges::GRanges(
    seqnames = GenomeInfoDb::seqnames(gene_gr),
    ranges = IRanges::IRanges(start = prom_start, end = prom_end),
    strand = BiocGenerics::strand(gene_gr),
    GENEID = names(gene_gr)
  )
}

#' Build a GRanges of imputed UTR regions.
#'
#' @param gene_gr       GRanges of genes.
#' @param cds_bounds    data.frame from build_gene_cds_bounds().
#' @param explicit_utrs Optional existing UTR ranges to supplement.
#' @return List with $five_prime and $three_prime GRanges.
build_imputed_utr_ranges <- function(gene_gr, cds_bounds, explicit_utrs) {
  if (is.null(explicit_utrs) || is.null(cds_bounds) || nrow(cds_bounds) == 0L) {
    return(list(five_prime = NULL, three_prime = NULL))
  }

  explicit_five <- explicit_utrs$five_prime
  explicit_three <- explicit_utrs$three_prime
  if (is.null(explicit_five) || is.null(explicit_three) ||
      length(explicit_five) == 0L || length(explicit_three) == 0L) {
    return(list(five_prime = NULL, three_prime = NULL))
  }

  mean_5utr_len <- as.integer(round(mean(BiocGenerics::width(explicit_five))))
  mean_3utr_len <- as.integer(round(mean(BiocGenerics::width(explicit_three))))
  if (is.na(mean_5utr_len) || is.na(mean_3utr_len) || mean_5utr_len <= 0L || mean_3utr_len <= 0L) {
    return(list(five_prime = NULL, three_prime = NULL))
  }

  genes_with_any_utr <- unique(c(
    scalar_character(S4Vectors::mcols(explicit_five)$GENEID),
    scalar_character(S4Vectors::mcols(explicit_three)$GENEID)
  ))
  genes_with_any_utr <- genes_with_any_utr[!is.na(genes_with_any_utr)]

  gene_meta <- data.frame(
    GENEID = names(gene_gr),
    seqnames = as.character(GenomeInfoDb::seqnames(gene_gr)),
    strand = as.character(BiocGenerics::strand(gene_gr)),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::left_join(cds_bounds, by = "GENEID") %>%
    dplyr::filter(!is.na(cds_start), !is.na(cds_end), !GENEID %in% genes_with_any_utr)

  if (nrow(gene_meta) == 0L) {
    return(list(five_prime = NULL, three_prime = NULL))
  }

  five_df <- gene_meta %>%
    dplyr::transmute(
      seqnames = seqnames,
      start = dplyr::if_else(strand == "+", pmax(1L, cds_start - mean_5utr_len), cds_end + 1L),
      end = dplyr::if_else(strand == "+", cds_start - 1L, cds_end + mean_5utr_len),
      strand = strand,
      GENEID = GENEID,
      tx_id = NA_character_,
      utr_id = paste0(GENEID, "_imputed_5utr"),
      utr_type = "five_prime_UTR",
      utr_source = "imputed_mean_length"
    ) %>%
    dplyr::filter(end >= start)

  three_df <- gene_meta %>%
    dplyr::transmute(
      seqnames = seqnames,
      start = dplyr::if_else(strand == "+", cds_end + 1L, pmax(1L, cds_start - mean_3utr_len)),
      end = dplyr::if_else(strand == "+", cds_end + mean_3utr_len, cds_start - 1L),
      strand = strand,
      GENEID = GENEID,
      tx_id = NA_character_,
      utr_id = paste0(GENEID, "_imputed_3utr"),
      utr_type = "three_prime_UTR",
      utr_source = "imputed_mean_length"
    ) %>%
    dplyr::filter(end >= start)

  to_gr <- function(df) {
    if (nrow(df) == 0L) return(NULL)
    GenomicRanges::GRanges(
      seqnames = df$seqnames,
      ranges = IRanges::IRanges(start = df$start, end = df$end),
      strand = df$strand,
      GENEID = df$GENEID,
      tx_id = df$tx_id,
      utr_id = df$utr_id,
      utr_type = df$utr_type,
      utr_source = df$utr_source
    )
  }

  list(
    five_prime = to_gr(five_df),
    three_prime = to_gr(three_df)
  )
}

summarise_noncoding_targets <- function(targets_long) {
  if (is.null(targets_long) || nrow(targets_long) == 0) {
    return(NULL)
  }

  targets_long %>%
    dplyr::group_by(gUID) %>%
    dplyr::summarise(
      n_candidate_genes = dplyr::n_distinct(candidate_GENEID),
      n_overlapping_genes = sum(overlaps_gene %in% TRUE, na.rm = TRUE),
      n_promoter_candidate_genes = sum(promoter_candidate %in% TRUE, na.rm = TRUE),
      n_five_prime_utr_genes = sum(n_five_prime_utr_hits > 0, na.rm = TRUE),
      n_three_prime_utr_genes = sum(n_three_prime_utr_hits > 0, na.rm = TRUE),
      has_multiple_candidates = n_candidate_genes > 1,
      .groups = "drop"
    )
}


# ── 1. annotated_be_coding ────────────────────────────────────────────────────

#' Run the full predictCoding annotation pipeline on CBE variant data.
#'
#' Builds a GRanges from cbe_data_in, calls predictCoding(), resolves
#' conflicts via organize_pc(), finds nearest genes for non-coding variants,
#' and returns a merged master data frame via combine_results().
#'
#' @param cbe_data_in  CBE variant data frame (requires chr, pos, REF, ALT,
#'                     gUID, eUID, guide columns)
#' @return data.frame with coding annotations and non-coding nearest genes merged in
annotated_be_coding <- function(cbe_data_in, reference = NULL, assignment = c("cds", "gene")) {
  assignment <- match.arg(assignment)
  .t <- function(msg) message(sprintf("[annotated_be_coding] %s  (%.1fs)", msg, proc.time()[["elapsed"]]))
  t0 <- proc.time()[["elapsed"]]

  ## REFERENCE COMES FROM THE PACKAGE, NOT THE CALLER'S WORKING DIRECTORY.
  ## This used to import.gff3("data/yeast_ref/...") and, if the TxDb was absent,
  ## saveDb() one into whoever called it. Both resolve relative to getwd(), so the
  ## function could only run from the pipeline repo, and its failure mode from
  ## anywhere else was to silently grow a data/ tree there. yeast_reference()
  ## reads inst/extdata and never writes.
  if (is.null(reference)) reference <- yeast_reference()
  sacCer3   <- reference$genome
  gff_yeast <- reference$gff
  txdb      <- reference$txdb
  .t(sprintf("reference: %s", reference$release))
  gene_alias_map <- data.frame(
    GENEID     = scalar_character(gff_yeast$ID),
    gene_field = scalar_character(gff_yeast$gene),
    name_field = scalar_character(gff_yeast$Name),
    type       = scalar_character(gff_yeast$type),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(type == "gene", !is.na(GENEID)) %>%
    dplyr::mutate(
      ALIAS = dplyr::if_else(
        !is.na(gene_field) & gene_field != "",
        gene_field,
        name_field
      )
    ) %>%
    dplyr::select(GENEID, ALIAS) %>%
    dplyr::distinct(GENEID, .keep_all = TRUE)

  dubious_genes <- unique(gff_yeast$ID[
    !is.na(gff_yeast$orf_classification) &
    gff_yeast$orf_classification == "Dubious" &
    gff_yeast$type == "gene"
  ])

  .t(sprintf("building GRanges from %d variants...", nrow(cbe_data_in)))
  gr <- GenomicRanges::GRanges(
    seqnames = cbe_data_in$chr,
    ranges   = IRanges::IRanges(start = cbe_data_in$pos, width = nchar(cbe_data_in$ALT)),
    strand   = "+"
  )
  gr$REF <- Biostrings::DNAStringSet(cbe_data_in$REF)
  gr$ALT <- Biostrings::DNAStringSet(cbe_data_in$ALT)
  S4Vectors::mcols(gr)$gUID  <- cbe_data_in$gUID
  S4Vectors::mcols(gr)$eUID  <- cbe_data_in$eUID
  S4Vectors::mcols(gr)$guide <- cbe_data_in$guide

  .t("running predictCoding()...")
  GenomeInfoDb::seqlevels(gr) <- union(GenomeInfoDb::seqlevels(gr), GenomeInfoDb::seqlevels(txdb))
  pCs <- suppressWarnings(
    VariantAnnotation::predictCoding(gr, txdb, varAllele = gr$ALT,
                                     seqSource = sacCer3, ignore.strand = TRUE)
  )
  .t(sprintf("predictCoding done (%d results)", length(pCs)))

  .t("computing AA diffs...")
  refAA <- strsplit(scalar_character(pCs$REFAA), "", fixed = TRUE)
  varAA <- strsplit(scalar_character(pCs$VARAA), "", fixed = TRUE)
  pdiff <- mapply(function(x, y) which(x != y), refAA, varAA, SIMPLIFY = FALSE)

  protloc_first <- vapply(pCs$PROTEINLOC, `[[`, integer(1), 1L)
  pCs$PROTEINLOC <- as.list(pCs$PROTEINLOC)
  pCs$POSAA.delta <- mapply(function(loc, d) loc + d - 1L, protloc_first, pdiff, SIMPLIFY = FALSE)
  pCs$REFAA.delta <- mapply(function(x, y) x[y], refAA, pdiff, SIMPLIFY = FALSE)
  pCs$VARAA.delta <- mapply(function(x, y) x[y], varAA, pdiff, SIMPLIFY = FALSE)

  ptcs <- vapply(pCs$VARAA.delta, function(x) any(grepl("\\*", x)), logical(1))
  pCs$CONSEQUENCE <- scalar_character(pCs$CONSEQUENCE)
  pCs$CONSEQUENCE[ptcs] <- "stop_gained"

  # stop→stop variants (VARAA.delta empty + REFAA contains only a stop codon)
  # are left labelled "synonymous" (the predictCoding default). Manuscript
  # framing lumps them with synonymous since neither changes the protein.
  # Earlier versions of this file relabelled them as "stop_retained" — that
  # relabel is intentionally removed; revert by reinstating the block here
  # if a downstream analysis needs the separate category.
  pCs$dubious <- scalar_character(S4Vectors::mcols(pCs)$GENEID) %in% dubious_genes

  .t("organizing predictCoding results...")
  results <- organize_pc(pCs)
  .t("loading yeast UTRs...")
  yeast_utrs <- load_yeast_utrs()
  .t("finding nearest genes for non-coding variants...")
  noncoding_result <- find_nearest_genes(gr, pCs, txdb, gff_yeast = gff_yeast, yeast_utrs = yeast_utrs,
                                      assignment = assignment)
  nearest <- if (is.null(noncoding_result)) NULL else noncoding_result$nearest
  targets_long <- if (is.null(noncoding_result)) NULL else noncoding_result$targets_long
  if (is.null(nearest)) {
    .t("nearest_GENEID check: no non-coding variants returned from find_nearest_genes()")
  } else {
    .t(sprintf("nearest_GENEID check: %d/%d non-coding rows have nearest_GENEID set",
               sum(!is.na(nearest$GENEID)), nrow(nearest)))
  }
  if (!is.null(targets_long)) {
    targets_long <- targets_long %>%
      dplyr::left_join(
        gene_alias_map %>% dplyr::rename(candidate_GENEID = GENEID, candidate_ALIAS = ALIAS),
        by = "candidate_GENEID"
      )
  }
  df      <- combine_results(results, pc = pCs, cbe_data_in = cbe_data_in, nearest = nearest)
  for (nm in c("n_candidate_genes", "n_overlapping_genes", "n_promoter_candidate_genes",
               "n_five_prime_utr_genes", "n_three_prime_utr_genes",
               "has_multiple_candidates")) {
    if (!nm %in% names(df)) {
      df[[nm]] <- NA
    }
  }
  ## THE JOIN KEYS NEED THE SAME GUARD, and as character rather than logical NA.
  ## GENEID only exists if predictCoding() returned something, and nearest_GENEID
  ## only if there were noncoding variants. An input that is entirely one or the
  ## other therefore reaches the gene_alias_map joins below missing a key column,
  ## and dplyr errors with "Join columns in `x` must be present in the data".
  ##
  ## This never fired in the screen, where every batch contains both kinds. It
  ## fires immediately on a promoter-only or ncRNA-only variant set, which is
  ## exactly what annotate_variants() now makes possible.
  for (nm in c("GENEID", "nearest_GENEID")) {
    if (!nm %in% names(df)) df[[nm]] <- NA_character_
  }
  target_summary <- summarise_noncoding_targets(targets_long)
  if (!is.null(target_summary)) {
    df <- df %>%
      dplyr::select(-dplyr::any_of(names(target_summary)[names(target_summary) != "gUID"])) %>%
      dplyr::left_join(target_summary, by = "gUID")
  }
  df <- df %>%
    dplyr::left_join(gene_alias_map, by = "GENEID") %>%
    dplyr::left_join(
      gene_alias_map %>% dplyr::rename(nearest_GENEID = GENEID, nearest_ALIAS = ALIAS),
      by = "nearest_GENEID"
    ) %>%
    dplyr::mutate(
      ALIAS = dplyr::coalesce(ALIAS, nearest_ALIAS),
      n_candidate_genes = dplyr::if_else(is.na(n_candidate_genes), 0L, as.integer(n_candidate_genes)),
      n_overlapping_genes = dplyr::if_else(is.na(n_overlapping_genes), 0L, as.integer(n_overlapping_genes)),
      n_promoter_candidate_genes = dplyr::if_else(is.na(n_promoter_candidate_genes), 0L, as.integer(n_promoter_candidate_genes)),
      n_five_prime_utr_genes = dplyr::if_else(is.na(n_five_prime_utr_genes), 0L, as.integer(n_five_prime_utr_genes)),
      n_three_prime_utr_genes = dplyr::if_else(is.na(n_three_prime_utr_genes), 0L, as.integer(n_three_prime_utr_genes)),
      has_multiple_candidates = dplyr::if_else(is.na(has_multiple_candidates), FALSE, has_multiple_candidates)
    ) %>%
    dplyr::select(-dplyr::any_of("nearest_ALIAS"))
  .t(sprintf("done — total %.1fs", proc.time()[["elapsed"]] - t0))
  ## THE CODING COLUMNS ARE PART OF THE CONTRACT EVEN WHEN NOTHING IS CODING.
  ## REFCODON, VARCODON, the three *.delta list-columns and PROTEINLOC only exist
  ## if predictCoding() returned rows. An all-noncoding input -- a promoter set, an
  ## ncRNA set, a single intergenic variant -- produces none, and the assertion
  ## below then rejects a result that is perfectly correct.
  ##
  ## Filling rather than relaxing: downstream code selects these columns
  ## unconditionally, so they must be present and correctly typed (character for
  ## the codons, list for the deltas and PROTEINLOC) rather than simply allowed to
  ## be absent. An all-NA column keeps every consumer working; a missing one does
  ## not.
  for (nm in c("REFCODON", "VARCODON"))
    if (!nm %in% names(df)) df[[nm]] <- NA_character_
  for (nm in c("POSAA.delta", "REFAA.delta", "VARAA.delta", "PROTEINLOC"))
    if (!nm %in% names(df)) df[[nm]] <- vector("list", nrow(df))

  required_out <- c("GENEID", "CONSEQUENCE", "REFCODON", "VARCODON",
                    "POSAA.delta", "REFAA.delta", "VARAA.delta", "PROTEINLOC")
  missing_out  <- setdiff(required_out, names(df))
  if (length(missing_out) > 0L)
    stop("annotated_be_coding: output df is missing required columns: ",
         paste(missing_out, collapse = ", "))
  list(df = df, conflict_raw = results$conflicts, noncoding_targets_long = targets_long)
}


# ── 2. organize_pc ────────────────────────────────────────────────────────────

#' Organise a single predictCoding GRanges.
#' Groups by gUID; collapses identical rows, flags conflicts in
#' GENEID / REFAA / VARAA / CONSEQUENCE.
#'
#' @param pc  predictCoding() GRanges object
#' @return list with $matches, $conflicts, $combined (one row per gUID)
organize_pc <- function(pc) {

  dt <- data.table::as.data.table(S4Vectors::mcols(pc))
  if (nrow(dt) == 0L || !"gUID" %in% names(dt)) {
    empty <- data.table::data.table(gUID = character(0))
    return(list(matches = empty, conflicts = empty, combined = empty))
  }
  required <- c("GENEID", "CONSEQUENCE", "REFCODON", "VARCODON", "PROTEINLOC")
  missing  <- setdiff(required, names(dt))
  if (length(missing) > 0L)
    stop("organize_pc: columns dropped by S4→data.table conversion: ",
         paste(missing, collapse = ", "))

  char_cols <- c("gUID", FLAG_COLS, DETAIL_COLS)
  for (col in intersect(char_cols, names(dt))) {
    data.table::set(dt, j = col, value = as.character(dt[[col]]))
  }
  if ("dubious" %in% names(dt)) {
    data.table::set(dt, j = "dubious", value = as.logical(dt[["dubious"]]))
  }
  dt[, use_for_conflict := TRUE]
  if ("dubious" %in% names(dt)) {
    dt[, use_for_conflict := if (any(!dubious %in% TRUE)) !dubious %in% TRUE else TRUE, by = gUID]
  }

  flag_cols <- FLAG_COLS
  guid_summary <- dt[use_for_conflict %in% TRUE, {
    conflict_fields <- flag_cols[sapply(flag_cols, function(f) data.table::uniqueN(.SD[[f]]) > 1)]
    .(
      n_rows          = .N,
      conflict_fields = if (length(conflict_fields)) paste(conflict_fields, collapse = ", ")
                        else NA_character_
    )
  }, by = gUID, .SDcols = flag_cols]

  match_guids    <- guid_summary[is.na(conflict_fields), gUID]
  conflict_guids <- guid_summary[!is.na(conflict_fields), gUID]

  keep_cols  <- c("gUID", intersect(ANNOT_KEEP_COLS, names(dt)))
  matched_dt <- dt[gUID %in% match_guids & use_for_conflict %in% TRUE, ..keep_cols][, .SD[1L], by = gUID]

  conflict_dt <- NULL
  if (length(conflict_guids) > 0) {
    conflict_dt <- dt[gUID %in% conflict_guids & use_for_conflict %in% TRUE, ..keep_cols]
    conflict_dt <- conflict_dt[guid_summary[, .(gUID, conflict_fields)],
                               on = "gUID", nomatch = 0]
    data.table::setorder(conflict_dt, gUID)
  }

  matched_rep <- data.table::copy(matched_dt)
  matched_rep[, `:=`(conflict_status = "none", conflict_fields = NA_character_)]

  conflict_rep <- NULL
  if (!is.null(conflict_dt)) {
    consequence_rank <- c(stop_gained = 1L, nonsynonymous = 2L, noncoding = 3L, synonymous = 4L)
    conflict_rep <- conflict_dt[, {
      ranks <- consequence_rank[CONSEQUENCE]
      ranks[is.na(ranks)] <- max(consequence_rank) + 1L
      dubious_rank <- if ("dubious" %in% names(.SD)) as.integer(.SD$dubious %in% TRUE) else rep.int(0L, .N)
      .SD[order(dubious_rank, ranks)][1L]
    }, by = gUID]
    conflict_rep[, conflict_status := "conflict"]
  }

  combined_dt <- data.table::rbindlist(
    list(matched_rep, conflict_rep),
    use.names = TRUE, fill = TRUE
  )
  data.table::setorder(combined_dt, gUID)

  list(matches = matched_dt, conflicts = conflict_dt, combined = combined_dt)
}


#' Gene bodies to measure distance against, with UTRs excluded.
#'
#' The SGD `gene` feature already contains the annotated UTRs: 0 of 9,723 intervals
#' of either kind fall outside their gene's span. So under the old `"gene"` rule the
#' 5,211 genes with an annotated UTR competed for a nearby variant *with* that UTR
#' included, while the 1,402 genes whose UTR is imputed competed on bare ORF and had
#' a constant-width interval pasted on afterwards. That asymmetry is not biology, it
#' is an artifact of which genes SGD happens to have UTR evidence for.
#'
#' This removes it by shrinking every gene that has a CDS down to that CDS, so a UTR
#' decides what a position is *called*, never which gene it is *near*. Loci with no
#' CDS, which is every ncRNA gene including SCR1, keep their full span and can
#' therefore only gain variants under this rule, never lose them.
#'
#' @param gene_gr    GRanges of genes; names are GENEIDs.
#' @param cds_bounds data.frame from build_gene_cds_bounds().
#' @return GRanges with the same names, order and seqinfo as `gene_gr`.
#' @export
build_assignment_bodies <- function(gene_gr, cds_bounds) {
  out <- gene_gr
  if (is.null(cds_bounds) || nrow(cds_bounds) == 0L) return(out)
  i  <- match(cds_bounds$GENEID, names(out))
  ok <- !is.na(i) & !is.na(cds_bounds$cds_start) & !is.na(cds_bounds$cds_end)
  if (!any(ok)) return(out)
  ## widen-then-narrow: setting start above the current end (or end below start)
  ## in one step errors, so both bounds move together via replacement ranges
  IRanges::ranges(out)[i[ok]] <- IRanges::IRanges(
    start = as.integer(cds_bounds$cds_start[ok]),
    end   = as.integer(cds_bounds$cds_end[ok])
  )
  out
}


# ── 2. find_nearest_genes ─────────────────────────────────────────────────────

#' Find nearest gene for variants with no predictCoding prediction.
#'
#' @param gr        GRanges from your VCF (must have gUID in mcols)
#' @param pc        predictCoding() GRanges (same gUID column)
#' @param txdb      A TxDb object
#' @param n_nearest Number of nearest genes per variant (default 1)
#' @return data.table with non-coding variants + nearest GENEID + distance
## promoter_upstream_bp matches the 250 bp cut that splits promoter from
## upstream_distal in noncoding_subset. It was 500, which agreed with nothing:
## the flag it sets (promoter_candidate) is read by no analysis, so the two
## windows had drifted apart unnoticed.
#' @param assignment Which bodies to measure distance against. `"cds"` (default)
#'   excludes UTRs, see build_assignment_bodies(). `"gene"` is the pre-2026-10-21
#'   behaviour, kept so the shipped manuscript numbers stay reproducible.
find_nearest_genes <- function(gr, pc, txdb, gff_yeast, yeast_utrs = NULL, promoter_upstream_bp = 250L, n_nearest = 1,
                               assignment = c("cds", "gene")) {
  assignment <- match.arg(assignment)
  .t <- function(msg) message(sprintf("  [find_nearest_genes] %s  (%.1fs)", msg, proc.time()[["elapsed"]]))

  pc_guids     <- unique(as.character(S4Vectors::mcols(pc)$gUID))
  vcf_guids    <- as.character(S4Vectors::mcols(gr)$gUID)
  noncoding_gr <- gr[!vcf_guids %in% pc_guids]

  if (length(noncoding_gr) == 0) {
    message("No non-coding variants found — all variants returned a prediction.")
    return(NULL)
  }
  message(sprintf("%d non-coding variants identified.", length(noncoding_gr)))

  .t("extracting gene ranges and building reference tables...")
  gene_gr <- GenomicFeatures::genes(txdb)
  GenomeInfoDb::seqlevelsStyle(noncoding_gr) <- GenomeInfoDb::seqlevelsStyle(gene_gr)[1]
  tx_to_gene <- build_tx_to_gene_map(gff_yeast)
  cds_bounds <- build_gene_cds_bounds(gff_yeast, tx_to_gene)
  intron_gr  <- build_gene_intron_ranges(gff_yeast, tx_to_gene)
  promoter_gr <- build_promoter_ranges(gene_gr, upstream_bp = promoter_upstream_bp)
  imputed_utrs <- build_imputed_utr_ranges(gene_gr, cds_bounds, yeast_utrs)
  five_utr_gr <- if (!is.null(yeast_utrs)) c(yeast_utrs$five_prime, imputed_utrs$five_prime) else imputed_utrs$five_prime
  three_utr_gr <- if (!is.null(yeast_utrs)) c(yeast_utrs$three_prime, imputed_utrs$three_prime) else imputed_utrs$three_prime

  ## ASSIGNMENT BODIES ARE NOT THE GEOMETRY. Distance is measured against
  ## `assign_gr`, which under the default "cds" rule has every CDS-bearing gene
  ## shrunk to its CDS. Everything downstream (gene_start, gene_end, the
  ## upstream/downstream call) still uses the TRUE gene span from `gene_meta`
  ## below, so the only thing that changes is which gene a variant is attributed
  ## to, not where it is judged to sit relative to that gene.
  assign_gr <- if (assignment == "cds") build_assignment_bodies(gene_gr, cds_bounds) else gene_gr
  .t(sprintf("distanceToNearest (assignment = %s)...", assignment))
  hits <- GenomicRanges::distanceToNearest(noncoding_gr, assign_gr, select = "all", ignore.strand = TRUE)

  hits_dt <- data.table::data.table(
    gUID     = as.character(S4Vectors::mcols(noncoding_gr)$gUID)[S4Vectors::queryHits(hits)],
    pc_grange = as.character(GenomicRanges::granges(noncoding_gr))[S4Vectors::queryHits(hits)],
    GENEID   = names(assign_gr)[S4Vectors::subjectHits(hits)],
    distance = S4Vectors::mcols(hits)$distance
  )
  all_dt <- data.table::data.table(
    gUID      = as.character(S4Vectors::mcols(noncoding_gr)$gUID),
    pc_grange = as.character(GenomicRanges::granges(noncoding_gr)),
    chr = as.character(GenomeInfoDb::seqnames(noncoding_gr)),
    pos = BiocGenerics::start(noncoding_gr)
  )
  result <- hits_dt[all_dt, on = .(gUID, pc_grange)]
  data.table::setorder(result, gUID, distance)
  result <- result[, .SD[1L], by = gUID]

  gene_meta <- data.frame(
    GENEID = names(gene_gr),
    gene_start = BiocGenerics::start(gene_gr),
    gene_end = BiocGenerics::end(gene_gr),
    gene_strand = as.character(BiocGenerics::strand(gene_gr)),
    stringsAsFactors = FALSE
  )
  result <- result %>%
    dplyr::left_join(gene_meta, by = "GENEID") %>%
    dplyr::left_join(cds_bounds, by = "GENEID")

  .t("overlap/UTR/intron hits...")
  intron_hits <- NULL
  if (!is.null(intron_gr)) {
    intron_ov <- GenomicRanges::findOverlaps(noncoding_gr, intron_gr, ignore.strand = TRUE)
    if (length(intron_ov) > 0) {
      intron_hits <- data.frame(
        gUID = as.character(S4Vectors::mcols(noncoding_gr)$gUID)[S4Vectors::queryHits(intron_ov)],
        GENEID = as.character(intron_gr$GENEID)[S4Vectors::subjectHits(intron_ov)],
        intron_class = as.character(intron_gr$noncoding_class)[S4Vectors::subjectHits(intron_ov)],
        stringsAsFactors = FALSE
      ) %>%
        dplyr::distinct(gUID, GENEID, .keep_all = TRUE)
    }
  }
  if (!is.null(intron_hits)) {
    result <- result %>% dplyr::left_join(intron_hits, by = c("gUID", "GENEID"))
  } else {
    result$intron_class <- NA_character_
  }

  five_utr_hits <- NULL
  if (!is.null(five_utr_gr)) {
    five_utr_ov <- GenomicRanges::findOverlaps(noncoding_gr, five_utr_gr, ignore.strand = TRUE)
    if (length(five_utr_ov) > 0) {
      ## PROVENANCE TRAVELS WITH THE HIT. 1,402 of 6,613 genes have no annotated
      ## UTR and get a constant-width interval pasted at the CDS boundary (199 bp
      ## at the 5' end, 241 bp at the 3'). Without this column a measured UTR and
      ## a fixed window are indistinguishable downstream, and five_prime_UTR is the
      ## largest noncoding class. "annotated" wins a tie: a real interval covering
      ## the site is better evidence than an imputed one also covering it.
      five_utr_hits <- data.frame(
        gUID = as.character(S4Vectors::mcols(noncoding_gr)$gUID)[S4Vectors::queryHits(five_utr_ov)],
        GENEID = as.character(five_utr_gr$GENEID)[S4Vectors::subjectHits(five_utr_ov)],
        .src = as.character(five_utr_gr$utr_source)[S4Vectors::subjectHits(five_utr_ov)],
        n_five_prime_utr_hits = 1L,
        stringsAsFactors = FALSE
      ) %>%
        dplyr::group_by(gUID, GENEID) %>%
        dplyr::summarise(n_five_prime_utr_hits = dplyr::n(),
                         five_prime_utr_source = dplyr::if_else(
                           any(.src != "imputed_mean_length", na.rm = TRUE),
                           "annotated", "imputed"),
                         .groups = "drop")
    }
  }
  if (!is.null(five_utr_hits)) {
    result <- result %>% dplyr::left_join(five_utr_hits, by = c("gUID", "GENEID"))
  } else {
    result$n_five_prime_utr_hits <- 0L
    result$five_prime_utr_source <- NA_character_
  }

  three_utr_hits <- NULL
  if (!is.null(three_utr_gr)) {
    three_utr_ov <- GenomicRanges::findOverlaps(noncoding_gr, three_utr_gr, ignore.strand = TRUE)
    if (length(three_utr_ov) > 0) {
      three_utr_hits <- data.frame(
        gUID = as.character(S4Vectors::mcols(noncoding_gr)$gUID)[S4Vectors::queryHits(three_utr_ov)],
        GENEID = as.character(three_utr_gr$GENEID)[S4Vectors::subjectHits(three_utr_ov)],
        .src = as.character(three_utr_gr$utr_source)[S4Vectors::subjectHits(three_utr_ov)],
        n_three_prime_utr_hits = 1L,
        stringsAsFactors = FALSE
      ) %>%
        dplyr::group_by(gUID, GENEID) %>%
        dplyr::summarise(n_three_prime_utr_hits = dplyr::n(),
                         three_prime_utr_source = dplyr::if_else(
                           any(.src != "imputed_mean_length", na.rm = TRUE),
                           "annotated", "imputed"),
                         .groups = "drop")
    }
  }
  if (!is.null(three_utr_hits)) {
    result <- result %>% dplyr::left_join(three_utr_hits, by = c("gUID", "GENEID"))
  } else {
    result$n_three_prime_utr_hits <- 0L
    result$three_prime_utr_source <- NA_character_
  }

  result$n_five_prime_utr_hits[is.na(result$n_five_prime_utr_hits)] <- 0L
  result$n_three_prime_utr_hits[is.na(result$n_three_prime_utr_hits)] <- 0L

  .t("classifying nearest_result noncoding variants (vectorized)...")
  nearest_result <- result %>%
    dplyr::mutate(
      nearest_tss = dplyr::case_when(
        gene_strand == "+" ~ gene_start,
        gene_strand == "-" ~ gene_end,
        TRUE ~ NA_real_
      ),
      nearest_tss_signed_dist = dplyr::case_when(
        gene_strand == "+" ~ pos - nearest_tss,
        gene_strand == "-" ~ nearest_tss - pos,
        TRUE ~ NA_real_
      ),
      nearest_tss_dist = abs(nearest_tss_signed_dist),
      noncoding_class = classify_noncoding_variants_vec(
        pos            = pos,
        nearest_dist   = distance,
        gene_start     = gene_start,
        gene_end       = gene_end,
        gene_strand    = gene_strand,
        cds_start      = cds_start,
        cds_end        = cds_end,
        intron_class   = intron_class,
        five_prime_hits  = n_five_prime_utr_hits,
        three_prime_hits = n_three_prime_utr_hits
      )
    )

  ## five_prime_UTR_intron IS NOT A CLASS. It carried 5 variants of 66,385 in the
  ## shipped table, which is a rounding error reported as a category and a row in
  ## every per-class table. It is an intron, and it is folded into one. The GFF
  ## distinction is kept upstream in build_gene_intron_ranges() for anyone who
  ## wants it; it just stops being a reporting bucket.
  result$noncoding_class[result$noncoding_class %in% "five_prime_UTR_intron"] <- "intron"

  ## One resolved provenance column, picked by the class the variant actually got.
  ## NA for everything that is not a UTR call, so a downstream table can filter on
  ## it without first having to know the class.
  result$utr_source <- dplyr::case_when(
    result$noncoding_class == "five_prime_UTR"  ~ result$five_prime_utr_source,
    result$noncoding_class == "three_prime_UTR" ~ result$three_prime_utr_source,
    TRUE                                        ~ NA_character_
  )

  overlap_hits <- GenomicRanges::findOverlaps(noncoding_gr, gene_gr, ignore.strand = TRUE)
  overlap_dt <- if (length(overlap_hits) > 0) {
    data.frame(
      gUID = as.character(S4Vectors::mcols(noncoding_gr)$gUID)[S4Vectors::queryHits(overlap_hits)],
      candidate_GENEID = names(gene_gr)[S4Vectors::subjectHits(overlap_hits)],
      overlaps_gene = TRUE,
      stringsAsFactors = FALSE
    ) %>% dplyr::distinct(gUID, candidate_GENEID, .keep_all = TRUE)
  } else {
    data.frame(gUID = character(0), candidate_GENEID = character(0), overlaps_gene = logical(0), stringsAsFactors = FALSE)
  }

  promoter_hits <- GenomicRanges::findOverlaps(noncoding_gr, promoter_gr, ignore.strand = TRUE)
  promoter_dt <- if (length(promoter_hits) > 0) {
    data.frame(
      gUID = as.character(S4Vectors::mcols(noncoding_gr)$gUID)[S4Vectors::queryHits(promoter_hits)],
      candidate_GENEID = as.character(promoter_gr$GENEID)[S4Vectors::subjectHits(promoter_hits)],
      promoter_candidate = TRUE,
      stringsAsFactors = FALSE
    ) %>% dplyr::distinct(gUID, candidate_GENEID, .keep_all = TRUE)
  } else {
    data.frame(gUID = character(0), candidate_GENEID = character(0), promoter_candidate = logical(0), stringsAsFactors = FALSE)
  }

  nearest_dt <- nearest_result %>%
    dplyr::transmute(
      gUID,
      candidate_GENEID = GENEID,
      is_nearest_gene = TRUE
    ) %>%
    dplyr::distinct(gUID, candidate_GENEID, .keep_all = TRUE)

  targets_long <- dplyr::full_join(overlap_dt, promoter_dt, by = c("gUID", "candidate_GENEID")) %>%
    dplyr::full_join(nearest_dt, by = c("gUID", "candidate_GENEID"))

  if (nrow(targets_long) == 0) {
    targets_long <- NULL
  } else {
    noncoding_pos <- data.frame(
      gUID = as.character(S4Vectors::mcols(noncoding_gr)$gUID),
      pos = BiocGenerics::start(noncoding_gr),
      stringsAsFactors = FALSE
    ) %>% dplyr::distinct(gUID, .keep_all = TRUE)

    gene_meta_targets <- gene_meta %>%
      dplyr::rename(candidate_GENEID = GENEID)
    cds_bounds_targets <- cds_bounds %>%
      dplyr::rename(candidate_GENEID = GENEID)

    intron_targets <- if (!is.null(intron_hits)) {
      intron_hits %>%
        dplyr::rename(candidate_GENEID = GENEID)
    } else {
      NULL
    }

    five_utr_targets <- if (!is.null(five_utr_hits)) {
      five_utr_hits %>% dplyr::rename(candidate_GENEID = GENEID)
    } else {
      NULL
    }

    three_utr_targets <- if (!is.null(three_utr_hits)) {
      three_utr_hits %>% dplyr::rename(candidate_GENEID = GENEID)
    } else {
      NULL
    }

    targets_long <- targets_long %>%
      dplyr::mutate(
        overlaps_gene = overlaps_gene %in% TRUE,
        promoter_candidate = promoter_candidate %in% TRUE,
        is_nearest_gene = is_nearest_gene %in% TRUE
      ) %>%
      dplyr::left_join(noncoding_pos, by = "gUID") %>%
      dplyr::left_join(gene_meta_targets, by = "candidate_GENEID") %>%
      dplyr::left_join(cds_bounds_targets, by = "candidate_GENEID")

    if (!is.null(intron_targets)) {
      targets_long <- targets_long %>%
        dplyr::left_join(intron_targets, by = c("gUID", "candidate_GENEID"))
    } else {
      targets_long$intron_class <- NA_character_
    }

    if (!is.null(five_utr_targets)) {
      targets_long <- targets_long %>%
        dplyr::left_join(five_utr_targets, by = c("gUID", "candidate_GENEID"))
    } else if (!"n_five_prime_utr_hits" %in% names(targets_long)) {
      targets_long$n_five_prime_utr_hits <- 0L
    }

    if (!is.null(three_utr_targets)) {
      targets_long <- targets_long %>%
        dplyr::left_join(three_utr_targets, by = c("gUID", "candidate_GENEID"))
    } else if (!"n_three_prime_utr_hits" %in% names(targets_long)) {
      targets_long$n_three_prime_utr_hits <- 0L
    }

    targets_long$n_five_prime_utr_hits[is.na(targets_long$n_five_prime_utr_hits)] <- 0L
    targets_long$n_three_prime_utr_hits[is.na(targets_long$n_three_prime_utr_hits)] <- 0L

    .t(sprintf("classifying targets_long noncoding variants (vectorized, %d rows)...", nrow(targets_long)))
    targets_long <- targets_long %>%
      dplyr::mutate(
        distance_gene_body = dplyr::case_when(
          pos < gene_start ~ gene_start - pos,
          pos > gene_end ~ pos - gene_end,
          TRUE ~ 0
        ),
        candidate_tss = dplyr::case_when(
          gene_strand == "+" ~ gene_start,
          gene_strand == "-" ~ gene_end,
          TRUE ~ NA_real_
        ),
        signed_tss_dist = dplyr::case_when(
          gene_strand == "+" ~ pos - candidate_tss,
          gene_strand == "-" ~ candidate_tss - pos,
          TRUE ~ NA_real_
        ),
        distance_tss = abs(signed_tss_dist),
        noncoding_class = classify_noncoding_variants_vec(
          pos            = pos,
          nearest_dist   = distance_gene_body,
          gene_start     = gene_start,
          gene_end       = gene_end,
          gene_strand    = gene_strand,
          cds_start      = cds_start,
          cds_end        = cds_end,
          intron_class   = intron_class,
          five_prime_hits  = n_five_prime_utr_hits,
          three_prime_hits = n_three_prime_utr_hits
        )
      ) %>%
      dplyr::arrange(gUID, distance_gene_body, distance_tss, dplyr::desc(overlaps_gene), dplyr::desc(promoter_candidate), candidate_GENEID) %>%
      dplyr::group_by(gUID) %>%
      dplyr::mutate(candidate_rank = dplyr::row_number()) %>%
      dplyr::ungroup() %>%
      dplyr::select(
        gUID,
        candidate_GENEID,
        dplyr::any_of("candidate_ALIAS"),
        candidate_rank,
        is_nearest_gene,
        overlaps_gene,
        promoter_candidate,
        noncoding_class,
        n_five_prime_utr_hits,
        n_three_prime_utr_hits,
        distance_gene_body,
        distance_tss,
        signed_tss_dist
      )
  }

  .t("computing nearest_exon_dist...")
  exons_by_gene <- GenomicFeatures::exonsBy(txdb, by = "gene")
  exons_flat <- data.table::data.table(
    GENEID     = rep(names(exons_by_gene), lengths(exons_by_gene)),
    exon_start = unlist(BiocGenerics::start(exons_by_gene)),
    exon_end   = unlist(BiocGenerics::end(exons_by_gene))
  )
  nr_dt <- data.table::data.table(
    gUID   = nearest_result$gUID,
    GENEID = nearest_result$GENEID,
    pos    = nearest_result$pos
  )
  exon_join <- merge(nr_dt, exons_flat, by = "GENEID", all.x = FALSE,
                     allow.cartesian = TRUE)
  exon_join[, dist := pmax(0L, pmax(exon_start - pos, pos - exon_end))]
  exon_min  <- exon_join[, .(nearest_exon_dist = min(dist)), by = gUID]
  nearest_result <- merge(nearest_result, exon_min, by = "gUID", all.x = TRUE)

  nearest_result <- nearest_result %>%
    dplyr::select(-dplyr::any_of(c("pos", "chr", "pc_grange")))

  list(nearest = nearest_result, targets_long = targets_long)
}


# ── 3. combine_results ────────────────────────────────────────────────────────

#' Merge coding and non-coding results into a single master table.
#'
#' @param results   Output of organize_pc()
#' @param pc        predictCoding() GRanges
#' @param cbe_data_in  Variant data frame to merge into
#' @param nearest   Output of find_nearest_genes() (NULL if none)
#' @return data.frame, one row per variant
combine_results <- function(results, pc, cbe_data_in, nearest = NULL) {

  coding_dt <- data.table::as.data.table(results$combined)
  coding_dt[, `:=`(variant_type   = "coding",
                   nearest_GENEID = NA_character_,
                   nearest_dist   = NA_integer_,
                   nearest_tss_dist = NA_real_,
                   nearest_tss_signed_dist = NA_real_,
                   noncoding_class = NA_character_)]

  noncoding_dt <- NULL
  if (!is.null(nearest)) {
    noncoding_dt <- data.table::as.data.table(nearest)
    noncoding_dt[, `:=`(variant_type    = "noncoding",
                        conflict_status = "none",
                        conflict_fields = NA_character_,
                        CONSEQUENCE     = "noncoding")]
    if ("GENEID"   %in% names(noncoding_dt)) data.table::setnames(noncoding_dt, "GENEID",   "nearest_GENEID")
    if ("distance" %in% names(noncoding_dt)) data.table::setnames(noncoding_dt, "distance", "nearest_dist")
  }

  master <- data.table::rbindlist(list(coding_dt, noncoding_dt), use.names = TRUE, fill = TRUE)
  data.table::setorder(master, gUID)
  master <- as.data.frame(master)

  cbe_data_in2 <- cbe_data_in %>%
    dplyr::select(-dplyr::any_of(setdiff(intersect(colnames(cbe_data_in), colnames(master)), "gUID")))

  merge(cbe_data_in2, master, by = "gUID")
}


# ── 4. Reports ────────────────────────────────────────────────────────────────

report_pc <- function(results) {
  cat("═══════════════════════════════════════════\n")
  cat(" predictCoding Variant Organizer\n")
  cat(" Grouped by: gUID\n")
  cat(" Conflict flags: GENEID | REFAA | VARAA | CONSEQUENCE\n")
  cat("═══════════════════════════════════════════\n\n")

  cat(sprintf("✔  MATCHING gUIDs    : %d (collapsed to 1 row each)\n",
              if (is.null(results$matches)) 0L else nrow(results$matches)))

  n_conf <- if (is.null(results$conflicts)) 0L else data.table::uniqueN(results$conflicts$gUID)
  cat(sprintf("✘  CONFLICTING gUIDs : %d\n\n", n_conf))

  if (n_conf > 0) {
    print(results$conflicts, topn = 20)
    data.table::fwrite(results$conflicts, "pc_conflict_log.csv")
    cat("\n→ Conflict log saved to: pc_conflict_log.csv\n")
  }

  cat(sprintf("\n combined  : %d total gUIDs (1 row each)\n",
              if (is.null(results$combined)) 0L else nrow(results$combined)))
  data.table::fwrite(results$combined, "pc_combined.csv")
  cat("→ Combined table saved to: pc_combined.csv\n")
}

report_noncoding <- function(nearest) {
  if (is.null(nearest)) return(invisible(NULL))
  cat("═══════════════════════════════════════════\n")
  cat(" Non-coding Variants — Nearest Genes\n")
  cat("═══════════════════════════════════════════\n\n")
  print(nearest, topn = 20)
  data.table::fwrite(nearest, "pc_noncoding_nearest_genes.csv")
  cat("\n→ Saved to: pc_noncoding_nearest_genes.csv\n")
}


# ── 5. Accessor helpers ───────────────────────────────────────────────────────

#' All rows for conflicting gUIDs as a GRanges
get_conflict_variants <- function(pc, results) {
  pc[as.character(S4Vectors::mcols(pc)$gUID) %in% results$conflicts$gUID]
}

#' Collapsed matched rows (data.table)
get_matched_variants <- function(results) {
  results$matches
}

#' Variants with no predictCoding result as a GRanges
get_noncoding_variants <- function(vcf_gr, pc) {
  pc_guids  <- unique(as.character(S4Vectors::mcols(pc)$gUID))
  vcf_guids <- as.character(S4Vectors::mcols(vcf_gr)$gUID)
  vcf_gr[!vcf_guids %in% pc_guids]
}
