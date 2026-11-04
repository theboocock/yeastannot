## Registry of the data artifacts this package can hand out.
##
## DECLARATIVE ON PURPOSE. Each artifact is a row, not a function. When this
## package is split into smaller ones, splitting the data layer is moving rows
## between registries; no call site changes, because callers only ever name the
## artifact. That is the whole reason access goes through be_data() rather than
## through paths.
##
## TIERS decide which root an artifact resolves under, and are the seam the split
## will follow:
##
##   screen     derived from ONE screen -- this library, this induction. Moves
##              with the analysis that reports it. Root: be_data_root("screen").
##   reference  generic to S. cerevisiae and reusable by any screen: the genome,
##              its annotation, conservation, alignments. Shared, never copied.
##              Root: be_data_root("reference").
##   external   other people's published data. Shared, read-only, cited not built.
##
## `builder` records what produces the artifact, so a missing file has an answer
## rather than a dead end. `optional` marks artifacts whose absence is tolerable
## because only a subset of analyses need them.

.BE_REGISTRY <- local({
  r <- function(name, tier, path, builder, desc, optional = FALSE)
    data.frame(name = name, tier = tier, path = path, builder = builder,
               desc = desc, optional = optional, stringsAsFactors = FALSE)

  rbind(
    ## ---- screen-derived: the handoff from annotation to analysis ------------
    r("cbe_df", "screen", "cache/cbe_df.qs", "analysis/00_setup/load_data.R",
      "Variant-level callset: one row per scored variant, with annotation, predictors and the per-hour effect."),
    r("cbe_full_export", "screen", "cache/cbe_full_export.qs", "load_cbe_full_export()",
      "The universe before the per-variant filter. Needed for library composition, saturation and coverage."),
    r("cbe_gene_stat", "screen", "cache/cbe_gene_stat.qs", "analysis/00_setup/load_data.R",
      "Per-gene statistics, fixed-effect form."),
    r("cbe_gene_stat_joint", "screen", "cache/cbe_gene_stat_joint.qs", "compute_gene_level_joint()",
      "Per-gene statistics from the joint model. The gene-level and GOF analyses read this one."),
    r("guide_depletion", "screen", "cache/guide_depletion.qs", "load_guide_depletion()",
      "Per-guide depletion statistics and the good_guide flag."),
    r("rguide_df", "screen", "cache/rguide_df.qs", "analysis/00_setup/load_data.R",
      "Non-targeting control guides. The screen's false-positive floor."),
    r("randomer_guide_df", "screen", "cache/randomer_guide_df.qs", "analysis/00_setup/load_data.R",
      "Randomer guides. Kept separate from the non-targeting controls: they are not the same control."),
    r("offtarget_load", "screen", "cache/offtarget_load.qs", "annotation_off_target.R",
      "Near-cognate site counts per guide.", optional = TRUE),
    r("guide_efficiency_model", "screen", "cache/guide_efficiency_model_result.qs",
      "tools/guide_efficiency/", "Fitted guide-targeting model and its holdout evaluation.", optional = TRUE),

    ## ---- reference: generic to the organism --------------------------------
    r("yeast_gff", "reference",
      "yeast_ref/S288C_reference_genome_R64-5-1_20240529/saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz",
      "SGD release R64-5-1", "Genome annotation. Source of intron, UTR and TSS coordinates."),
    r("yeast_txdb", "reference",
      "yeast_ref/S288C_reference_genome_R64-5-1_20240529/txdb_R64-5-1_20240529.sqlite",
      "GenomicFeatures::makeTxDbFromGFF", "TxDb built from the GFF above."),
    r("essential_orfs", "reference", "yeast_ref/Essential_ORFs.txt", "SGD",
      "Essential-gene annotation."),
    r("phylop_332", "reference", "variant_annotations/phyloP_332.RDS", "tools/",
      "Per-base phyloP over the 332-species budding-yeast alignment.", optional = TRUE),

    ## ---- external: published, cited, never rebuilt --------------------------
    r("schubert_ptc", "external", "olgaschubert/elife-79525-fig2-data2-v1.xlsx",
      "Schubert et al. 2022, eLife 79525",
      "Published per-guide effects. The external arm of the three-way reproducibility check."),
    r("srpdb_rna", "external", "external/srpdb/srprna_ali.fasta", "SRPDB",
      "SRP RNA alignment across bacteria, archaea and eukarya.", optional = TRUE),
    r("srpdb_protein", "external", "external/srpdb/srp54_ali.fasta", "SRPDB",
      "Srp54 protein alignment, the protein side of the SCR1 interface.", optional = TRUE)
  )
})

#' The artifact registry, as a data frame.
#'
#' @param tier optional filter: "screen", "reference" or "external".
#' @export
be_registry <- function(tier = NULL) {
  r <- .BE_REGISTRY
  if (!is.null(tier)) r <- r[r$tier %in% tier, , drop = FALSE]
  r[order(r$tier, r$name), ]
}
