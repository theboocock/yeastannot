# yeastannot — scope

Written 2026-10-21 against `2025_jan` @ `de58385` (branch `manuscript-raw`).
Read-only survey. Nothing was moved, copied or edited.

Every count below was measured, not quoted. Where it disagrees with the brief, the
measurement and the reason for the discrepancy are given.

---

## 1. What this tree is

`yeastannot` is a general *S. cerevisiae* genomics annotation package: it turns a set of
genomic coordinates or protein substitutions into annotated variants, using the SGD
reference (GFF3 + TxDb + `SGD_features.tab` + `Essential_ORFs.txt`), and then attaches
whatever precomputed feature a caller asks for (conservation, structure, protein language
models, population frequency, domains, codon usage, motif disruption). It owns the
reference-data registry that says where each of those features lives and who rebuilds it,
and it owns the `tools/` pipelines that generate them. A CBE screen is one consumer; so
is a proteome-wide scan over all 418,626 possible yeast SNVs, a natural-variant reannotation,
and the manuscript tree. The package knows nothing about fitness, counts, guides being
depleted, or which editor made the variant.

**Contract:** *no code in `R/` may read a path it did not get from the registry, and no
code in `R/` may write anywhere at all; the package reads reference data and returns
objects, and the only code allowed to produce reference data is `tools/`.*

That is the ms_final5 contract turned upside down, which is the one adaptation the
position in the dependency graph forces. ms_final5 is a leaf: it forbids reaching out, and
`freeze/` is the single exemption. `yeastannot` is the root: it is the thing everyone else
reaches *into*, so it cannot be path-free, and instead it must be the only tree whose paths
are declared in one place. `R/data_registry.R` already does exactly this and already names
this split (see §6.7). The other adaptations: it is a real R package, so it keeps
`DESCRIPTION`/`NAMESPACE`/`man/`/`tests/` and declares an export list (§3); and its handoff
is both a library *and* a set of frozen tables (§5), where ms_final5's is tables only.

---

## 2. Inventory

### 2.1 The whole repo, measured

| | brief says | measured | note |
|---|---|---|---|
| `R/*.R` top level | 88 files / 17,149 lines | **88 / 17,149** | agrees |
| functions defined in `R/` | 435 | **436** | parser count of top-level `name <- function` |
| `R/` git-tracked | — | 93 files, **744,182 B** (88 `.R` + 5 in `_archive/`) | |
| `man/` | — | 255 `.Rd`, 182,924 B | |
| `tests/` | 15 files | **15 tracked** (4 at `tests/`, 10 in `tests/testthat/`, 1 snap), 29,352 B | 13 are test files |
| `analysis/` | 13 MB | 536 tracked files, **3,303,219 B**; 486 `.R` on disk | the 13 MB is untracked outputs |
| `tools/` tracked | 261 files / 45 MB | **261 files / 4,730,276 B = 4.51 MB** | see below |
| `tools/` on disk | 28 GB | 28 G, 43 subdirs | agrees |
| `data/` | 162 GB | 162 G, entirely gitignored | |
| `results/` | 96 GB | 96 G, entirely gitignored | |

**The 45 MB figure for `tools/` is wrong by 10x.** `git ls-files tools | xargs du -cb`
returns 45,518,347 B because two of the tracked entries are *submodule gitlinks*
(`tools/be_predict_efficiency`, 40 M; `tools/plate-quant`, 104 K) and `du` recurses into
the directory rather than reporting the 4096 B gitlink. Summing `stat -c%s` over regular
files gives **4,730,276 B**. The largest single tracked file in `tools/` is
`tools/cuperus_utr/cuperus_tf2.weights.h5` at 3,659,900 B, i.e. 77% of the tracked bytes
are one vendored Keras weight file. The actual hand-written code in `tools/` is about
1.07 MB.

### 2.2 The annotation seed, as defined and measured

Seed = 8 `annotation_*.R` + 36 reference/external feature files + `distance_to_cds.R`,
`crispr_match.R`, `guide_annotation_universe.R`. **47 files, 7,694 lines, 301,050 B,
206 of the 436 functions.**

Of those 47, **29 have at least one direct caller outside `R/`** and 18 are reachable only
through `full_cbe_export_table.R`.

### 2.3 What moves in — generic core (36 files, 6,881 lines)

| file | lines | what it is |
|---|---:|---|
| `annotation_pc_tracker.R` | 1005 | the spine. tx→gene map, CDS bounds, intron ranges, promoter ranges, imputed UTR ranges, `predictCoding()` driver, nearest-gene, noncoding classification. 19 functions |
| `load_3000_clades.R` | 710 | 3,000-isolate genotype query, BIONJ trees, clade lookup, per-variant population stats. 27 functions |
| `per-file` | | |
| `load_mutfunc.R` | 450 | mutfunc v2: SIFT, phospho-sites, TFBS, expression, modification |
| `load_pwm_delta.R` | 448 | YeTFaSCo PWM motif-disruption delta, SNV and MNV |
| `load_esm.R` | 444 | ESM2 screening, gene statistic, proteome-scan aggregation, reticulate bridge |
| `annotation_utils.R` | 317 | join-coverage reporting, list-column flattening, CDS lengths, shared join driver |
| `load_yeast_alignment_features.R` | 332 | multi-species alignment diversity (Simpson, entropy, gap rate), up to 1,107 species, median 1,012 per position. NOT the 332-genome phyloP set; the 332 in this row is the line count |
| `load_yeast_variant_annotations.R` | 295 | VEP output over the population VCF |
| `load_interpro.R` | 264 | InterPro domain assignment per residue |
| `annotation_variant_utils.R` | 256 | `vcf_id`/`gene_aa_id` construction, the three lookup builders, editing-window C count, enrichment test |
| `stats_pnps.R` | 199 | pN/pS with Nei-Gojobori site counts |
| `load_provean.R` | 162 | PROVEAN |
| `annotation_synonymous_codon.R` | 157 | yeast TAI/CAI weights from `cubar`, per-variant codon-usage delta |
| `load_foldx.R` | 157 | FoldX ΔΔG + sequence-mismatch QC |
| `annotation_yeast_population.R` | 149 | two-pass (SNP then AA) population allele-frequency join |
| `load_proteome_wide_features.R` | 143 | proteome-scale variants of RSA/alignment/PROVEAN/mutfunc/InterPro loaders |
| `load_esm1b.R` | 122 | ESM1b proteome scan |
| `load_biogrid.R` | 110 | BioGRID yeast interactions |
| `distance_to_cds.R` | 104 | signed distance to CDS start, from the GFF |
| `load_rsa.R` | 96 | AlphaFold relative solvent accessibility + pLDDT |
| `annotation_gene_overlap.R` | 91 | Verified-ORF gene-extent overlap (the Dubious-essential artifact filter) |
| `load_evo2.R` | 73 | Evo2 genomic LM scores |
| `load_phastcons.R` | 72 | phastCons 7-way |
| `load_costanzo.R` | 72 | Costanzo 2021 condition fitness |
| `load_yeast_utrs.R` | 58 | SGD 5'/3' UTR FASTAs |
| `load_sgd_orf_status.R` | 60 | ORF classification + essential list |
| `patch_esm_score_min.R` | 55 | ESM score-min patch |
| `load_gene_expr_gal.R` | 46 | galactose expression |
| `load_yeast_af.R` | 43 | population allele frequency |
| `load_blosum.R` | 37 | BLOSUM62 |
| `load_codonfm.R` | 30 | CodonFM synonymous scores |
| `constants_esm.R` | 29 | ESM constants |
| `load_rnafold_mrna.R` | 26 | mRNA local MFE around synonymous variants |
| `load_bloom.R` | 205 | Bloom QTL causal-variant mapping |
| `load_human_yeast_variant_maps.R` | 59 | yeast↔human ortholog residue maps |
| `load_phylop.R` | 5 | phyloP 332-species |

Also moving: `tests/` (15 files, 29,352 B; 7 of the 10 scanned call a seed function),
`man/` (regenerate from roxygen rather than copying), `renv.lock` (490,308 B) as the
starting point for `DESCRIPTION`.

### 2.4 What moves in — guide/CRISPR layer (5 files, 527 lines)

Argued in §6.

| file | lines | fns | callers |
|---|---:|---:|---|
| `annotation_off_target.R` | 97 | 2 | `analysis/` 1, `ms_final4` 1 |
| `load_score_features.R` | 44 | 2 | `analysis/` 1, `tools/` 1 |
| `load_crispr_tool_scores.R` | 36 | 3 | `analysis/` 1, `tools/` 1 |
| `load_rnafold_guide.R` | 13 | 1 | 0 direct |
| `load_noncoding_tf_signed.R` | 14 | 1 | 0 direct |

### 2.5 What does NOT move in

| file | lines | where it goes | why |
|---|---:|---|---|
| `guide_annotation_universe.R` | 117 | screen side (`screenfit`) | reads `data/twist_order_oct18.tsv` and `data/arrays/BE_array_101624.qs`; `load_editor_randomer_guide_rows()` is this library's randomer set. 7 `tools/` callers, 1 test |
| `crispr_match.R` | 253 | delete from the package | `CRISPR_LOOKUP_DIR` is a hardcoded absolute path into `/media/.../projects/coupled_CRISPR_redesign_2026/data/crispr_tables_new/NGG/lookups/per_chrom` (3.8 GB, a different repo). 2 `analysis/` callers |
| `annotation_bystander.R` | 172 | editor layer | hardcodes CBE window 4-8, REF=C/ALT=T, and tier sets `{10,16}` / `{3,9,11,12}` derived from *this screen's* per-position correlations. 5 `tools/` callers |
| `load_bystander_consequences.R` | 20 | editor layer | 20-line reader for `tools/bystander_consequences/` output |
| `load_forecast_be.R` | 10 | editor layer | FORECasT-BE per-guide editing outcome |
| `load_ospred.R` | 37 | editor layer | OSpred base-editing outcome; also carries the `featurization` edge (§6.4) |

---

## 3. Public API

### 3.1 The current NAMESPACE is not the API

`NAMESPACE` exports **26** names out of 436 defined. **Two** of those 26 are seed functions:
`load_score_chromatin` and `score_chromatin_features`, both from `load_score_features.R`.
The other 24 are model/stat/plot helpers that belong in `screenfit` or `beexplore`
(`compute_auroc`, `fit_adjusted_z`, `prepare_model_df`, `make_group_folds`, `plot_norm_df`, …).
So the existing export list is ~92% irrelevant to this package and should be discarded
rather than filtered. Everything else in the repo works through `devtools::load_all()`,
which is why the list never had to be right.

### 3.2 What the other trees actually call

**61 of the 206 seed functions have a caller outside `R/`.** Counts are *caller files*,
by tree, parser-derived (`SYMBOL_FUNCTION_CALL` tokens only).

Export these (the measured surface):

| function | file | analysis | tools | tests | ms_final4 |
|---|---|---:|---:|---:|---:|
| `load_guide_annotation_universe` | guide_annotation_universe | 1 | 7 | 1 | 0 |
| `simulate_bystander_consequences` | annotation_bystander | 0 | 5 | 0 | 0 |
| `add_distance_to_cds_start` | distance_to_cds | 3 | 3 | 0 | 0 |
| `load_cds_bounds` | distance_to_cds | 3 | 2 | 0 | 0 |
| `count_cs_in_expand_editing_window` | annotation_variant_utils | 3 | 0 | 0 | 0 |
| `load_sgd_orf_status` | load_sgd_orf_status | 0 | 1 | 0 | 2 |
| `load_esm_gene_stat` | load_esm | 2 | 2 | 0 | 0 |
| `load_gal_gene_expr` | load_gene_expr_gal | 2 | 2 | 0 | 0 |
| `load_interpro` | load_interpro | 2 | 1 | 0 | 0 |
| `load_biogrid` | load_biogrid | 1 | 2 | 0 | 0 |
| `load_phylop` | load_phylop | 0 | 2 | 0 | 0 |
| `load_rsa` | load_rsa | 0 | 2 | 0 | 0 |
| `load_costanzo` | load_costanzo | 0 | 2 | 0 | 0 |
| `compute_gene_pnps` | stats_pnps | 0 | 2 | 0 | 0 |
| `build_pwm_delta_snv_table`, `build_pwm_delta_mnv_table` | load_pwm_delta | 0 | 2 each | 0 | 0 |
| `load_mutfunc_orf_to_uniprot` | load_mutfunc | 0 | 2 | 0 | 0 |
| `load_yeast_alignments_proteome` | load_proteome_wide_features | 0 | 2 | 0 | 0 |
| `load_rsa_proteome`, `load_provean_proteome`, `load_mutfunc_proteome`, `load_interpro_proteome`, `parse_gene_aa_id` | load_proteome_wide_features | 0 | 1 each | 0 | 0 |
| `annotated_be_coding` | annotation_pc_tracker | 0 | 1 | 2 | 0 |
| `build_tx_to_gene_map`, `build_gene_cds_bounds`, `build_imputed_utr_ranges` | annotation_pc_tracker | 0 | 0 | 2 each | 1 each |
| `build_promoter_ranges` | annotation_pc_tracker | 0 | 0 | 2 | 0 |
| `build_gene_intron_ranges`, `classify_noncoding_variants_vec` | annotation_pc_tracker | 0 | 0 | 0 | 1 each |
| `load_yeast_utrs` | load_yeast_utrs | 0 | 0 | 2 | 1 |
| `load_yeast_alignment_features` | load_yeast_alignment_features | 0 | 0 | 0 | 2 |
| `load_bloom` | load_bloom | 0 | 0 | 2 | 0 |
| `load_score_chromatin`, `score_chromatin_features` | load_score_features | 1 | 1 | 0 | 0 |
| `find_offtargets_vmatch_pam` | annotation_off_target | 1 | 0 | 0 | 1 |
| `score_guide` | annotation_off_target | 1 | 0 | 0 | 0 |
| `crispr_tool_scores_path`, `save_crispr_tool_scores` | load_crispr_tool_scores | 0 | 1 each | 0 | 0 |
| `load_crispr_tool_scores` | load_crispr_tool_scores | 1 | 0 | 0 | 0 |
| `compute_ospred`, `load_ospred_model` | load_ospred | 0 | 1 each | 0 | 0 |
| `load_human_yeast_variant_map` | load_human_yeast_variant_maps | 1 | 0 | 0 | 0 |
| `load_mutfunc_tfbs` | load_mutfunc | 0 | 1 | 0 | 0 |
| `join_esm`, `join_foldx` | load_esm, load_foldx | 0 | 0 | 1 each | 0 |
| `obtain_variant_ids_for_matching` | annotation_variant_utils | 0 | 1 | 0 | 0 |
| `enrichment_test` | annotation_variant_utils | 1 | 0 | 0 | 0 |
| `flatten_listcol_chr`, `flatten_aa_change` | annotation_utils | 0 | 1 each | 0 | 0 |
| `join_biogrid` | load_biogrid | 1 | 0 | 0 | 0 |
| 8 `*_3000_*` functions | load_3000_clades | 6 | 0 | 3 | 1 |
| `engineerable_be`, `find_crispr_engineerable` | crispr_match | 1 each | 0 | 0 | 0 |

### 3.3 The API that should exist but does not

The measured surface is 61 loose loaders. A package others depend on needs a smaller
front door on top of them. Four entry points cover every observed use:

```
annotate_variants(gr | vcf_ids, ref = yeast_reference())   # predictCoding + noncoding classification
attach_features(df, features = c("esm2","phylop","foldx","rsa",...))
yeast_reference(release = "R64-5-1_20240529")              # GFF, TxDb, SGD tables, UTRs, as one object
ya_data(name) / ya_data_path(name) / ya_registry()         # the registry, renamed from be_data()
```

Keep the 61 as exported but documented-as-stable loaders behind those. The 145 seed
functions with no external caller stay internal, which is most of `annotation_pc_tracker.R`'s
internals and all 27 of `load_3000_clades.R` bar the 8 above.

**Unverifiable:** `screenfit` and `beexplore` are empty scaffolds, so their API needs are
inferred from `analysis/` and `tools/` usage, not observed. Re-derive §3.2 after those two
trees are populated.

---

## 4. Inbound dependencies

Four outbound edges from the 47-file seed into the other 41 `R/` files. All four were
re-derived by parser (not regex) and all four are real; the brief flagged two as possible
false positives and both are genuine calls at known line numbers.

| # | edge | callers | disposition |
|---|---|---:|---|
| 1 | `is_cache_stale()` ← `cache.R` | 11 seed files | **vendor** (15 lines, zero deps). But see §6.1: `cache.R` is not a one-way dependency |
| 2 | `get_full_export_df`, `get_full_variant_lookup`, `as_full_export_container` ← `full_cbe_export_table.R` | 10 seed files | **vendor**, but 5 functions not 3 (§6.2) |
| 3 | `extract_shared_rguide_rows()` ← `load_abe_design_reference.R` | `guide_annotation_universe.R:103` | **cut by placement**: both files go to the screen side |
| 4 | `featurization()` ← `guide_efficiency_models.R:14` | `load_ospred.R:compute_ospred` | **cut by placement**: both go to the editor layer |

Non-R inbound dependencies:

| what | disposition |
|---|---|
| `BSgenome.Scerevisiae.UCSC.sacCer3`, `org.Sc.sgd.db`, `GO.db`, `AnnotationDbi`, `GenomicFeatures`, `VariantAnnotation`, `rtracklayer`, `txdbmaker`, `Biostrings` | **register as Imports.** Bioconductor packages are dependencies, not paths, which is the precedent ms_final5 set for `org.Sc.sgd.db` |
| `cubar` (TAI/CAI weights) | **register as Imports.** Currently used by `annotation_synonymous_codon.R` but absent from `DESCRIPTION`. Verify before the first `R CMD check` |
| `reticulate` + a conda env with `torch`/`fair-esm` | **register as Suggests.** Only `load_esm.R`'s live-inference path needs it; precomputed scores are the default |
| `bcftools` on `PATH` | **register.** `load_3000_clades.R` shells out via `.bcftools_query()` |
| `renv.lock` (490,308 B) | **vendor** as the version floor for `DESCRIPTION` |

---

## 5. Outbound consumers

| consumer | what it takes today | handoff artifact |
|---|---|---|
| `ms_final5` | already vendored `load_sgd_orf_status` into `R/sgd_orf_status.R` and reimplemented `build_gene2go` as `R/go_annotation.R` reading `data/frozen/go_annotation.qs`; `freeze/02` copies the GFF (5,178,522 B) and TxDb (2,007,040 B) into `data/external/sgd_R64-5-1_20240529/` | **replace both vendored files with `Imports: yeastannot`**, and drop `freeze/02` entirely if yeastannot ships the SGD release in `inst/extdata`. That is 7.2 MB of duplication removed and one fewer thing to keep in sync. 1 of ms_final5's 7 scanned files calls a seed name |
| `screenfit` | `annotated_be_coding()` via `load_otable.R`; `count_cs_in_expand_editing_window()` via `load_cbe_df.R` | library dependency. The count model itself needs no annotation |
| `beexplore` | the feature loaders, `benchmark_eval.R`'s feature assembly, `per_class_features.R` | library dependency + the frozen tables below |
| the source repo during transition | 22 `analysis/` files and 22 `tools/` files call a seed function (§6.9) | the shim in §6.9 |

**The frozen handoff.** Besides the library, yeastannot should publish three tables so a
consumer never has to run `predictCoding()` or open a 636 MB TSV:

| table | key | contents | approx size |
|---|---|---|---|
| `yeast_variant_annotation.qs` | `vcf_id` (`CHROM:POS:REF:ALT`) | consequence, GENEID, PROTEINLOC, REFAA, VARAA, REFCODON, VARCODON, noncoding class, nearest gene | the 418,626-SNV CBE-reachable set, or the full `proteome_wide_universe.qs` (893 MB) |
| `yeast_gene_annotation.qs` | `GENEID` | ORF class, essential, verified-overlap, gene expression, pN/pS, BioGRID degree | < 5 MB over 6,722 ORFs |
| `yeast_guide_annotation.qs` | 20-mer `guide` | SCORE chromatin, CRISPR on-target scores, RNAfold, off-target counts | one row per NGG PAM site in S288C |

Note the key choice: `guide`, not `gUID`. `gUID` (`chr_gpos_protospacer_strand`) is the row
key of *this library's* array and is meaningless outside it, so a guide-level artifact
yeastannot ships must be keyed on sequence.

---

## 6. Cut edges

Ordered by how much they block.

### 6.1 `cache.R` is a cycle, not a dependency

The brief lists `cache.R` as an outbound edge with 11 seed callers, all for
`is_cache_stale()`. It is also an *inbound* edge: `cache.R:save_annotation_screens()` calls
six seed functions by name (`save_esm_screen`, `save_mutfunc_screen`,
`save_yeast_variant_annotation_screen`, `save_human_yeast_variant_maps_screen`,
`save_provean_screen`, `save_yeast_af_screen`), and `clear_cache()` hardcodes the filenames
of 12 seed caches plus the 12 `.LONG_TABLE_NAMES`.

**Fix:** split the file. `is_cache_stale()` (15 lines) moves into yeastannot. Everything
else stays with the screen side, which then depends on yeastannot for the savers. The
direction flips and the cycle is gone.

### 6.2 The `full_cbe_export_table.R` accessors are 5 functions, not 3, and one of them is not pure

The brief says `get_full_export_df` and `get_full_variant_lookup` are pure container
accessors (`if (is.list(x) && "df" %in% names(x)) return(x$df); x`). That is exactly true
of `get_full_export_df` (lines 74-84) and `as_full_export_container` (45-73). It is **not**
true of `get_full_variant_lookup` (126-143): it falls through to `get_full_variant_lookups`
(107-125), which falls through to `build_full_variant_lookups` (85-106), which is real
pipeline code.

The good news is that `build_full_variant_lookups` calls only
`build_protein_lookup_allele`, `build_protein_lookup` and `build_vcf_lookup`, **all three
of which are already in the seed** (`annotation_variant_utils.R:69-101`). So it is a seed
function sitting in the wrong file.

**Fix:** move lines 45-172 of `full_cbe_export_table.R` (7 functions, ~128 lines:
`as_full_export_container`, `get_full_export_df`, `build_full_variant_lookups`,
`get_full_variant_lookups`, `get_full_variant_lookup`, `get_full_conflict_raw`,
`get_full_long_tables`) into `annotation_variant_utils.R`. The edge dissolves completely
and `full_cbe_export_table.R` becomes a pure consumer, as the brief predicted.

### 6.3 `guide_annotation_universe.R` → `load_abe_design_reference.R`

Real: `guide_annotation_universe.R:103` calls `extract_shared_rguide_rows()`, defined at
`load_abe_design_reference.R:155`. Not a regex artifact. `guide_annotation_universe.R:92`
also calls `load_full_guide_table()` from `full_cbe_export_table.R`, which in turn calls
`load_array_manifest()` from `load_otable.R`. Three files deep into the screen side.

**Fix:** `guide_annotation_universe.R` is not a yeastannot file. It stays with the library
design. Edge gone.

### 6.4 `load_ospred.R` → `guide_efficiency_models.R`

Real: `compute_ospred()` calls `featurization(guides, c("A","T","C","G"), seqorder = 3,
posorder = 3)`, defined at `guide_efficiency_models.R:14`. Not a regex artifact.

**Fix:** `load_ospred.R` goes to the editor layer with `guide_efficiency_models.R`. If
instead OSpred is wanted in yeastannot, vendor `featurization` (one function, generic
k-mer one-hot) and the edge is gone either way.

### 6.5 `crispr_match.R` reads a different repository

`CRISPR_LOOKUP_DIR` is a module-level constant holding an absolute path into
`coupled_CRISPR_redesign_2026` (3,785,495,239 B on disk). It also `library()`s
`data.table` and `qs2` at the top level of an R package file, which `R CMD check` rejects.

**Fix:** cut it. It belongs in the sibling project, or in `beexplore` with the path made an
argument. Two `analysis/` callers to repoint.

### 6.6 The package writes into its caller's working directory

`cache.R` defines `.CACHE_DIR <- "data/cache"`. Fourteen seed loaders write
`data/cache/*_screen.qs` through it or through their own literal. That path is relative to
whatever `getwd()` happens to be, so `library(yeastannot)` from `beexplore/` silently
creates `beexplore/data/cache/`. This is the single worst violation of the contract in §1
and it is invisible until two trees disagree about which screened cache is current.

**Fix:** no `R/` function gets a writable default path. Screened caches become an explicit
`cache = NULL` argument, and the registry resolves it when asked.

### 6.7 416 files carry literal paths; the registry has 2 adopters

Measured: `analysis/` 182 files, `ms_final4/` 111, `tools/` 94, `R/` 48, `ms_final5/` 14.
`R/data_registry.R` registers 16 artifacts across 3 tiers; the only two files that call
`be_data()`/`be_data_path()` are `data_registry.R` and `data_access.R` themselves.

The 48 `R/` files resolve to **97 distinct literal paths**. The reference tier needs about
30 rows, not 3. The registry's own header already says the split is "moving rows between
registries", so the design is right and only the adoption is missing.

### 6.8 Nine reference artifacts named in `R/` do not exist on disk

Resolved every one of the 97 literals against the filesystem:

| path | status |
|---|---|
| `data/cache/esm_screen.qs` | missing (written by `save_esm_screen`) |
| `data/cache/esm2_nonsynonymous_scores_screen.qs` | missing |
| `data/cache/evo2_screen.qs` | missing |
| `data/cache/rsa_screen.qs` | missing |
| `data/cache/variant_clade_cache_3000.csv` | missing |
| `results/noncoding_tf/tf_signed_summary.tsv` | missing; `tools/noncoding_tf/` never ran |
| `results/yeast_alignments/yeast_alignment_features.tsv` | missing |
| `results/yeast_alignments/yeast_alignment_profiles_broad.qs` | missing; only `_broad.rds` (86,748,264 B, 2026-04-21) exists |
| `results/yeast_alignments/yeast_alignment_profiles_narrow.qs` | missing; only `_narrow.rds` (45,243,510 B) exists |

The alignment case is a live format drift: `load_yeast_alignment_features.R` asks for
`.qs`, `tools/yeast_alignments/06_compute_msa_features.R` now writes `.qs`, but only
`_overall.qs` (373,483,194 B, 2026-08-11) was ever regenerated. `_overall.rds`
(421,012,514 B, 2026-04-22) also still exists. Anything that falls back to `.rds` is
reading April data superseded in August.

Also: `data/3000/output_multi_allelic.vcf.gz` is an **85-byte symlink** to
`/media/.../projects/3000/data/output_multi_allelic.vcf.gz`. `load_3000_clades.R` defaults
to it, so the 3,000-isolate functions depend on a third repository being mounted.

### 6.9 What breaks in the source repo, and the shim

Measured by parser: files outside `R/` that call at least one seed function.

| tree | breaking files | of total callers |
|---|---:|---:|
| `analysis/` | **22** | 133 |
| `tools/` | **22** | 46 |
| `tests/` | 7 | 10 |
| `ms_final4/` | 7 | 25 |
| `ms_final5/` | 0 | 7 (its one hit resolves to its own vendored `R/sgd_orf_status.R`) |

`analysis/` breakage by section: `04_variant_effects` 9, `05_gene_level` 7,
`01_preprocessing` 2, `03_guide_depletion` 2, `00_setup` 1, `02_qc` 1.

`tools/` breakage by dir: `be_hive` 4, `proteome_wide` 3, `bystander_consequences` 2,
`camformer` 2, `pwm_delta` 2, and one each in `crispr_tool_scores`, `cuperus_utr`,
`forecast_be`, `guide_efficiency`, `magestic_score`, `natural_variants`, `ospred`,
`rnafold_guide`, plus `tools/export_all.R`.

**The shim.** `analysis/00_setup/load_data.R` opens with a bare `devtools::load_all()`,
which is the single line that puts all 436 functions in scope for everything downstream.
Change it to:

```r
devtools::load_all()          # the remaining baseeditor package
library(yeastannot)           # formerly the annotation half
options(yeastannot.reference_root = "data", yeastannot.external_root = "data")
```

Because `load_all()` and `library()` both attach to the search path, every one of the 44
breaking `analysis/`/`tools/` files keeps working with no edit. The shim only fails for
the `::`-qualified call, of which there are none, and for the four files whose seed calls
cross into `guide_annotation_universe.R`/`crispr_match.R` (which stay behind anyway).

Retire the shim by removing `devtools::load_all()` once `screenfit` and `beexplore` exist.

---

## 7. Data

### 7.1 Reference data the package SHIPS (in git, `inst/extdata/`)

Everything here is small, published, and versioned by its release name. Total **12.9 MB**.

| artifact | bytes | source | rebuildable |
|---|---:|---|---|
| `saccharomyces_cerevisiae_R64-5-1_20240529.gff.gz` | 5,178,522 | SGD release | download |
| `txdb_R64-5-1_20240529.sqlite` | 2,007,040 | `GenomicFeatures::makeTxDbFromGFF` on the above | yes, from the GFF |
| `orf_coding_all_R64-5-1_20240529.fasta.gz` | 3,845,554 | SGD release | download |
| `SGD_features.tab` | 3,375,641 | SGD | download |
| `Essential_ORFs.txt` | 143,057 | SGD | download |
| `SGD_all_ORFs_5prime_UTRs.fsa.zip` | 642,243 | SGD | download |
| `SGD_all_ORFs_3prime_UTRs.fsa.zip` | 651,522 | SGD | download |
| YeTFaSCo 1.02 `ALIGNED_ENOLOGO_FORMAT_PWMS` | 192,166 | YeTFaSCo | download |
| BLOSUM62 | in-code | | |

Add a `CHECKSUMS` file per `ms_final5/freeze/02`'s pattern and an assertion that the TxDb
opens and carries ~6,600 genes.

### 7.2 Reference data the package READS (registry rows, never copied)

| artifact | bytes | tier | rebuildable by | git |
|---|---:|---|---|---|
| `data/yeast_population/variant_effect_output.txt` | 4,291,182,372 | reference | VEP over the population VCF | no |
| `data/yeast_population/af.txt` | 68,500,596 | reference | population VCF | no |
| `data/svscore/s288c_NGG_PAM_sites_editing_SCORE.tsv` | 636,462,622 | external | Li 2024 MAGESTIC-SCORE | no |
| `data/mutfunc/mutfunc_v2/sift.tab.gz` | 600,125,769 | external | mutfunc download | no |
| `data/mutfunc/mutfunc_v2/exp.tab.gz` | 189,820,381 | external | mutfunc | no |
| `data/mutfunc/mutfunc_v2/mod.tab.gz` | 143,352,735 | external | mutfunc | no |
| `data/mutfunc/mutfunc_v2/tfbs.tab.gz` | 2,375,415 | external | mutfunc | no |
| `data/mutfunc/mutfunc_v2/psites.tab.gz` | 798,253 | external | mutfunc | no |
| `data/esm/esm_out_121.RDS` | 552,992,021 | reference | `tools/esm2/` | no |
| `data/biogrid/biogrid_yeast.tab3.tsv` | 493,681,458 | external | `tools/biogrid/` curl | no |
| `data/provean/provean_scores.RDS` | 110,650,344 | external | PROVEAN run | no |
| `data/variant_annotations/human_yeast_variant_map_1182026.RDS` | 73,882,068 | reference | ortholog pipeline | no |
| `data/variant_annotations/phyloP_332.RDS` | 47,876,000 | reference | `tools/` | no |
| `data/variant_annotations/yeast_human_conserved_sites_11232026.RDS` | 30,944,664 | reference | ortholog pipeline | no |
| `data/yeast_ref/sacCer3.phastCons7way.bw` | 30,748,553 | external | UCSC | no |
| `data/interpro/yeast_uniprot_domains.tsv` | 1,827,376 | external | `tools/download_yeast_uniprot_domains.sh` | borderline; vendorable |
| `data/bloom/qtl_bloom.csv` | 1,654,639 | external | published | **vendorable** |
| `data/bloom/bloom_causal_variant_mapping.csv` | 389,320 | external | published | **vendorable** |
| `data/constanza_2021_gx/Costanzo_...xlsx` | 921,220 | external | published | **vendorable** |
| `data/3000/strain_summary.xlsx` | 367,042 | external | published | **vendorable** |
| `data/3000/output_multi_allelic.vcf.gz` | symlink, 85 B | external | another repo | no; see §6.8 |
| `data/gene_expr/gal` | 572,355 | reference | published | **vendorable** |
| `data/ospred/llassoBE.RDS` | 417,653 | external | published model | **vendorable** |
| `data/forecast_be/forecast_be_scores_cbe.csv` | 19,812,487 | screen/editor | `tools/forecast_be/` | no |

### 7.3 Feature outputs under `results/` (registry rows, reference tier)

| artifact | bytes | built by | exists |
|---|---:|---|---|
| `results/esm1b/esm1b_proteome_scan.tsv` | 2,092,815,515 | `tools/esm1b/` | yes |
| `results/esm2/esm2_proteome_scan.tsv` | 2,091,877,971 | `tools/esm2/` | yes |
| `results/proteome_wide/feature_scores/per_substitution_chunks` | 1,136,649,749 | `tools/proteome_wide/` | yes |
| `results/proteome_wide/feature_scores/per_residue_scored.qs` | 522,305,994 | `tools/proteome_wide/` | yes |
| `results/codonfm/codonfm_synonymous_scores.tsv` | 447,197,528 | `tools/codonfm/` | yes |
| `results/yeast_alignments/yeast_alignment_profiles_overall.qs` | 373,483,194 | `tools/yeast_alignments/` | yes |
| `results/rsa/af2_rsa.tsv` | 134,081,581 | `tools/alphafold_rsa/` | yes |
| `results/proteome_wide/feature_scores/phylop_phastcons.qs` | 103,236,856 | `tools/proteome_wide/` | yes |
| `results/evo2/variants_scored.csv` | 70,748,343 | `tools/evo2/` | yes |
| `results/rnafold_mrna/rnafold_synonymous_scores.tsv` | 55,292,068 | `tools/rnafold_mrna/` | yes |
| `results/foldx/foldx_ddg_all.tsv` | 10,289,909 | `tools/foldx/` | yes |
| `results/esm2/esm2_nonsynonymous_scores.rds` | 17,676,973 | `tools/esm2/` | yes |
| `results/foldx/sequence_mismatch_qc.tsv` | 471,211 | `tools/foldx/` | yes |
| `results/proteome_wide/feature_scores/gene_level.qs` | 243,648 | `tools/proteome_wide/` | yes |
| `results/noncoding_tf/tf_signed_summary.tsv` | — | `tools/noncoding_tf/` | **no, never ran** |
| `results/yeast_alignments/yeast_alignment_features.tsv` | — | `tools/yeast_alignments/` | **no** |

`data/yeast_alignments/` (30 G) and `data/yeast_ref/y1000p_*` (about 8 G of archives and
two symlinks into `budding_yeast_phylogenies`) are *inputs* to `tools/yeast_alignments/`
and are never read by `R/`. They stay where they are.

### 7.4 `tools/` membership

43 subdirs, 261 tracked files, 4.51 MB of tracked content, 28 GB on disk. The 28 GB is
three `.sif` containers (evo2 8.8 G, gpn 8.8 G, natural_variants 6.2 G), vendored model
weights (`codonfm/NV-CodonFM-Encodon-80M-v1`, `magestic_score/MAGESTIC-SCORE` 873 M,
`camformer` 1.5 G) and gitignored clones. **None of it moves.** Each dir's `00_setup.sh`
rebuilds its vendor tree; the containers are rebuilt from their recipes on Hoffman2. Only
the 4.51 MB of tracked wrappers travels, and the outputs in §7.3 stay on the filesystem
and are reached through the registry.

**A — variant/reference feature generators, move with yeastannot (17):**
`alphafold_rsa`, `camformer`, `codonfm`, `cuperus_utr`, `esm1b`, `esm2`, `eve`, `evo2`,
`foldx`, `gpn`, `natural_variants`, `noncoding_tf`, `proteome_wide`, `pwm_delta`,
`rnafold_mrna`, `rnafold_ncrna`, `yeast_alignments`.

**B — one-off external-data fetch/parse, move with yeastannot (5):**
`biogrid`, `boocock_2021_gal_loci`, `dbnsfp`, `mcglincy_2021_crispri`, `smith_2016_crispri`.
Plus `tools/download_yeast_uniprot_domains.sh` at the top level. These are 6 tracked files
and about 21 KB with no cluster dependency, and are the cleanest thing to move first.

**C — guide/editor feature generators, move with the editor layer (10):**
`be_hive`, `be_predict_bystander`, `be_predict_efficiency`, `bystander_consequences`,
`crispr_tool_scores`, `forecast_be`, `guide_efficiency`, `magestic_score`, `ospred`,
`rnafold_guide`.

**D — downstream analysis, infra, or dead; stay behind (11):**
`debug`, `devbox-container`, `external_be_screens`, `external_crispri_comparison`,
`maveLLR`, `natural_strains`, `pam_targetability`, `plate-quant`, `plate_quant`, `reports`,
`variant_classifiers`.

Dead or never-run, in A and D: `gpn` (no `results/gpn/`, 8.8 G of disk for zero output),
`eve` (no `results/eve/`), `noncoding_tf` (neither `results/noncoding_tf/` nor
`data/noncoding_tf/` exists), `external_be_screens` (empty directory),
`pam_targetability` (a `PLAN.md` and no code).

Four `tools/` dirs have **zero tracked files**: `be_predict_bystander`, `camformer`,
`devbox-container`, `external_be_screens`. `camformer` is the dangerous one: its four
wrapper scripts (`01_export_noncoding_variants.R`, `01b_export_upstream_tss_windows.R`,
`02_score_camformer.py`, `03_load_results.R`) are project-authored but caught by the
blanket `tools/camformer/` ignore rule, and they produced
`results/camformer/noncoding_camformer_scores.tsv` which `tools/magestic_score/` consumes.
If the ignore rule travels with the split, those four files are lost. Narrow the rule to
the vendored clone before moving anything.

`tools/be_predict_efficiency` is a gitlink with **no `.gitmodules` entry**, so it will not
clone. `tools/plate-quant` (submodule) and `tools/plate_quant` (the 10-script pipeline that
writes `results/08_plate_imaging/`) differ only by a hyphen; rename before splitting.

Both contract docs are wrong in the same place. `RERUN_ANNOTATIONS_IF_GUIDE_UNIVERSE_CHANGES.md`
and `PIPELINE_STATUS.md` both name `data/forecast_be/forecast_be_scores.csv`, which does
not exist; the real files are `forecast_be_scores_cbe.csv` (19,812,487 B, 2026-04-19) and
`forecast_be_scores_abe.csv` (19,715,382 B, 2026-04-29). Following the rerun recipe
literally deletes nothing and leaves stale scores in place. `PIPELINE_STATUS.md` is also
6 months stale: it covers 16 of 43 dirs, lists `rnafold_mrna` as in progress when its
output has existed since 2026-04-23 19:31, and its "guide universe has not changed" claim
is contradicted by `guide_efficiency_flags.csv` and `guide_efficiency_model_result.qs`
both being regenerated 2026-05-25. The rerun doc also omits `be_hive`, `pwm_delta`,
`bystander_consequences` and `rnafold_ncrna`, all of which cache off the guide/variant
universe and would go silently stale. Regenerate both docs programmatically from the
registry rather than by hand.

---

## 8. Open questions

**Q1. One package or two?** The candidate seam is reference annotation (GFF, TxDb,
`predictCoding`, SGD tables, UTRs, phyloP, phastCons, alignments, population AF, clades,
pN/pS) versus computed features (ESM2, ESM1b, Evo2, FoldX, PROVEAN, RSA, CodonFM,
InterPro, mutfunc, PWM).

*For two.* The two halves have disjoint dependency profiles. The reference half is 12.9 MB
of vendorable files and pure Bioconductor imports; it installs anywhere in a minute and is
the only part an outside yeast lab would want. The feature half drags `reticulate`, a conda
env with `torch`, three Apptainer containers, SGE submit scripts, and ~20 GB of outputs
that only exist on one filesystem, and three of its generators have never run. Shipping
them together means the 12.9 MB package carries the 20 GB package's reputation for being
unrunnable.

*For one.* The feature half's R code is only about 2,500 lines of readers and joiners, and
14 of those files call `is_cache_stale()` and the container accessors, which would have to
be duplicated or form a third package. `load_proteome_wide_features.R` straddles the seam:
it reads `results/rsa/af2_rsa.tsv` (computed) and `results/yeast_alignments/` (reference)
in the same 143 lines. `annotation_variant_utils.R`'s ID construction is needed by both.
And splitting now, before `screenfit`/`beexplore` exist, means guessing a boundary with no
consumer to test it against.

*Recommendation: one package, with the seam expressed as a filename prefix* (`ref_*.R` vs
`feat_*.R`) *and a registry tier, not as two DESCRIPTIONs.* That keeps the option open: if
an outside user ever asks for the reference half alone, the prefix already tells you which
36 files to lift, and the registry tiers already tell you which rows go with them. Splitting
a package in two later is cheap; merging two is not.

**Q2. Where does `annotation_bystander.R` go?** It is parameterised (`positions` is an
argument) but its defaults encode CBE chemistry (window 4-8, C→T) and its tier sets
`{10,16}` / `{3,9,11,12}` were fitted on this screen's synonymous rows. It is also built
entirely out of yeastannot primitives. *Recommendation: editor layer.* A general yeast
package should not ship tier constants derived from one experiment. If a generic version is
wanted later, the right shape is `simulate_window_edits(guides, window, ref, alt, txdb)`
with no tiers, in yeastannot, and the tier table as data in the editor layer.

**Q3. Does `ms_final5` take a dependency on `yeastannot`?** Its contract is about paths, not
packages, and it already depends on `BSgenome.Scerevisiae.UCSC.sacCer3`. Taking the
dependency removes 7.2 MB of duplicated SGD files, `freeze/02` entirely, and two vendored
`R/` files. *Recommendation: yes, after yeastannot has a tagged version.* Pinning matters
here: ms_final5 froze `org.Sc.sgd.db` precisely because its mapping moves twice a year, so
it should pin a yeastannot version for the same reason. Coordinate with whoever is working
`ms_final5` before changing anything there.

**Q4. Does `annotation_off_target.R` belong in a yeast *annotation* package?**
`find_offtargets_vmatch_pam()` is a generic Biostrings protospacer search with an
NGG/NAG PAM filter over any `DNAStringSet`. Nothing about it is CBE or even yeast. It is in
the package today only because this screen needed it. *Recommendation: keep it, in a
`guide/` module, alongside `load_score_features.R` and `load_crispr_tool_scores.R`.* A yeast
genomics package that can tell you where a 20-mer has near-cognate sites is more useful
than one that cannot, and the alternative is a fourth tree for three small files.

**Q5. What is the release identity of the reference?** Everything in §7.1 is
`R64-5-1_20240529` except YeTFaSCo 1.02 and the 2011 phastCons 7-way. If `yeast_reference()`
takes a `release` argument it implies multi-release support that does not exist.
*Recommendation: hardcode one release, name it in the function, and make the argument an
error for any other value until a second release is actually vendored.*

**Q6. Three `tools/` dirs have never produced output** (`gpn`, `eve`, `noncoding_tf`), and
`load_noncoding_tf_signed.R` is a 14-line reader for one of them. *Recommendation: move the
three dirs with yeastannot but mark them `status: scaffold` in the registry, and delete
`load_noncoding_tf_signed.R` and its registry row until `tools/noncoding_tf/` runs.* A
loader for a file that has never existed is not a feature.

**Q7. Which `_screen.qs` caches survive the split?** Fourteen of them exist, five are
missing (§6.8). They are the screened intersection of a reference feature with *this*
library's variants, so they are screen-tier artifacts produced by a yeastannot function.
*Recommendation: yeastannot provides `screen_features(variants, feature)` and never writes;
the caller owns the cache file and its path.* That is also the fix for §6.6.

---

## 9. Effort

Ordered. Each step is verifiable before the next starts, in the ms_final5 style.

| # | step | size | verify |
|---|---|---|---|
| 1 | Package skeleton: `DESCRIPTION` (from `renv.lock` + the measured imports), empty `NAMESPACE`, `_manifest/`, `tools/`, `inst/extdata/`, `R/` | half a day | `R CMD build` on an empty `R/` |
| 2 | Vendor §7.1: 12.9 MB of SGD + YeTFaSCo into `inst/extdata/`, with `CHECKSUMS` and the TxDb-opens assertion from `ms_final5/freeze/02` | half a day | md5s match the source repo; TxDb reports ~6,600 genes |
| 3 | Cut the four edges: split `cache.R` (§6.1), move the 7 accessors out of `full_cbe_export_table.R` (§6.2), leave `guide_annotation_universe.R` and `load_ospred.R` behind (§6.3, §6.4), delete `crispr_match.R` (§6.5) | 1 day | re-run the parser scan; outbound edges from the seed must be zero |
| 4 | Move the 36 generic files + 5 guide files, prefixed `ref_*` / `feat_*` / `guide_*`. No logic changes | 1 day | `devtools::load_all()` on the new tree; byte-compare each moved file against its source |
| 5 | Move `tests/` (15 files), run them against the vendored reference | half a day | all 13 test files pass. `tests/test_annotation_helpers.R` and `tests/testthat/test-annotation-helpers.R` call the same 6 functions but differ in content (md5 `c50e1f7a…` vs `b8360577…`), as do the two bloom-loader files; reconcile rather than assuming one is a copy |
| 6 | Registry: expand `reference` from 3 rows to ~30, one row per §7.2/§7.3 artifact, with `builder` naming the `tools/` dir. Rename `be_*` to `ya_*` | 1-2 days | `be_data_status()` resolves every non-optional row on this machine |
| 7 | Repoint all 48 literal paths in the moved files through the registry. This is the step that makes the contract true | 2-3 days | `grep -nE '"(data\|results\|tools)/' R/` returns nothing; a `check_no_literal_paths.R` modelled on `ms_final5/check_selfcontained.R` (including its `file.path()` joiner and multi-line gluer, both of which caught real escapes there) |
| 8 | Fix §6.6: remove every writable default path | half a day | `library(yeastannot)` from an empty directory creates no files |
| 9 | Declare the API: write `@export` for the 61 measured names, add the 4 front-door functions from §3.3, regenerate `man/` | 1-2 days | `R CMD check` with 0 errors; `NAMESPACE` has no leftover of the current 26 |
| 10 | Move `tools/` groups A and B (22 dirs, ~250 KB tracked). **First narrow the `tools/camformer/` ignore rule** so its 4 authored wrappers survive. Fix the `be_predict_efficiency` orphan gitlink and the `plate-quant`/`plate_quant` name collision before touching either | 1 day | every dir's declared output still resolves through the registry |
| 11 | Install the shim in `analysis/00_setup/load_data.R` (§6.9) | 1 hour | the 22 `analysis/` and 22 `tools/` breaking files run unchanged |
| 12 | Regenerate `PIPELINE_STATUS.md` and `RERUN_ANNOTATIONS_...md` from the registry rather than by hand; both currently carry the same wrong `forecast_be_scores.csv` path | half a day | every path in the generated doc exists on disk, or is marked scaffold |
| 13 | Build the three frozen handoff tables (§5) | 1-2 days | row counts match `cbe_df` / `proteome_wide_universe.qs` |
| 14 | Repoint `ms_final5` (Q3), coordinating with its owner | half a day | its `check_selfcontained.R` still passes; byte-compare its outputs |

Steps 1-5 are mechanical and reversible. Step 7 is the one that takes real time and is the
only one where a silent wrong answer is possible, because a loader that falls back to `NULL`
on a missing path does not fail, it drops a column. That is the exact failure ms_final5
documented twice (`ot_loose = 0` and the RNG-kind mismatch), so byte-compare the output of
every moved loader against the source repo before and after, and do not trust a green run.
