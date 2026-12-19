# yeastannot

Yeast genomics: a GO snapshot that does not move with the installed Bioconductor
release, SGD ORF status, and the R64-5-1 reference everything else annotates
against. This is a library, not a stage. The chain that produces the paper is
[`screenprep`](../screenprep) → [`screenfit`](../screenfit) → `ms_final5`; this
package and [`yeastedit`](../yeastedit) sit alongside it, annotation on one side and
editing mechanism on the other.

Nothing here knows about base editing. `annotate_variants()` takes positions and
alleles and hands back annotation; a CBE screen is one caller and a proteome-wide
scan over every possible yeast SNV is another. The package reads and returns. It
never writes outside a cache directory you name.

## The reference ships inside the package

`inst/extdata` is 17 MB of SGD release **R64-5-1_20240529**: the GFF, a TxDb built
from it, `SGD_features.tab`, `Essential_ORFs.txt`, the ORF coding FASTA, the 5' and
3' UTR FASTAs, and YeTFaSCo 1.02's 244 expert PWMs. `CHECKSUMS` holds an md5 for
every file.

```r
ref <- yeastannot::yeast_reference()   # list(gff, txdb, genome, release, extdata)
```

It resolves through `system.file()`, so it is the same reference from any working
directory and from any package that depends on this one. A `release` other than the
vendored one is an error rather than a silent fallback. The genome itself comes from
`BSgenome.Scerevisiae.UCSC.sacCer3`, which is a `Suggests` — install it before the
first call.

## Install

```r
R CMD INSTALL .
```

Most of the hard dependencies are Bioconductor: `GenomicRanges`, `GenomicFeatures`,
`VariantAnnotation`, `rtracklayer`, `Biostrings`, `AnnotationDbi`, `S4Vectors`,
`IRanges`, `GenomeInfoDb`. `DESCRIPTION` has the full list.

Not every `Suggests` is optional in the path that names it: `ape`, `cubar`,
`epitools`, `parallel`, `purrr` and `readxl` are each called with `::` by the loader
that needs them, so install the ones your entry point reaches. `org.Sc.sgd.db`,
`GO.db` and `phangorn` are guarded and fail with a message naming what is missing.

## What the manuscript takes

Three things, which is the whole role line.

**The GO snapshot.** `org.Sc.sgd.db` ships a new ORF→GO mapping with every
Bioconductor release, twice a year, so the same enrichment script gives different
answers on a different machine. `snapshot_go_annotation()` dumps the mapping in both
direct and DAG-propagated form, with the term names and the versions it came from;
`build_gene2go()` and `go_terms()` then read the snapshot instead of the live
database. `ms_final5/freeze/07_go_annotation.R` takes the snapshot — 94,359 direct
rows, 752,584 propagated, 8,162 terms — and three analysis scripts read it.

The dump is faithful rather than tidy. `AnnotationDbi::select()` returns one row per
GO evidence code, and the duplicates are kept, because collapsing them moves every
enrichment count ever produced against this mapping. De-duplicating is the
consumer's decision to make.

**SGD ORF status.** `load_sgd_orf_status()` returns one row per ORF with the SGD
classification and essential-gene status. A Dubious ORF is never flagged essential,
even when it appears in `Essential_ORFs.txt`: it gets there by antisense overlap
with a verified essential gene, which is a fact about the deletion collection and
not about the ORF.

**The reference tables.** `ms_final5` keeps its own byte-identical copy of the two
SGD files in its freeze and passes the paths explicitly, so its numbers do not
depend on which `yeastannot` is installed. `yeastedit` calls `yeast_reference()` and
`ya_cache()` directly.

## Annotating a variant table

```r
res <- yeastannot::annotate_variants(
  data.frame(id = "v1", chr = "chrI", pos = 1000, REF = "C", ALT = "T"),
  id_col = "id")
```

`predictCoding()` runs over the coding variants and a nearest-gene / noncoding
classifier over the rest; the result is `list(df, conflict_raw,
noncoding_targets_long)`. Substitutions of any length work — multi-base changes are
36% of a typical base-editor callset — and indels do not. The row key is whatever
column you name, and it is carried through without being interpreted.

Two defaults are worth knowing before quoting numbers out of it:

- Noncoding variants are assigned to genes by distance to the **CDS**, not to the
  gene span. SGD annotates UTRs for 5,211 genes and not for the other 1,402, and
  without this the asymmetry decides which gene a variant is called near.
  `assignment = "gene"` restores the older rule, which is what the shipped
  manuscript numbers were produced under.
- UTR calls carry a `utr_source` of `annotated` or `imputed`, because a gene with no
  annotated UTR gets a constant-width window pasted at the CDS boundary.

## Where the rest of the data lives

Everything past the vendored reference — conservation, structure, protein language
model scores, population frequencies, published tables — is far too big to ship.
`data/` and `results/` are symlinks into the pipeline repo, made by `../link_data.sh`
and gitignored. The feature loaders default to paths underneath them, so pass a path
explicitly if your tree is laid out differently.

`R/data_registry.R` is the intended answer to that. Artifacts are declared as rows
with a tier (`screen`, `reference`, `external`), the thing that builds them and a
description, and `be_data()` reads one by name with the root set by an option or an
environment variable. It is a declared API that nothing in the package has been
converted to yet; the loaders still carry their own path defaults.

Screened caches — a reference feature restricted to one variant set, such as PROVEAN
cut down to the variants you asked about — go to `ya_cache_dir()`, which is
`tools::R_user_dir("yeastannot", "cache")` unless an argument, an option or
`YEASTANNOT_CACHE_DIR` says otherwise. Scope it per variant set: the default is one
directory per user, so two screens annotated on the same machine would overwrite
each other's caches.

## tools/

Where reference data is produced, since nothing in `R/` writes. Two download scripts
so far, both pinned. BioGRID is pinned by URL to release 5.0.257 and checked against
a sha256, so a mismatch fails. The UniProt domain table cannot be pinned by URL —
the REST endpoint only ever serves the current release — so that script records the
release it actually received beside the output and warns, rather than fails, when it
has moved past the paper's `2026_01`.

## Reading it

Start with `R/ref_front_door.R`: `yeast_reference()` and `annotate_variants()` are
the two entry points, and the file states what the package does and does not assume
about its caller. Then `R/ref_pc_tracker.R`, the spine — tx→gene map, CDS bounds,
intron, promoter and imputed-UTR ranges, the `predictCoding()` driver and the
noncoding classifier. `R/ref_go.R` and `R/ref_sgd_orf_status.R` are the two the
manuscript calls directly, and both are short.

Files are prefixed by what they are: `ref_` for the organism's own annotation,
`feat_` for a precomputed feature read back in and joined to variants.

`man/` has 141 pages and `NAMESPACE` exports 16. The export list is a
hand-written stub covering the surface other trees actually call; everything else is
internal for now, and `devtools::load_all()` is how the loaders get used in
practice. `tests/` is empty.
