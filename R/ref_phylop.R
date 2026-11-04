load_phylop <- function(path = "data/variant_annotations/phyloP_332.RDS") {
  df <- readRDS(path)
  data.table::setnames(df, "val", "phylop_score")
  df
}
