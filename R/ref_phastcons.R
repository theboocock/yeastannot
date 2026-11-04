## load_phastcons.R
##
## Load per-base phastCons 7-way scores from BigWig and join to variants
## via interval overlap.
##
## Canonical path: data/yeast_ref/sacCer3.phastCons7way.bw

#' Load per-base phastCons scores from BigWig.
#'
#' @param path Path to sacCer3.phastCons7way.bw
#' @return data.table with columns: chrom, start, end, phastcons_score
#'   (chrom has "chr" prefix stripped to match CBE Roman-numeral format)
load_phastcons <- function(
  path = "data/yeast_ref/sacCer3.phastCons7way.bw"
) {
  if (!file.exists(path)) {
    message("phastCons BigWig not found at: ", path)
    return(NULL)
  }
  message("Loading phastCons scores from BigWig: ", path)
  gr <- rtracklayer::import.bw(path)
  data.table::data.table(
    chrom           = sub("^chr", "", as.character(GenomicRanges::seqnames(gr))),
    start           = GenomicRanges::start(gr),
    end             = GenomicRanges::end(gr),
    phastcons_score = gr$score
  )
}

#' Assign phastCons scores to a CBE variant table via interval overlap.
#'
#' Uses data.table::foverlaps(). Variants inside a conserved element receive
#' the element's averageCons score; all others receive 0.
#' When a variant overlaps multiple elements the highest score is used.
#'
#' @param df          data.table with columns chr (Roman numeral) and pos (integer)
#' @param phastcons   Output of load_phastcons()
#' @return df with phastcons_score column added
join_phastcons <- function(df, phastcons) {
  if (is.null(phastcons)) return(df)
  df       <- data.table::as.data.table(df)
  elements <- data.table::as.data.table(phastcons)

  ## strip "chr" from df$chr if present (defensive)
  var_dt <- data.table::data.table(
    gUID    = df$gUID,
    chrom   = sub("^chr", "", df$chr),
    start   = as.integer(df$pos),
    end     = as.integer(df$pos)
  )

  data.table::setkey(elements, chrom, start, end)
  data.table::setkey(var_dt,   chrom, start, end)

  hits <- data.table::foverlaps(
    var_dt, elements,
    by.x = c("chrom", "start", "end"),
    by.y = c("chrom", "start", "end"),
    type = "within", nomatch = NA
  )

  ## take highest score per variant; unmatched → 0
  scores <- hits[, .(
    phastcons_score = max(phastcons_score, na.rm = TRUE)
  ), by = gUID]
  scores[is.infinite(phastcons_score), phastcons_score := 0]
  scores[is.na(phastcons_score),       phastcons_score := 0]

  merge(df, scores, by = "gUID", all.x = TRUE)[
    is.na(phastcons_score), phastcons_score := 0
  ]
}
