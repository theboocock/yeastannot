read_fasta_headers <- function(path) {
  con <- unz(path, filename = unzip(path, list = TRUE)$Name[grepl("\\.fsa$", unzip(path, list = TRUE)$Name)][1])
  on.exit(close(con), add = TRUE)
  x <- readLines(con, warn = FALSE)
  x[grepl("^>", x)]
}

parse_utr_headers <- function(headers, utr_type, source_label) {
  hdr <- sub("^>", "", headers)
  range_match <- stringr::str_match(hdr, "range=([^:]+):(\\d+)-(\\d+)")
  strand_match <- stringr::str_match(hdr, "strand=([+-])")
  id_match <- stringr::str_match(hdr, ".*?((Y[A-Z]{2}\\d{3}[WC](?:-[A-Z])?_id\\d+))_")

  df <- data.frame(
    utr_id = hdr,
    seqname = range_match[, 2],
    start = as.integer(range_match[, 3]),
    end = as.integer(range_match[, 4]),
    strand = strand_match[, 2],
    tx_id = id_match[, 2],
    stringsAsFactors = FALSE
  )
  df$GENEID <- sub("_id\\d+$", "", df$tx_id)
  df$utr_type <- utr_type
  df$utr_source <- source_label
  df <- df[!is.na(df$seqname) & !is.na(df$start) & !is.na(df$end) & !is.na(df$GENEID), ]

  GenomicRanges::GRanges(
    seqnames = df$seqname,
    ranges = IRanges::IRanges(start = df$start, end = df$end),
    strand = df$strand,
    GENEID = df$GENEID,
    tx_id = df$tx_id,
    utr_id = df$utr_id,
    utr_type = df$utr_type,
    utr_source = df$utr_source
  )
}

load_yeast_utrs <- function(
  five_prime_path = ya_extdata("SGD_all_ORFs_5prime_UTRs.fsa.zip"),
  three_prime_path = ya_extdata("SGD_all_ORFs_3prime_UTRs.fsa.zip")
) {
  stopifnot(file.exists(five_prime_path), file.exists(three_prime_path))

  list(
    five_prime = parse_utr_headers(
      read_fasta_headers(five_prime_path),
      utr_type = "five_prime_UTR",
      source_label = basename(five_prime_path)
    ),
    three_prime = parse_utr_headers(
      read_fasta_headers(three_prime_path),
      utr_type = "three_prime_UTR",
      source_label = basename(three_prime_path)
    )
  )
}
