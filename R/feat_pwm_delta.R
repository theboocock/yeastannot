## load_pwm_delta.R
##
## Per-variant directional Δ-PWM features from YeTFaSCo expert PWMs (244 motifs).
## For each vcf_id, scores all length-w subwindows containing the variant
## position on both strands for REF and ALT alleles, then summarises:
##   pwm_delta_<motif>     wide per-motif Δ (ALT − REF, best REF-placement)
##   pwm_delta_loss_max    min over motifs (most negative Δ; loss-of-binding)
##   pwm_delta_gain_max    max over motifs (most positive Δ; gain-of-binding)
##   pwm_loss_tf / gain_tf which motif carried it
##   pwm_n_hits            number of motifs with REF score above p<1e-4 threshold

## LAZY, not a constant. This was a top-level `PWM_DIR <- "data/yetfasco/..."`,
## which is fine for a literal but not for a call: R sources R/*.R alphabetically,
## so feat_pwm_delta.R runs before ref_front_door.R defines ya_extdata(), and a
## top-level call to it fails the whole package load. Defaults are evaluated when
## the function runs, which is after everything is defined.
pwm_dir <- function() ya_extdata("yetfasco_1.02", "ALIGNED_ENOLOGO_FORMAT_PWMS")
## Lazy, for the same reason pwm_dir() is: R sources R/*.R alphabetically, so
## feat_* runs before ref_front_door.R defines ya_cache(), and a top-level call
## to it fails the whole package load.
pwm_thresh_cache    <- function() ya_cache("pwm_thresholds.qs")
pwm_delta_snv_cache <- function() ya_cache("pwm_delta_snv.qs")
pwm_delta_mnv_cache <- function() ya_cache("pwm_delta_mnv.qs")

.BASE_IDX <- c(A = 1L, C = 2L, G = 3L, T = 4L)

#' Parse YeTFaSCo .pwm files (log-odds, 4 rows ATGC).
#'
#' @return named list of 4×w numeric matrices, rows ACGT, columns = motif positions.
load_yetfasco_pwms <- function(dir = pwm_dir()) {
  files <- list.files(dir, "\\.pwm$", full.names = TRUE)
  if (!length(files)) stop("No .pwm files in ", dir)
  out <- lapply(files, function(f) {
    df <- read.table(f, row.names = 1, header = FALSE, check.names = FALSE)
    m <- as.matrix(df)
    rownames(m) <- toupper(rownames(m))
    m <- m[c("A", "C", "G", "T"), , drop = FALSE]
    m[m < -20] <- -20  # YeTFaSCo uses ~-800 sentinel; clip for TFMPvalue stability
    m
  })
  names(out) <- sub("\\.pwm$", "", basename(files))
  out
}

#' Compute per-PWM score threshold by empirical sampling.
#'
#' Samples n_samp k-mers from the background composition, scores each with the
#' PWM, returns the (1 - pvalue) quantile. Fast (~1 s per motif regardless of
#' width); cached.
pwm_thresholds <- function(pwms,
                           pvalue = 1e-4,
                           bg = c(A = 0.31, C = 0.19, G = 0.19, T = 0.31),
                           n_samp = 1e6,
                           cache = pwm_thresh_cache(),
                           force = FALSE,
                           seed = 42L) {
  if (!force && file.exists(cache)) {
    th <- qs2::qs_read(cache)
    if (identical(sort(names(th)), sort(names(pwms))) &&
        isTRUE(attr(th, "pvalue") == pvalue)) {
      return(th)
    }
  }
  message("Sampling empirical PWM thresholds (p=", pvalue, ", n=", n_samp,
          ") for ", length(pwms), " motifs...")
  set.seed(seed)
  max_w <- max(vapply(pwms, ncol, integer(1)))
  ## sample one big pool of bases once; reuse across motifs
  pool <- sample.int(4L, n_samp + max_w - 1L, replace = TRUE, prob = bg)
  th <- vapply(pwms, function(m) {
    w <- ncol(m)
    ## sliding score across the pool gives n_samp windows
    sc <- numeric(n_samp)
    for (k in seq_len(w)) sc <- sc + m[cbind(pool[k:(k + n_samp - 1L)], k)]
    unname(quantile(sc, probs = 1 - pvalue, names = FALSE))
  }, numeric(1))
  attr(th, "pvalue") <- pvalue
  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(th, cache)
  th
}

#' Encode a DNA string to integer codes (1..4 for ACGT, NA for non-ACGT).
.encode_dna <- function(s) {
  v <- .BASE_IDX[strsplit(s, "", fixed = TRUE)[[1]]]
  unname(v)
}

#' Reverse-complement an integer-coded sequence (1=A,2=C,3=G,4=T).
.rc_int <- function(v) rev(c(4L, 3L, 2L, 1L)[v])

#' Score every subwindow of a PWM that overlaps positions [var_start, var_end]
#' within a sequence (single PWM; kept for backward compatibility / tests).
.score_subwindows <- function(seq_int, m, var_start, var_end) {
  w <- ncol(m); L <- length(seq_int)
  start_min <- max(1L, var_start - w + 1L)
  start_max <- min(L - w + 1L, var_end)
  if (start_max < start_min) return(numeric(0))
  starts <- start_min:start_max
  vapply(starts, function(s) {
    win <- seq_int[s:(s + w - 1L)]
    if (anyNA(win)) return(NA_real_)
    sum(m[cbind(win, seq_len(w))])
  }, numeric(1))
}

#' Score all subwindows × all PWMs (same width) in one vectorized pass.
#'
#' @param seq_int   integer base codes (1..4 for ACGT, NA otherwise).
#' @param pwm_stack array 4 × w × k of log-odds values.
#' @param starts    integer subwindow start positions (1-indexed in seq_int).
#' @return numeric matrix of dim n_starts × k (NA where any base in the
#'   subwindow is NA).
.score_subwindows_vec <- function(seq_int, pwm_stack, starts) {
  w <- dim(pwm_stack)[2L]; k <- dim(pwm_stack)[3L]; n <- length(starts)
  if (!n) return(matrix(NA_real_, 0L, k))
  scores <- matrix(0, n, k)
  na_mask <- logical(n)
  for (p in seq_len(w)) {
    bases <- seq_int[starts + p - 1L]
    bad <- is.na(bases)
    na_mask <- na_mask | bad
    bases[bad] <- 1L
    ## pwm_stack[bases, p, ] is n × k; sum into running total
    scores <- scores + pwm_stack[bases, p, , drop = TRUE]
  }
  if (any(na_mask)) scores[na_mask, ] <- NA_real_
  scores
}

#' Group PWMs by width into stacked arrays (one 4 × w × k_w array per width).
.split_pwms_by_width <- function(pwms, thresh) {
  widths <- vapply(pwms, ncol, integer(1))
  by_w <- split(seq_along(pwms), widths)
  lapply(by_w, function(idx) {
    nm  <- names(pwms)[idx]
    w   <- ncol(pwms[[idx[1]]])
    arr <- array(0, dim = c(4L, w, length(idx)),
                 dimnames = list(c("A","C","G","T"), NULL, nm))
    for (j in seq_along(idx)) arr[,, j] <- pwms[[idx[j]]]
    list(stack = arr, names = nm, thresh = unname(thresh[nm]), w = w)
  })
}

#' Per-variant Δ-PWM for all motifs.
#'
#' @param vcf_id    "chrI:pos:REF:ALT"
#' @param pwms      list from load_yetfasco_pwms()
#' @param thresh    named numeric (per-motif REF-score cutoff)
#' @param genome    BSgenome object (sacCer3)
#' @param max_w     max motif width across pwms (cached at outer level)
#' @return data.table: motif, delta, ref_score, is_hit  (one row per motif
#'   with non-NA delta; motifs with no informative subwindow dropped).
score_pwm_delta_variant <- function(chrom, pos, ref, alt,
                                    pwms = NULL, thresh = NULL,
                                    genome, max_w,
                                    pwm_groups = NULL) {
  pos <- as.integer(pos)
  if (nchar(ref) != nchar(alt) || nchar(ref) < 1L) return(NULL)
  L_var <- nchar(ref)

  if (!chrom %in% GenomeInfoDb::seqnames(genome)) return(NULL)
  chrlen <- GenomeInfoDb::seqlengths(genome)[[chrom]]
  win_start <- pos - (max_w - 1L)
  win_end   <- pos + L_var - 1L + (max_w - 1L)
  if (win_start < 1L || win_end > chrlen) return(NULL)

  ref_seq <- as.character(BSgenome::getSeq(genome, chrom, win_start, win_end))
  var_start <- max_w
  var_end   <- max_w + L_var - 1L
  if (substr(ref_seq, var_start, var_end) != ref) return(NULL)
  alt_seq <- ref_seq
  substr(alt_seq, var_start, var_end) <- alt

  ref_fwd <- .encode_dna(ref_seq)
  alt_fwd <- .encode_dna(alt_seq)
  ref_rev <- .rc_int(ref_fwd); alt_rev <- .rc_int(alt_fwd)
  L_win <- length(ref_fwd)
  var_start_rev <- L_win - var_end   + 1L
  var_end_rev   <- L_win - var_start + 1L

  if (is.null(pwm_groups)) {
    if (is.null(pwms) || is.null(thresh))
      stop("provide either pwm_groups or (pwms + thresh)")
    pwm_groups <- .split_pwms_by_width(pwms, thresh)
  }

  out <- vector("list", length(pwm_groups))
  for (gi in seq_along(pwm_groups)) {
    g <- pwm_groups[[gi]]; w <- g$w; stk <- g$stack
    sf_start <- max(1L, var_start - w + 1L)
    sf_end   <- min(L_win - w + 1L, var_end)
    sr_start <- max(1L, var_start_rev - w + 1L)
    sr_end   <- min(L_win - w + 1L, var_end_rev)
    starts_f <- if (sf_end >= sf_start) sf_start:sf_end else integer(0)
    starts_r <- if (sr_end >= sr_start) sr_start:sr_end else integer(0)

    ref_mat_f <- .score_subwindows_vec(ref_fwd, stk, starts_f)
    alt_mat_f <- .score_subwindows_vec(alt_fwd, stk, starts_f)
    ref_mat_r <- .score_subwindows_vec(ref_rev, stk, starts_r)
    alt_mat_r <- .score_subwindows_vec(alt_rev, stk, starts_r)
    ref_mat <- rbind(ref_mat_f, ref_mat_r)
    alt_mat <- rbind(alt_mat_f, alt_mat_r)
    if (!nrow(ref_mat)) next

    ## per-motif best REF placement
    best <- max.col(t(ifelse(is.na(ref_mat), -Inf, ref_mat)), ties.method = "first")
    rs   <- ref_mat[cbind(best, seq_len(ncol(ref_mat)))]
    as_  <- alt_mat[cbind(best, seq_len(ncol(alt_mat)))]
    keep <- !is.na(rs)
    if (!any(keep)) next
    out[[gi]] <- data.table::data.table(
      motif     = g$names[keep],
      delta     = as_[keep] - rs[keep],
      ref_score = rs[keep],
      is_hit    = rs[keep] >= g$thresh[keep]
    )
  }
  out <- out[!vapply(out, is.null, logical(1))]
  if (!length(out)) return(NULL)
  data.table::rbindlist(out)
}

## ----- shared scorer: per-variant long format -------------------------------

#' Score a data.table of variants (chrom, pos, ref, alt) and return long format.
#' Each row of `dt` is scored as a single event (any length, ref/alt same length).
#' Reports progress every chunk_size variants.
.score_variant_dt <- function(dt, pwms, thresh, genome, max_w, ncores,
                              chunk_size = 5000L) {
  N <- nrow(dt)
  message("Scoring Δ-PWM for ", N, " variants × ", length(pwms),
          " motifs on ", ncores, " cores (chunks of ", chunk_size, ")...")
  pwm_groups <- .split_pwms_by_width(pwms, thresh)
  chunks <- split(seq_len(N), ceiling(seq_len(N) / chunk_size))
  t0 <- Sys.time()
  out <- vector("list", length(chunks))
  for (ci in seq_along(chunks)) {
    idx <- chunks[[ci]]
    sub <- dt[idx]
    res <- parallel::mclapply(seq_len(nrow(sub)), function(i) {
      r <- sub[i]
      o <- score_pwm_delta_variant(r$chrom, r$pos, r$ref, r$alt,
                                   genome = genome, max_w = max_w,
                                   pwm_groups = pwm_groups)
      if (is.null(o)) return(NULL)
      o[, variant_id := r$variant_id]
      o
    }, mc.cores = ncores)
    out[[ci]] <- data.table::rbindlist(res)
    done <- max(idx); pct <- round(100 * done / N, 1)
    elapsed <- as.numeric(Sys.time() - t0, units = "mins")
    eta <- elapsed * (N - done) / max(done, 1L)
    message(sprintf("  [%5d / %d  %5.1f%%]  elapsed %.1f min  eta %.1f min",
                    done, N, pct, elapsed, eta))
  }
  data.table::rbindlist(out)
}

#' Per-variant summary from long-format scores.
.summarize_long <- function(long) {
  long[, {
    hits <- is_hit & !is.na(delta)
    if (!any(hits)) {
      list(pwm_delta_loss_max = 0, pwm_delta_gain_max = 0,
           pwm_loss_tf = NA_character_, pwm_gain_tf = NA_character_,
           pwm_n_hits = 0L)
    } else {
      d <- delta[hits]; mo <- motif[hits]
      list(pwm_delta_loss_max = min(d, 0),
           pwm_delta_gain_max = max(d, 0),
           pwm_loss_tf = if (min(d) < 0) mo[which.min(d)] else NA_character_,
           pwm_gain_tf = if (max(d) > 0) mo[which.max(d)] else NA_character_,
           pwm_n_hits  = length(d))
    }
  }, by = variant_id]
}

#' Wide per-motif Δ table (hit motifs only, "pwm_delta_<motif>" columns).
.wide_motif_delta <- function(long) {
  hit_motifs <- unique(long[is_hit == TRUE, motif])
  if (!length(hit_motifs)) return(NULL)
  long_hits <- long[motif %in% hit_motifs]
  wide <- data.table::dcast(long_hits, variant_id ~ motif,
                            value.var = "delta", fill = NA_real_)
  data.table::setnames(wide, setdiff(names(wide), "variant_id"),
                       paste0("pwm_delta_", setdiff(names(wide), "variant_id")))
  wide
}

## ----- builder: per-component-SNV table (keyed on vcf_id) ------------------

#' Build per-SNV Δ-PWM table.
#'
#' @param snv_dt data.table with columns chrom, pos, ref, alt (all length-1).
#'   `vcf_id` will be constructed as chrom:pos:ref:alt and used as the key.
#' @return data.table keyed by vcf_id with summary + per-motif wide columns.
build_pwm_delta_snv_table <- function(snv_dt,
                                      pwm_dir = pwm_dir(),
                                      cache   = pwm_delta_snv_cache(),
                                      ncores  = max(1L, parallel::detectCores() - 1L),
                                      force   = FALSE) {
  snv_dt <- unique(data.table::as.data.table(snv_dt)[, .(chrom, pos = as.integer(pos),
                                                         ref, alt)])
  snv_dt[, variant_id := paste(chrom, pos, ref, alt, sep = ":")]

  if (!force && file.exists(cache)) {
    res <- qs2::qs_read(cache)
    if (all(snv_dt$variant_id %in% res$vcf_id)) {
      message("Loading SNV PWM Δ from cache: ", cache)
      return(res[vcf_id %in% snv_dt$variant_id])
    }
  }
  if (!requireNamespace("BSgenome.Scerevisiae.UCSC.sacCer3", quietly = TRUE))
    stop("BiocManager::install('BSgenome.Scerevisiae.UCSC.sacCer3')")
  genome <- BSgenome.Scerevisiae.UCSC.sacCer3::BSgenome.Scerevisiae.UCSC.sacCer3

  pwms   <- load_yetfasco_pwms(pwm_dir)
  thresh <- pwm_thresholds(pwms)
  max_w  <- max(vapply(pwms, ncol, integer(1)))

  long <- .score_variant_dt(snv_dt, pwms, thresh, genome, max_w, ncores)
  if (!nrow(long)) {
    res <- snv_dt[, .(vcf_id = variant_id, chrom, pos, ref, alt)]
    attr(res, "long") <- long
    qs2::qs_save(res, cache); return(res)
  }
  sum_dt <- .summarize_long(long)
  wide   <- .wide_motif_delta(long)

  res <- snv_dt[, .(vcf_id = variant_id, chrom, pos, ref, alt)]
  res <- merge(res, sum_dt, by.x = "vcf_id", by.y = "variant_id", all.x = TRUE)
  if (!is.null(wide))
    res <- merge(res, wide, by.x = "vcf_id", by.y = "variant_id", all.x = TRUE)
  data.table::setkey(res, vcf_id)

  ## stash long-format so build_pwm_delta_mnv_table() can reuse without rescoring
  attr(res, "long") <- long

  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(res, cache)
  message("Saved SNV PWM Δ: ", cache, " (", nrow(res), " SNVs, ",
          ncol(res), " cols)")
  res
}

## ----- builder: per-MNV table (full + min-of-components) -------------------

#' Expand an MNV row to its component SNV positions where ref != alt.
.mnv_components <- function(chrom, pos, REF, ALT) {
  L <- nchar(REF)
  parts <- data.table::data.table(
    chrom = chrom,
    pos   = pos + seq_len(L) - 1L,
    ref   = strsplit(REF, "", fixed = TRUE)[[1]],
    alt   = strsplit(ALT, "", fixed = TRUE)[[1]]
  )
  parts <- parts[ref != alt]
  parts[, vcf_id := paste(chrom, pos, ref, alt, sep = ":")]
  parts
}

#' Build per-MNV Δ-PWM table with both `_full` (MNV-as-event) and `_min`
#' (most-deleterious component) summaries.
#'
#' @param mnv_dt data.table with columns chrom, pos, REF, ALT (any same length).
#' @param snv_table optional pre-built SNV table; if NULL, built on the fly
#'   from the union of MNV components.
#' @return data.table keyed by mnv_id (chrom:pos:REF:ALT) with summary columns
#'   suffixed `_full` and `_min`, plus per-motif wide columns from the full
#'   MNV scoring, and a list-column `component_vcf_ids`.
build_pwm_delta_mnv_table <- function(mnv_dt,
                                      snv_table = NULL,
                                      pwm_dir = pwm_dir(),
                                      cache   = pwm_delta_mnv_cache(),
                                      ncores  = max(1L, parallel::detectCores() - 1L),
                                      force   = FALSE) {
  mnv_dt <- unique(data.table::as.data.table(mnv_dt)[, .(chrom,
                                                         pos = as.integer(pos),
                                                         ref = REF, alt = ALT)])
  mnv_dt <- mnv_dt[nchar(ref) == nchar(alt) & nchar(ref) >= 1L]
  mnv_dt[, variant_id := paste(chrom, pos, ref, alt, sep = ":")]

  if (!force && file.exists(cache)) {
    res <- qs2::qs_read(cache)
    if (all(mnv_dt$variant_id %in% res$mnv_id)) {
      message("Loading MNV PWM Δ from cache: ", cache)
      return(res[mnv_id %in% mnv_dt$variant_id])
    }
  }
  if (!requireNamespace("BSgenome.Scerevisiae.UCSC.sacCer3", quietly = TRUE))
    stop("BiocManager::install('BSgenome.Scerevisiae.UCSC.sacCer3')")
  genome <- BSgenome.Scerevisiae.UCSC.sacCer3::BSgenome.Scerevisiae.UCSC.sacCer3

  pwms   <- load_yetfasco_pwms(pwm_dir)
  thresh <- pwm_thresholds(pwms)
  max_w  <- max(vapply(pwms, ncol, integer(1)))

  ## ---- full MNV scoring
  long_full <- .score_variant_dt(mnv_dt, pwms, thresh, genome, max_w, ncores)
  sum_full  <- if (nrow(long_full)) .summarize_long(long_full) else
    data.table::data.table(variant_id = character())
  wide_full <- if (nrow(long_full)) .wide_motif_delta(long_full) else NULL

  ## ---- component SNV scoring → min summaries
  comps <- mnv_dt[, .mnv_components(chrom, pos, ref, alt),
                  by = .(mnv_id = variant_id)]
  if (is.null(snv_table)) {
    snv_long_input <- unique(comps[, .(chrom, pos, ref, alt)])
    snv_long_input[, variant_id := paste(chrom, pos, ref, alt, sep = ":")]
    long_snv <- .score_variant_dt(snv_long_input, pwms, thresh, genome, max_w, ncores)
  } else {
    ## reuse pre-built SNV long-format if attached; otherwise fall back to summaries only
    if (!is.null(attr(snv_table, "long")))
      long_snv <- attr(snv_table, "long")
    else
      stop("snv_table provided but no long-format attribute; pass NULL to rebuild.")
  }

  ## roll up: per MNV, per motif, take min(delta) across component SNVs
  comp_long <- merge(comps[, .(mnv_id, variant_id = vcf_id)],
                     long_snv, by = "variant_id", allow.cartesian = TRUE)
  comp_long[, variant_id := mnv_id]  # re-key as mnv_id for shared summarizer
  comp_long[, mnv_id := NULL]
  comp_long_agg <- comp_long[, .(delta = delta[which.max(abs(delta))],
                                 ref_score = max(ref_score, na.rm = TRUE),
                                 is_hit   = any(is_hit)),
                             by = .(variant_id, motif)]
  sum_min <- .summarize_long(comp_long_agg)

  ## rename summary cols with suffixes
  rename_suffix <- function(dt, suf) {
    cols <- setdiff(names(dt), "variant_id")
    data.table::setnames(dt, cols, paste0(cols, suf))
    dt
  }
  sum_full <- rename_suffix(data.table::copy(sum_full), "_full")
  sum_min  <- rename_suffix(data.table::copy(sum_min),  "_min")

  res <- mnv_dt[, .(mnv_id = variant_id, chrom, pos, REF = ref, ALT = alt)]
  res <- merge(res, sum_full, by.x = "mnv_id", by.y = "variant_id", all.x = TRUE)
  res <- merge(res, sum_min,  by.x = "mnv_id", by.y = "variant_id", all.x = TRUE)
  if (!is.null(wide_full))
    res <- merge(res, wide_full, by.x = "mnv_id", by.y = "variant_id", all.x = TRUE)

  ## attach component vcf_id list-column
  comp_ids <- comps[, .(component_vcf_ids = list(vcf_id)), by = mnv_id]
  res <- merge(res, comp_ids, by = "mnv_id", all.x = TRUE)
  data.table::setkey(res, mnv_id)

  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  qs2::qs_save(res, cache)
  message("Saved MNV PWM Δ: ", cache, " (", nrow(res), " MNVs, ",
          ncol(res), " cols)")
  res
}
