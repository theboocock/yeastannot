default_3000_vcf_path <- function(path = "data/3000/output_multi_allelic.vcf.gz") {
  path
}

require_3000_phylo_package <- function(pkg, fn) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      "Package '", pkg, "' is required for `", fn, "()`.",
      " Install it before building or plotting the 3,000-strain tree."
    )
  }
  invisible(TRUE)
}

load_3000_strain_summary <- function(path = "data/3000/strain_summary.xlsx") {
  readxl::read_xlsx(path)
}

check_3000_vcf_index <- function(
  vcf_path = default_3000_vcf_path()
) {
  idx_tbi <- paste0(vcf_path, ".tbi")
  idx_csi <- paste0(vcf_path, ".csi")
  if (!file.exists(idx_tbi) && !file.exists(idx_csi)) {
    stop(
      "Indexed random access requires a VCF index. Missing both '", idx_tbi,
      "' and '", idx_csi, "'. Create one with `tabix -p vcf ", vcf_path, "`."
    )
  }
  invisible(TRUE)
}

get_3000_vcf_samples <- function(
  vcf_path = default_3000_vcf_path()
) {
  check_3000_vcf_index(vcf_path)
  out <- system(paste("bcftools query -l", shQuote(vcf_path)), intern = TRUE)
  out[nzchar(out)]
}

build_3000_sample_metadata <- function(
  strain_summary = load_3000_strain_summary(),
  vcf_samples = get_3000_vcf_samples()
) {
  sample_lookup <- build_3000_sample_clade_lookup(
    strain_summary = strain_summary,
    vcf_samples = vcf_samples
  )

  tibble::tibble(sample = vcf_samples) %>%
    dplyr::left_join(sample_lookup, by = "sample")
}

build_3000_sample_clade_lookup <- function(
  strain_summary = load_3000_strain_summary(),
  vcf_samples = get_3000_vcf_samples()
) {
  strain_summary %>%
    dplyr::transmute(
      sample = StandardizedName,
      strain_name = StrainName,
      paper = Paper,
      sra = SRA,
      geographic_origin = GeographicOrigin,
      eco_origin = EcoOrigin,
      country = Country,
      continent = Continent,
      clade = Clade,
      superclade = SuperClade,
      ploidy = Ploidy,
      zygosity = Zygosity,
      aneuploidy = Aneuploidy
    ) %>%
    dplyr::filter(sample %in% vcf_samples)
}

.bcftools_query <- function(args, fmt, vcf_path) {
  cmd <- paste(
    "bcftools query",
    paste(args, collapse = " "),
    "-f", shQuote(fmt),
    shQuote(vcf_path)
  )
  out <- system(cmd, intern = TRUE, ignore.stderr = FALSE)
  status <- attr(out, "status")
  if (!is.null(status) && status != 0) {
    stop(paste(out, collapse = "\n"))
  }
  out[nzchar(out)]
}

normalize_3000_chrom <- function(chrom) {
  roman_to_arabic <- c(
    I = "1", II = "2", III = "3", IV = "4", V = "5",
    VI = "6", VII = "7", VIII = "8", IX = "9", X = "10",
    XI = "11", XII = "12", XIII = "13", XIV = "14", XV = "15",
    XVI = "16"
  )
  out <- as.character(chrom)
  out <- sub("^chr", "", out)
  matched <- roman_to_arabic[out]
  out <- ifelse(!is.na(matched), paste0("chromosome", matched), paste0("chromosome", out))
  out
}

build_3000_variant_key <- function(chrom, pos, ref, alt) {
  paste(normalize_3000_chrom(chrom), pos, ref, alt, sep = ":")
}

parse_3000_gt <- function(gt) {
  gt <- as.character(gt)
  gt[gt %in% c(".", "./.", ".|.", ".\\.", "")] <- NA_character_
  gt <- sub(":.*$", "", gt)

  out <- rep(NA_real_, length(gt))
  valid <- !is.na(gt)
  if (!any(valid)) {
    return(out)
  }

  alleles <- strsplit(gt[valid], "[/|]")
  out[valid] <- vapply(alleles, function(x) {
    if (length(x) == 0 || any(x %in% c(".", ""))) {
      return(NA_real_)
    }
    suppressWarnings(sum(as.numeric(x)))
  }, numeric(1))

  out
}

flip_3000_alt_to_minor <- function(gt_matrix) {
  if (!is.matrix(gt_matrix) || ncol(gt_matrix) == 0) {
    return(gt_matrix)
  }

  af <- colMeans(gt_matrix / 2, na.rm = TRUE)
  flip_idx <- which(!is.na(af) & af > 0.5)
  if (length(flip_idx) > 0) {
    gt_matrix[, flip_idx] <- 2 - gt_matrix[, flip_idx]
  }
  gt_matrix
}

compute_3000_pairwise_distance <- function(gt_matrix) {
  if (!is.matrix(gt_matrix)) {
    stop("`gt_matrix` must be a numeric matrix with samples in rows.")
  }

  n <- nrow(gt_matrix)
  if (n == 0) {
    stop("`gt_matrix` has no samples.")
  }

  out <- matrix(0, nrow = n, ncol = n)
  rownames(out) <- rownames(gt_matrix)
  colnames(out) <- rownames(gt_matrix)

  for (i in seq_len(n)) {
    gi <- gt_matrix[i, ]
    if (i == n) {
      next
    }
    for (j in seq.int(i + 1, n)) {
      gj <- gt_matrix[j, ]
      keep <- !is.na(gi) & !is.na(gj)
      if (!any(keep)) {
        dist_ij <- NA_real_
      } else {
        dist_ij <- mean(abs(gi[keep] - gj[keep]) / 2)
      }
      out[i, j] <- dist_ij
      out[j, i] <- dist_ij
    }
  }

  out
}

filter_3000_genotype_matrix <- function(
  gt_matrix,
  variant_info,
  min_maf = NULL,
  max_missing = NULL,
  drop_all_na = TRUE,
  maf_minor = TRUE
) {
  if (!is.matrix(gt_matrix) || ncol(gt_matrix) == 0) {
    return(list(genotype = gt_matrix, variant_info = variant_info))
  }

  keep <- rep(TRUE, ncol(gt_matrix))

  if (drop_all_na) {
    keep <- keep & (colSums(!is.na(gt_matrix)) > 0)
  }

  missing_prop <- colMeans(is.na(gt_matrix))
  if (!is.null(max_missing)) {
    keep <- keep & (missing_prop <= max_missing)
  }

  af <- colMeans(gt_matrix / 2, na.rm = TRUE)
  maf <- pmin(af, 1 - af)
  if (!is.null(min_maf)) {
    keep <- keep & !is.na(maf) & (maf >= min_maf)
  }

  gt_matrix <- gt_matrix[, keep, drop = FALSE]
  variant_info <- variant_info[keep, , drop = FALSE]

  if (maf_minor && ncol(gt_matrix) > 0) {
    gt_matrix <- flip_3000_alt_to_minor(gt_matrix)
  }

  list(
    genotype = gt_matrix,
    variant_info = variant_info
  )
}

query_3000_genotypes <- function(
  vcf_path = default_3000_vcf_path(),
  regions = NULL,
  max_variants = NULL,
  samples = NULL,
  biallelic_only = TRUE,
  snps_only = TRUE,
  min_maf = NULL,
  max_missing = NULL,
  maf_minor = TRUE,
  drop_all_na = TRUE
) {
  check_3000_vcf_index(vcf_path)

  sample_ids <- get_3000_vcf_samples(vcf_path)
  if (!is.null(samples)) {
    sample_ids <- intersect(sample_ids, as.character(samples))
    if (length(sample_ids) == 0) {
      stop("None of the requested samples were found in the VCF.")
    }
  }

  cmd <- c("bcftools", "query")
  if (biallelic_only || snps_only) {
    include_terms <- character(0)
    if (biallelic_only) {
      include_terms <- c(include_terms, "N_ALT=1")
    }
    if (snps_only) {
      include_terms <- c(include_terms, "TYPE=\"snp\"")
    }
    cmd <- c(cmd, "-i", paste(include_terms, collapse = " && "))
  }
  if (!is.null(regions)) {
    cmd <- c(cmd, "-r", paste(regions, collapse = ","))
  }
  if (!is.null(samples)) {
    cmd <- c(cmd, "-s", paste(sample_ids, collapse = ","))
  }
  out <- tryCatch(
    .bcftools_query(cmd[-1], "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", vcf_path),
    error = function(e) stop("Failed to query genotypes from VCF: ", conditionMessage(e))
  )
  if (length(out) == 0) {
    return(list(
      genotype = matrix(numeric(0), nrow = length(sample_ids), ncol = 0,
        dimnames = list(sample_ids, character(0))
      ),
      variant_info = tibble::tibble()
    ))
  }

  parsed <- lapply(out, function(line) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(fields) < 5) {
      return(NULL)
    }
    list(
      chrom = fields[1],
      pos = as.integer(fields[2]),
      ref = fields[3],
      alt = fields[4],
      gt = fields[-(1:4)]
    )
  })
  parsed <- parsed[!vapply(parsed, is.null, logical(1))]

  if (!is.null(max_variants) && length(parsed) > max_variants) {
    parsed <- parsed[seq_len(max_variants)]
  }

  variant_info <- tibble::tibble(
    CHROM = vapply(parsed, `[[`, character(1), "chrom"),
    POS = vapply(parsed, `[[`, integer(1), "pos"),
    REF = vapply(parsed, `[[`, character(1), "ref"),
    ALT = vapply(parsed, `[[`, character(1), "alt")
  ) %>%
    dplyr::mutate(
      variant_key = build_3000_variant_key(CHROM, POS, REF, ALT)
    )

  gt_matrix <- vapply(parsed, function(x) {
    parse_3000_gt(x$gt)
  }, numeric(length(sample_ids)))

  if (!is.matrix(gt_matrix)) {
    gt_matrix <- matrix(gt_matrix, nrow = length(sample_ids), ncol = length(parsed))
  }

  rownames(gt_matrix) <- sample_ids
  colnames(gt_matrix) <- variant_info$variant_key

  filter_3000_genotype_matrix(
    gt_matrix = gt_matrix,
    variant_info = variant_info,
    min_maf = min_maf,
    max_missing = max_missing,
    drop_all_na = drop_all_na,
    maf_minor = maf_minor
  )
}

build_3000_bionj_tree <- function(
  vcf_path = default_3000_vcf_path(),
  regions = NULL,
  max_variants = NULL,
  samples = NULL,
  min_maf = 0.05,
  max_missing = 0.1,
  midpoint_root = TRUE,
  metadata = build_3000_sample_metadata(vcf_samples = get_3000_vcf_samples(vcf_path))
) {
  require_3000_phylo_package("ape", "build_3000_bionj_tree")

  gt_res <- query_3000_genotypes(
    vcf_path = vcf_path,
    regions = regions,
    max_variants = max_variants,
    samples = samples,
    min_maf = min_maf,
    max_missing = max_missing
  )

  gt_matrix <- gt_res$genotype
  if (ncol(gt_matrix) == 0) {
    stop("No variants were returned from the VCF query; tree construction is not possible.")
  }

  dist_mat <- compute_3000_pairwise_distance(gt_matrix)
  keep_samples <- rownames(dist_mat)[stats::complete.cases(dist_mat)]
  if (length(keep_samples) < 3) {
    stop("Need at least 3 samples with pairwise genotype distances to build a BIONJ tree.")
  }

  dist_obj <- stats::as.dist(dist_mat[keep_samples, keep_samples, drop = FALSE])
  tree <- ape::bionj(dist_obj)
  if (midpoint_root && requireNamespace("phangorn", quietly = TRUE)) {
    tree <- phangorn::midpoint(tree)
  }

  metadata <- metadata %>%
    dplyr::filter(sample %in% keep_samples)

  list(
    tree = tree,
    distance = dist_mat,
    genotype = gt_matrix[keep_samples, , drop = FALSE],
    variant_info = gt_res$variant_info,
    metadata = metadata
  )
}

query_3000_variant_carriers <- function(
  chrom,
  pos,
  ref,
  alt,
  vcf_path = default_3000_vcf_path(),
  sample_lookup = build_3000_sample_clade_lookup()
) {
  check_3000_vcf_index(vcf_path)
  region <- paste0(normalize_3000_chrom(chrom), ":", pos, "-", pos)
  fmt <- "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n"

  out <- tryCatch(
    .bcftools_query(c("-r", region), fmt, vcf_path),
    error = function(e) stop("Failed to query VCF region ", region, ": ", conditionMessage(e))
  )

  if (length(out) == 0) {
    return(tibble::tibble())
  }

  samples <- sample_lookup$sample

  parsed <- lapply(out, function(line) {
    fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
    if (length(fields) < 5) {
      return(NULL)
    }
    tibble::tibble(
      CHROM = fields[1],
      POS = as.integer(fields[2]),
      REF = fields[3],
      ALT = fields[4],
      sample = samples,
      gt = fields[-(1:4)]
    )
  })

  parsed <- dplyr::bind_rows(parsed)
  if (nrow(parsed) == 0) {
    return(parsed)
  }

  parsed %>%
    dplyr::filter(
      REF == ref,
      ALT == alt
    ) %>%
    dplyr::mutate(
      carries_alt = !is.na(gt) & !gt %in% c("0/0", "0|0", "./.", ".|.")
    ) %>%
    dplyr::filter(carries_alt) %>%
    dplyr::left_join(sample_lookup, by = "sample") %>%
    dplyr::mutate(
      variant_key = build_3000_variant_key(CHROM, POS, REF, ALT)
    )
}

extract_3000_variant_tip_data <- function(
  tree_obj,
  chrom,
  pos,
  ref,
  alt,
  vcf_path = default_3000_vcf_path()
) {
  tip_samples <- tree_obj$tree$tip.label
  variant_res <- query_3000_genotypes(
    vcf_path = vcf_path,
    regions = paste0(normalize_3000_chrom(chrom), ":", pos, "-", pos),
    samples = tip_samples,
    biallelic_only = FALSE,
    snps_only = FALSE,
    maf_minor = FALSE
  )

  variant_key <- build_3000_variant_key(chrom, pos, ref, alt)
  variant_idx <- which(variant_res$variant_info$variant_key == variant_key)
  if (length(variant_idx) == 0) {
    stop("Variant ", variant_key, " was not found in the queried VCF data.")
  }

  gt <- variant_res$genotype[, variant_idx[1], drop = TRUE]
  metadata <- tree_obj$metadata %>%
    dplyr::filter(sample %in% tip_samples)

  tibble::tibble(
    sample = tip_samples,
    gt = as.numeric(gt[tip_samples]),
    carrier_state = dplyr::case_when(
      is.na(gt[tip_samples]) ~ "missing",
      gt[tip_samples] > 0 ~ "carrier",
      TRUE ~ "non_carrier"
    )
  ) %>%
    dplyr::left_join(metadata, by = "sample") %>%
    dplyr::mutate(
      variant_key = variant_key
    )
}

plot_3000_variant_bionj <- function(
  tree_obj,
  chrom,
  pos,
  ref,
  alt,
  vcf_path = default_3000_vcf_path(),
  tip_cex = 0.25,
  label_cex = 0.4,
  main = NULL
) {
  require_3000_phylo_package("ape", "plot_3000_variant_bionj")

  tip_data <- extract_3000_variant_tip_data(
    tree_obj = tree_obj,
    chrom = chrom,
    pos = pos,
    ref = ref,
    alt = alt,
    vcf_path = vcf_path
  )

  tip_cols <- dplyr::case_when(
    tip_data$carrier_state == "carrier" ~ "#D55E00",
    tip_data$carrier_state == "missing" ~ "grey75",
    TRUE ~ "grey20"
  )

  ape::plot.phylo(
    tree_obj$tree,
    tip.color = tip_cols,
    cex = tip_cex,
    label.offset = label_cex,
    main = main %||% paste0(build_3000_variant_key(chrom, pos, ref, alt), " on BIONJ tree")
  )
  graphics::legend(
    "topleft",
    legend = c("carrier", "non-carrier", "missing"),
    col = c("#D55E00", "grey20", "grey75"),
    pch = 19,
    bty = "n"
  )

  invisible(tip_data)
}

summarise_3000_variant_clades <- function(carriers_df) {
  if (nrow(carriers_df) == 0) {
    return(tibble::tibble())
  }

  clade_counts <- carriers_df %>%
    dplyr::count(clade, sort = TRUE, name = "n") %>%
    dplyr::mutate(label = paste0(clade, " (", n, ")")) %>%
    dplyr::summarise(clade_counts = paste(label, collapse = "; "))

  superclade_counts <- carriers_df %>%
    dplyr::count(superclade, sort = TRUE, name = "n") %>%
    dplyr::mutate(label = paste0(superclade, " (", n, ")")) %>%
    dplyr::summarise(superclade_counts = paste(label, collapse = "; "))

  carriers_df %>%
    dplyr::summarise(
      variant_key = dplyr::first(variant_key),
      CHROM = dplyr::first(CHROM),
      POS = dplyr::first(POS),
      REF = dplyr::first(REF),
      ALT = dplyr::first(ALT),
      n_carrier_strains = dplyr::n(),
      carriers = paste(sample, collapse = "; "),
      strain_names = paste(stats::na.omit(strain_name), collapse = "; "),
      countries = paste(unique(stats::na.omit(country)), collapse = "; "),
      continents = paste(unique(stats::na.omit(continent)), collapse = "; ")
    ) %>%
    dplyr::bind_cols(clade_counts, superclade_counts)
}

lookup_3000_variant_clades <- function(
  chrom,
  pos,
  ref,
  alt,
  vcf_path = default_3000_vcf_path(),
  sample_lookup = build_3000_sample_clade_lookup()
) {
  carriers <- query_3000_variant_carriers(
    chrom = chrom,
    pos = pos,
    ref = ref,
    alt = alt,
    vcf_path = vcf_path,
    sample_lookup = sample_lookup
  )
  summarise_3000_variant_clades(carriers)
}

build_3000_variant_clade_cache <- function(
  variants_df,
  snp_df,
  vcf_path = default_3000_vcf_path(),
  sample_lookup = build_3000_sample_clade_lookup(),
  cache_path = ya_cache("variant_clade_cache_3000.csv")
) {
  stopifnot("gUID" %in% names(variants_df))

  guids <- unique(variants_df$gUID)
  matched_ids <- names(snp_df)[vapply(snp_df, function(x) any(x %in% guids), logical(1))]

  if (length(matched_ids) == 0) {
    message("No SNP-level matches found for supplied gUIDs.")
    return(tibble::tibble())
  }

  # allele_id format: chrROMAN:POS:REF:ALT
  snp_long <- data.frame(
    allele_id = rep(matched_ids, lengths(snp_df[matched_ids])),
    gUID      = unlist(snp_df[matched_ids]),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(gUID %in% guids)

  coords <- do.call(rbind, strsplit(sub("^chr", "", snp_long$allele_id), ":", fixed = TRUE))
  snp_long$CHROM <- coords[, 1]
  snp_long$POS   <- as.integer(coords[, 2])
  snp_long$REF   <- coords[, 3]
  snp_long$ALT   <- coords[, 4]

  snp_unique <- dplyr::distinct(snp_long, CHROM, POS, REF, ALT)

  cache_rows <- purrr::pmap(snp_unique, function(CHROM, POS, REF, ALT) {
    guids_for_snp <- snp_long$gUID[
      snp_long$CHROM == CHROM & snp_long$POS == POS &
      snp_long$REF == REF & snp_long$ALT == ALT
    ]
    res <- lookup_3000_variant_clades(
      chrom = CHROM, pos = POS, ref = REF, alt = ALT,
      vcf_path = vcf_path, sample_lookup = sample_lookup
    )
    if (nrow(res) == 0) {
      res <- tibble::tibble(
        variant_key = build_3000_variant_key(CHROM, POS, REF, ALT),
        CHROM = normalize_3000_chrom(CHROM), POS = as.integer(POS),
        REF = REF, ALT = ALT, n_carrier_strains = 0L,
        carriers = "", strain_names = "", countries = "",
        continents = "", clade_counts = "", superclade_counts = ""
      )
    }
    tidyr::crossing(res, gUID = guids_for_snp)
  })

  cache_df <- dplyr::bind_rows(cache_rows)

  dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(cache_df, cache_path)
  cache_df
}

load_3000_variant_clade_cache <- function(path = ya_cache("variant_clade_cache_3000.csv")) {
  readr::read_csv(path, show_col_types = FALSE)
}

parse_group_count_string <- function(x) {
  if (is.na(x) || !nzchar(x)) {
    return(tibble::tibble(group = character(0), n = integer(0)))
  }

  parts <- strsplit(x, "; ", fixed = TRUE)[[1]]
  parsed <- lapply(parts, function(part) {
    m <- regexec("^(.*) \\(([0-9]+)\\)$", part)
    hit <- regmatches(part, m)[[1]]
    if (length(hit) != 3) {
      return(NULL)
    }
    tibble::tibble(
      group = hit[2],
      n = as.integer(hit[3])
    )
  })

  dplyr::bind_rows(parsed)
}

summarise_group_diversity <- function(group_count_string) {
  counts <- parse_group_count_string(group_count_string)
  if (nrow(counts) == 0) {
    return(tibble::tibble(
      n_groups = 0L,
      max_group_fraction = NA_real_,
      group_entropy = NA_real_,
      is_private_group = NA
    ))
  }

  total_n <- sum(counts$n)
  p <- counts$n / total_n

  tibble::tibble(
    n_groups = nrow(counts),
    max_group_fraction = max(p),
    group_entropy = -sum(p * log(p)),
    is_private_group = nrow(counts) == 1
  )
}

compute_3000_variant_population_stats <- function(cache_df = load_3000_variant_clade_cache()) {
  clade_stats <- purrr::map_dfr(cache_df$clade_counts, summarise_group_diversity) %>%
    dplyr::rename(
      n_clades = n_groups,
      max_clade_fraction = max_group_fraction,
      clade_entropy = group_entropy,
      is_private_clade = is_private_group
    )

  superclade_stats <- purrr::map_dfr(cache_df$superclade_counts, summarise_group_diversity) %>%
    dplyr::rename(
      n_superclades = n_groups,
      max_superclade_fraction = max_group_fraction,
      superclade_entropy = group_entropy,
      is_private_superclade = is_private_group
    )

  country_counts <- vapply(cache_df$countries, function(x) {
    if (is.na(x) || !nzchar(x)) 0L else length(strsplit(x, "; ", fixed = TRUE)[[1]])
  }, integer(1))

  continent_counts <- vapply(cache_df$continents, function(x) {
    if (is.na(x) || !nzchar(x)) 0L else length(strsplit(x, "; ", fixed = TRUE)[[1]])
  }, integer(1))

  cache_df %>%
    dplyr::bind_cols(clade_stats, superclade_stats) %>%
    dplyr::mutate(
      n_countries = country_counts,
      n_continents = continent_counts
    )
}
