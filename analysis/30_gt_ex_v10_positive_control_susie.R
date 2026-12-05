suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
  library(GenomicRanges)
  library(jsonlite)
  library(Rsamtools)
  library(VariantAnnotation)
})

root <- normalizePath(getwd(), mustWork = TRUE)
result_dir <- file.path(root, "data", "positive_control")
result_dir <- file.path(result_dir, "gt_ex_v10")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

external_n <- 553027L
external_cases <- 27310L
external_s <- external_cases / external_n

tests <- data.table(
  gene = c("PHACTR1", "LRP1"),
  gencode_id = c("ENSG00000112137.19", "ENSG00000123384.14"),
  tissue = c("Artery_Coronary", "Artery_Tibial"),
  dataset_id = c(
    "gtex-v10_ge_artery_coronary_ensg00000112137",
    "gtex-v10_ge_artery_tibial_ensg00000123384"
  ),
  external_file = c(
    "PHACTR1_GCST90000016.csv",
    "LRP1_GCST90000016.csv"
  )
)

api_base <- "https://gtexportal.org/api/v2"
tissue_payload <- fromJSON(
  paste0(
    api_base,
    "/dataset/tissueSiteDetail?datasetId=gtex_v10"
  ),
  simplifyDataFrame = TRUE
)
tissue_table <- as.data.table(tissue_payload$data)
setnames(tissue_table, "tissueSiteDetailId", "tissue")

get_gt_ex_v10 <- function(gencode_id, tissue) {
  query <- paste0(
    api_base,
    "/association/singleTissueEqtl?",
    "gencodeId=", utils::URLencode(gencode_id, reserved = TRUE),
    "&tissueSiteDetailId=", utils::URLencode(tissue, reserved = TRUE),
    "&datasetId=gtex_v10&itemsPerPage=100000&page=0"
  )
  payload <- fromJSON(query, simplifyDataFrame = TRUE)
  frame <- as.data.table(payload$data)
  if (!nrow(frame)) {
    return(NULL)
  }
  normalized_variant <- sub(
    "_b38$", "", sub("^chr", "", frame$variantId)
  )
  frame[, c("variant_chr", "variant_pos", "variant_ref", "variant_alt") :=
    tstrsplit(normalized_variant, "_", fixed = TRUE)]
  frame[, `:=`(
    variant_pos = as.integer(variant_pos),
    pvalue = as.numeric(pValue),
    beta = as.numeric(nes),
    standard_error = abs(as.numeric(nes)) /
      abs(qnorm(as.numeric(pValue) / 2))
  )]
  frame <- frame[
    nchar(variant_ref) == 1L & nchar(variant_alt) == 1L &
      variant_ref %in% c("A", "C", "G", "T") &
      variant_alt %in% c("A", "C", "G", "T") &
      is.finite(beta) & is.finite(standard_error) &
      standard_error > 0
  ]
  frame[, variant_canonical := paste(
    variant_chr, variant_pos, variant_ref, variant_alt, sep = ":"
  )]
  frame <- frame[!duplicated(variant_canonical)]
  frame[, .(
    variant_canonical,
    position = variant_pos,
    eqtl_beta = beta,
    eqtl_se = standard_error,
    eqtl_p = pvalue
  )]
}

prepare_external <- function(path) {
  external <- fread(path)
  external[, `:=`(
    chromosome = as.character(chromosome),
    base_pair_location = as.integer(base_pair_location),
    odds_ratio = as.numeric(odds_ratio),
    standard_error = as.numeric(standard_error),
    p_value = as.numeric(p_value)
  )]
  external[, log_or := log(odds_ratio)]
  external[, derived_se := abs(log_or) / abs(qnorm(p_value / 2))]
  external[!is.finite(standard_error) | standard_error <= 0,
           standard_error := derived_se]
  external <- external[
    nchar(effect_allele) == 1L & nchar(other_allele) == 1L &
      effect_allele %in% c("A", "C", "G", "T") &
      other_allele %in% c("A", "C", "G", "T") &
      odds_ratio > 0 & standard_error > 0
  ]
  external[, `:=`(
    variant_direct = paste(
      chromosome, base_pair_location, other_allele, effect_allele, sep = ":"
    ),
    variant_flip = paste(
      chromosome, base_pair_location, effect_allele, other_allele, sep = ":"
    )
  )]
  direct <- external[, .(
    variant_canonical = variant_direct,
    position = base_pair_location,
    disease_beta = log_or,
    disease_se = standard_error,
    disease_p = p_value
  )]
  flipped <- external[, .(
    variant_canonical = variant_flip,
    position = base_pair_location,
    disease_beta = -log_or,
    disease_se = standard_error,
    disease_p = p_value
  )]
  matched <- rbind(direct, flipped)
  matched[!duplicated(variant_canonical)]
}

panel <- fread(
  file.path(
    root, "data", "raw",
    "1000G_integrated_call_samples_v3.20130502.ALL.panel"
  ),
  header = TRUE,
  fill = TRUE
)
eur_samples <- panel[super_pop == "EUR", sample]
vcf_base <- paste0(
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/",
  "1000G_2504_high_coverage/working/20201028_3202_phased/",
  "CCDG_14151_B01_GRM_WGS_2020-08-05_chr{chrom}",
  ".filtered.shapeit2-duohmm-phased.vcf.gz"
)

dosage_from_gt <- function(gt) {
  dosage <- matrix(NA_real_, nrow(gt), ncol(gt))
  values <- unique(as.vector(gt))
  for (value in values) {
    if (is.na(value) || grepl("[^01|/.]", value)) {
      next
    }
    index <- gt == value
    dosage[index] <- nchar(gsub("[^1]", "", value))
  }
  dosage
}

build_ld <- function(target_variants, chromosome, region_start, region_stop) {
  path <- sub("\\{chrom\\}", chromosome, vcf_base, fixed = FALSE)
  tabix_file <- TabixFile(path, index = paste0(path, ".tbi"))
  header <- scanVcfHeader(tabix_file)
  eur_present <- intersect(eur_samples, samples(header))
  if (length(eur_present) < 100L) {
    stop("Too few 1000G EUR samples")
  }
  params <- ScanVcfParam(
    which = GRanges(
      paste0("chr", chromosome),
      IRanges(region_start, region_stop)
    ),
    samples = eur_present,
    info = NA,
    fixed = "ALT",
    geno = "GT"
  )
  chunks <- scanVcf(tabix_file, param = params)
  chunks <- Filter(function(x) length(x$rowRanges) > 0L, chunks)
  dosage_rows <- list()
  variant_rows <- list()
  for (chunk in chunks) {
    ref <- as.character(chunk$REF)
    alt <- vapply(
      chunk$ALT,
      function(x) if (length(x) == 1L) as.character(x[1]) else NA_character_,
      character(1)
    )
    canonical <- paste(
      gsub("^chr", "", as.character(seqnames(chunk$rowRanges))),
      start(chunk$rowRanges),
      ref,
      alt,
      sep = ":"
    )
    keep <- !is.na(alt) & canonical %in% target_variants
    if (!any(keep)) {
      next
    }
    dosage_rows[[length(dosage_rows) + 1L]] <- dosage_from_gt(
      chunk$GENO$GT[keep, , drop = FALSE]
    )
    variant_rows[[length(variant_rows) + 1L]] <- data.table(
      variant_canonical = canonical[keep]
    )
  }
  if (!length(dosage_rows)) {
    stop("No 1000G EUR variants matched the positive-control inputs")
  }
  dosage <- do.call(rbind, dosage_rows)
  variants <- rbindlist(variant_rows)
  unique_rows <- !duplicated(variants$variant_canonical)
  dosage <- dosage[unique_rows, , drop = FALSE]
  variants <- variants[unique_rows]
  complete <- rowSums(is.na(dosage)) <= 0.02 * ncol(dosage)
  dosage <- dosage[complete, , drop = FALSE]
  variants <- variants[complete]
  allele_frequency <- rowMeans(dosage, na.rm = TRUE) / 2
  minor_frequency <- pmin(allele_frequency, 1 - allele_frequency)
  keep_maf <- is.finite(minor_frequency) & minor_frequency >= 0.01
  dosage <- dosage[keep_maf, , drop = FALSE]
  variants <- variants[keep_maf]
  correlation <- suppressWarnings(cor(t(dosage), use = "pairwise.complete.obs"))
  if (anyNA(correlation)) {
    complete_correlation <- complete.cases(correlation)
    correlation <- correlation[
      complete_correlation, complete_correlation, drop = FALSE
    ]
    variants <- variants[complete_correlation]
  }
  correlation <- (correlation + t(correlation)) / 2
  diag(correlation) <- 1
  rownames(correlation) <- variants$variant_canonical
  colnames(correlation) <- variants$variant_canonical
  correlation
}

run_susie <- function(dataset, suffix) {
  tryCatch(
    coloc:::runsusie(
      dataset,
      suffix = suffix,
      maxit = 500L,
      repeat_until_convergence = FALSE,
      L = 10L,
      estimate_residual_variance = FALSE
    ),
    error = function(error) error
  )
}

results <- list()
for (index in seq_len(nrow(tests))) {
  current <- tests[index]
  cat("Positive control:", current$gene, current$tissue, "\n")
  eqtl <- get_gt_ex_v10(current$gencode_id, current$tissue)
  external <- prepare_external(file.path(
    root, "data", "positive_control", "external_regions",
    current$external_file
  ))
  merged <- merge(eqtl, external, by = "variant_canonical")
  merged[, position := as.integer(
    sub("^[^:]+:([0-9]+):.*$", "\\1", variant_canonical)
  )]
  chromosome <- unique(sub(":.*$", "", merged$variant_canonical))
  if (length(chromosome) != 1L) {
    stop("Positive-control inputs span multiple chromosomes")
  }
  correlation <- build_ld(
    target_variants = merged$variant_canonical,
    chromosome = chromosome,
    region_start = min(merged$position),
    region_stop = max(merged$position)
  )
  merged <- merged[variant_canonical %in% rownames(correlation)]
  merged <- merged[match(rownames(correlation), merged$variant_canonical)]
  merged <- merged[!is.na(variant_canonical)]
  common <- merged$variant_canonical
  correlation <- correlation[common, common, drop = FALSE]

  gtex_n <- as.integer(tissue_table[
    tissue == current$tissue
  ][["eqtlSampleSummary.totalCount"]][1])
  if (!length(gtex_n) || is.na(gtex_n)) {
    stop("GTEx v10 sample count unavailable for ", current$tissue)
  }

  dataset1 <- list(
    snp = common,
    beta = merged$eqtl_beta,
    varbeta = merged$eqtl_se^2,
    N = gtex_n,
    type = "quant",
    sdY = 1,
    LD = correlation
  )
  dataset2 <- list(
    snp = common,
    beta = merged$disease_beta,
    varbeta = merged$disease_se^2,
    N = external_n,
    s = external_s,
    type = "cc",
    LD = correlation
  )
  fit1 <- run_susie(dataset1, 1L)
  fit2 <- run_susie(dataset2, 2L)

  if (inherits(fit1, "error") || inherits(fit2, "error")) {
    error_text <- paste(
      if (inherits(fit1, "error")) conditionMessage(fit1) else "",
      if (inherits(fit2, "error")) conditionMessage(fit2) else "",
      collapse = " | "
    )
    results[[length(results) + 1L]] <- data.table(
      gene = current$gene,
      tissue = current$tissue,
      dataset_id = current$dataset_id,
      external_study = "GCST90000016",
      status = "susie_error",
      error = error_text,
      n_common = length(common),
      n_eqtl_credible_sets = NA_integer_,
      n_disease_credible_sets = NA_integer_,
      pp_h4 = NA_real_,
      pp_h3 = NA_real_,
      eqtl_top_variant = NA_character_,
      disease_top_variant = NA_character_
    )
    next
  }

  cs1 <- length(fit1$sets$cs)
  cs2 <- length(fit2$sets$cs)
  if (!cs1 || !cs2) {
    results[[length(results) + 1L]] <- data.table(
      gene = current$gene,
      tissue = current$tissue,
      dataset_id = current$dataset_id,
      external_study = "GCST90000016",
      status = "no_credible_set_pair",
      error = NA_character_,
      n_common = length(common),
      n_eqtl_credible_sets = cs1,
      n_disease_credible_sets = cs2,
      pp_h4 = NA_real_,
      pp_h3 = NA_real_,
      eqtl_top_variant = names(which.max(fit1$pip)),
      disease_top_variant = names(which.max(fit2$pip))
    )
    next
  }

  coloc_fit <- coloc.susie(
    fit1, fit2,
    p1 = 1e-4, p2 = 1e-4, p12 = 1e-5
  )
  summary_fit <- as.data.table(coloc_fit$summary)
  best <- summary_fit[which.max(PP.H4.abf)]
  results[[length(results) + 1L]] <- data.table(
    gene = current$gene,
    tissue = current$tissue,
    dataset_id = current$dataset_id,
    external_study = "GCST90000016",
    status = "ok",
    error = NA_character_,
    n_common = length(common),
    n_eqtl_credible_sets = cs1,
    n_disease_credible_sets = cs2,
    pp_h4 = best$PP.H4.abf,
    pp_h3 = best$PP.H3.abf,
    eqtl_top_variant = best$hit1,
    disease_top_variant = best$hit2
  )
}

result <- rbindlist(results, fill = TRUE)
fwrite(
  result,
  file.path(result_dir, "gt_ex_v10_positive_control_susie.csv")
)
fwrite(
  result,
  file.path(
    root, "tables",
    "tableS19d_gt_ex_v10_positive_control_susie.csv"
  )
)
print(result)
