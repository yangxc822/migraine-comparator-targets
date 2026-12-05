suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
  library(GenomicRanges)
  library(Rsamtools)
  library(VariantAnnotation)
})

root <- normalizePath(getwd(), mustWork = TRUE)
arguments <- commandArgs(trailingOnly = TRUE)
gene_filter <- NULL
tissue_filter <- NULL
max_iterations <- 500L
output_tag <- ""
for (argument in arguments) {
  if (startsWith(argument, "--gene=")) {
    gene_filter <- toupper(sub("^--gene=", "", argument))
  } else if (startsWith(argument, "--tissue=")) {
    tissue_filter <- sub("^--tissue=", "", argument)
  } else if (startsWith(argument, "--maxiter=")) {
    max_iterations <- as.integer(sub("^--maxiter=", "", argument))
  } else if (startsWith(argument, "--tag=")) {
    output_tag <- sub("^--tag=", "", argument)
  }
}

input_dir <- file.path(root, "data", "full_locus", "inputs")
if (nzchar(output_tag) && !grepl("^[A-Za-z0-9_-]+$", output_tag)) {
  stop("Output tag may contain only letters, numbers, underscores, and hyphens")
}
output_base <- if (nzchar(output_tag)) {
  file.path(root, "data", "full_locus", "results", output_tag)
} else {
  file.path(root, "data", "full_locus", "results")
}
ld_base <- if (nzchar(output_tag)) {
  file.path(root, "data", "full_locus", "ld", output_tag)
} else {
  file.path(root, "data", "full_locus", "ld")
}
output_dir <- output_base
ld_dir <- ld_base
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ld_dir, recursive = TRUE, showWarnings = FALSE)

input_files <- list.files(
  input_dir, pattern = "\\.rds$", full.names = TRUE
)
all_inputs <- lapply(input_files, readRDS)
usable_inputs <- Filter(
  function(x) identical(x$status, "ok") && !is.null(x$eqtl) && !is.null(x$finn),
  all_inputs
)
if (!length(usable_inputs)) {
  stop("No usable full-locus input files")
}
if (!is.null(gene_filter)) {
  all_inputs <- Filter(
    function(x) toupper(x$gene) %in% gene_filter, all_inputs
  )
  usable_inputs <- Filter(
    function(x) toupper(x$gene) %in% gene_filter, usable_inputs
  )
}
if (!is.null(tissue_filter)) {
  all_inputs <- Filter(function(x) x$tissue %in% tissue_filter, all_inputs)
  usable_inputs <- Filter(
    function(x) x$tissue %in% tissue_filter, usable_inputs
  )
}
if (!length(all_inputs)) {
  stop("No usable inputs after filters")
}
output_suffix <- paste0(
  if (!is.null(gene_filter) && length(gene_filter) == 1L) {
    paste0("_", gene_filter)
  } else {
    ""
  },
  if (nzchar(output_tag)) paste0("_", output_tag) else ""
)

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
vcf_cache <- list()
get_vcf <- function(chromosome) {
  chromosome <- as.character(chromosome)
  if (is.null(vcf_cache[[chromosome]])) {
    path <- sub("\\{chrom\\}", chromosome, vcf_base, fixed = FALSE)
    vcf_cache[[chromosome]] <<- list(
      path = path,
      file = TabixFile(path, index = paste0(path, ".tbi"))
    )
  }
  vcf_cache[[chromosome]]
}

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

build_gene_ld <- function(gene_inputs, gene) {
  chromosome <- unique(vapply(
    gene_inputs, function(x) as.character(x$chrom), character(1)
  ))
  if (length(chromosome) != 1L) {
    stop("Multiple chromosomes for ", gene)
  }
  region_start <- min(vapply(
    gene_inputs, function(x) as.integer(x$region_start), integer(1)
  ))
  region_stop <- max(vapply(
    gene_inputs, function(x) as.integer(x$region_stop), integer(1)
  ))
  target_variants <- unique(unlist(lapply(gene_inputs, function(x) {
    merge(x$eqtl, x$finn, by = "variant_canonical")[
      eqtl_maf >= 0.01 & finn_af >= 0.01 & finn_af <= 0.99,
      variant_canonical
    ]
  }), use.names = FALSE))
  current_vcf <- get_vcf(chromosome)
  vcf_header <- scanVcfHeader(current_vcf$file)
  eur_present <- intersect(eur_samples, samples(vcf_header))
  if (length(eur_present) < 100L) {
    return(list(
      status = "too_few_eur_samples",
      gene = gene,
      n_target_variants = length(target_variants),
      n_eur = length(eur_present)
    ))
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
  chunks <- scanVcf(current_vcf$file, param = params)
  chunks <- Filter(function(x) length(x$rowRanges) > 0L, chunks)
  if (!length(chunks)) {
    return(list(
      status = "no_vcf_variants",
      gene = gene,
      n_target_variants = length(target_variants),
      n_eur = length(eur_present)
    ))
  }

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
    gt <- chunk$GENO$GT[keep, , drop = FALSE]
    dosage_rows[[length(dosage_rows) + 1L]] <- dosage_from_gt(gt)
    variant_rows[[length(variant_rows) + 1L]] <- data.table(
      variant_canonical = canonical[keep],
      vcf_ref = ref[keep],
      vcf_alt = alt[keep]
    )
  }
  if (!length(dosage_rows)) {
    return(list(
      status = "no_vcf_matches",
      gene = gene,
      n_target_variants = length(target_variants),
      n_eur = length(eur_present)
    ))
  }

  dosage <- do.call(rbind, dosage_rows)
  variants <- rbindlist(variant_rows)
  keep_unique <- !duplicated(variants$variant_canonical)
  dosage <- dosage[keep_unique, , drop = FALSE]
  variants <- variants[keep_unique]
  keep_complete <- rowSums(is.na(dosage)) <= 0.02 * ncol(dosage)
  dosage <- dosage[keep_complete, , drop = FALSE]
  variants <- variants[keep_complete]
  allele_frequency <- rowMeans(dosage, na.rm = TRUE) / 2
  minor_frequency <- pmin(allele_frequency, 1 - allele_frequency)
  keep_maf <- is.finite(minor_frequency) &
    minor_frequency >= 0.01 & minor_frequency <= 0.5
  dosage <- dosage[keep_maf, , drop = FALSE]
  variants <- variants[keep_maf]
  minor_frequency <- minor_frequency[keep_maf]
  if (nrow(dosage) < 3L) {
    return(list(
      status = "too_few_ld_variants",
      gene = gene,
      n_target_variants = length(target_variants),
      n_ld_variants = nrow(dosage),
      n_eur = length(eur_present)
    ))
  }

  correlation <- suppressWarnings(cor(t(dosage), use = "pairwise.complete.obs"))
  if (anyNA(correlation)) {
    complete <- complete.cases(correlation)
    correlation <- correlation[complete, complete, drop = FALSE]
    dosage <- dosage[complete, , drop = FALSE]
    variants <- variants[complete]
    minor_frequency <- minor_frequency[complete]
  }
  correlation <- (correlation + t(correlation)) / 2
  diag(correlation) <- 1
  rownames(correlation) <- variants$variant_canonical
  colnames(correlation) <- variants$variant_canonical
  list(
    status = "ok",
    gene = gene,
    region_start = region_start,
    region_stop = region_stop,
    target_variant_id = target_variants,
    n_target_variants = length(target_variants),
    n_ld_variants = nrow(dosage),
    n_eur = length(eur_present),
    variant_id = variants$variant_canonical,
    minor_frequency = minor_frequency,
    r = correlation
  )
}

gene_ld <- list()
for (gene in sort(unique(vapply(usable_inputs, `[[`, character(1), "gene")))) {
  gene_inputs <- Filter(function(x) x$gene == gene, usable_inputs)
  requested_targets <- unique(unlist(lapply(gene_inputs, function(x) {
    merge(x$eqtl, x$finn, by = "variant_canonical")[
      eqtl_maf >= 0.01 & finn_af >= 0.01 & finn_af <= 0.99,
      variant_canonical
    ]
  }), use.names = FALSE))
  ld_path <- file.path(ld_dir, paste0(gene, ".full_locus_ld.rds"))
  if (file.exists(ld_path)) {
    cached <- readRDS(ld_path)
    cached_targets <- if (is.null(cached$target_variant_id)) {
      character()
    } else {
      cached$target_variant_id
    }
    if (
      identical(cached$status, "ok") &&
        setequal(cached_targets, requested_targets)
    ) {
      gene_ld[[gene]] <- cached
      next
    }
  }
  cat("Building full-locus EUR LD:", gene, "\n")
  current <- build_gene_ld(gene_inputs, gene)
  saveRDS(current, ld_path)
  gene_ld[[gene]] <- current
  cat(
    "  status=", current$status,
    " target=", current$n_target_variants,
    " LD=", current$n_ld_variants,
    "\n", sep = ""
  )
}

run_one_susie <- function(dataset, suffix) {
  tryCatch({
    fit <- coloc:::runsusie(
      d = dataset,
      suffix = suffix,
      maxit = max_iterations,
      repeat_until_convergence = FALSE,
      L = 10,
      estimate_residual_variance = FALSE
    )
    list(ok = TRUE, fit = fit, error = NA_character_)
  }, error = function(error) {
    list(ok = FALSE, fit = NULL, error = conditionMessage(error))
  })
}

empty_result <- function(input, status, error = NA_character_) {
  data.table(
    gene = input$gene,
    gene_id = input$gene_id,
    tissue = input$tissue,
    dataset_id = input$dataset_id,
    chrom = input$chrom,
    lead_pos = input$lead_pos,
    region_start = input$region_start,
    region_stop = input$region_stop,
    gtex_n = input$gtex_n,
    finn_n = input$finngen_n,
    status = status,
    error = error,
    n_eqtl_raw = if (is.null(input$eqtl)) 0L else nrow(input$eqtl),
    n_finn_raw = if (is.null(input$finn)) 0L else nrow(input$finn),
    min_eqtl_p = if (is.null(input$eqtl)) NA_real_ else
      min(input$eqtl$eqtl_p, na.rm = TRUE),
    n_exact_overlap = NA_integer_,
    n_after_maf = NA_integer_,
    n_ld_matched = NA_integer_,
    n_common = NA_integer_,
    n_excluded_ld = NA_integer_,
    n_eqtl_credible_sets = NA_integer_,
    n_finn_credible_sets = NA_integer_,
    eqtl_susie_converged = NA,
    finn_susie_converged = NA,
    eqtl_susie_iterations = NA_integer_,
    finn_susie_iterations = NA_integer_,
    eqtl_susie_pip_max = NA_real_,
    finn_susie_pip_max = NA_real_,
    eqtl_susie_sigma2 = NA_real_,
    finn_susie_sigma2 = NA_real_,
    eqtl_susie_top_snp = NA_character_,
    finn_susie_top_snp = NA_character_,
    cs1_index = NA_integer_,
    cs2_index = NA_integer_,
    pp_h0 = NA_real_,
    pp_h1 = NA_real_,
    pp_h2 = NA_real_,
    pp_h3 = NA_real_,
    pp_h4 = NA_real_,
    top_snp = NA_character_,
    top_snp_pp_h4 = NA_real_
  )
}

results <- list()
for (index in seq_along(all_inputs)) {
  input <- all_inputs[[index]]
  gene <- input$gene
  tissue <- input$tissue
  cat("[", index, "/", length(all_inputs), "]", gene, tissue, "\n")
  if (!identical(input$status, "ok") || is.null(input$eqtl) || is.null(input$finn)) {
    results[[length(results) + 1L]] <- empty_result(
      input,
      input$status,
      if (is.null(input$error)) NA_character_ else input$error
    )
    next
  }
  ld <- gene_ld[[gene]]
  if (is.null(ld) || !identical(ld$status, "ok")) {
    status <- if (is.null(ld)) "no_ld" else ld$status
    results[[length(results) + 1L]] <- empty_result(input, status)
    next
  }

  merged <- merge(input$eqtl, input$finn, by = "variant_canonical")
  n_exact_overlap <- nrow(merged)
  merged <- merged[
    eqtl_maf >= 0.01 & finn_af >= 0.01 & finn_af <= 0.99
  ]
  n_after_maf <- nrow(merged)
  n_ld_matched <- sum(merged$variant_canonical %in% ld$variant_id)
  merged <- merged[variant_canonical %in% ld$variant_id]
  if (nrow(merged) < 3L) {
    current <- empty_result(input, "too_few_common_variants")
    current[, `:=`(
      n_exact_overlap = n_exact_overlap,
      n_after_maf = n_after_maf,
      n_ld_matched = n_ld_matched,
      n_common = nrow(merged)
    )]
    results[[length(results) + 1L]] <- current
    next
  }
  merged <- merged[match(ld$variant_id, merged$variant_canonical)]
  merged <- merged[!is.na(variant_canonical)]
  common <- merged$variant_canonical
  correlation <- ld$r[common, common, drop = FALSE]

  dataset1 <- list(
    snp = common,
    beta = merged$eqtl_beta,
    varbeta = merged$eqtl_se^2,
    N = as.integer(input$gtex_n),
    type = "quant",
    sdY = 1,
    LD = correlation
  )
  dataset2 <- list(
    snp = common,
    beta = merged$finn_beta,
    varbeta = merged$finn_se^2,
    N = as.integer(input$finngen_n),
    s = input$finngen_cases / input$finngen_n,
    type = "cc",
    LD = correlation
  )

  fit1 <- run_one_susie(dataset1, 1L)
  fit2 <- run_one_susie(dataset2, 2L)
  base_counts <- list(
    n_exact_overlap = n_exact_overlap,
    n_after_maf = n_after_maf,
    n_ld_matched = n_ld_matched,
    n_common = length(common),
    n_excluded_ld = n_after_maf - length(common)
  )
  if (!fit1$ok || !fit2$ok) {
    status <- if (!fit1$ok) "eqtl_susie_error" else "finn_susie_error"
    error <- if (!fit1$ok) fit1$error else fit2$error
    current <- empty_result(input, status, error)
    current[, names(base_counts) := base_counts]
    results[[length(results) + 1L]] <- current
    next
  }

  cs1 <- length(fit1$fit$sets$cs)
  cs2 <- length(fit2$fit$sets$cs)
  fit <- coloc.susie(
    fit1$fit, fit2$fit,
    p1 = 1e-4, p2 = 1e-4, p12 = 1e-5
  )
  summary_fit <- as.data.table(fit$summary)
  if (!nrow(summary_fit) || all(is.na(summary_fit$nsnps))) {
    current <- empty_result(input, "no_credible_set_pair")
    current[, names(base_counts) := base_counts]
    current[, `:=`(
      n_eqtl_credible_sets = cs1,
      n_finn_credible_sets = cs2,
      eqtl_susie_converged = fit1$fit$converged,
      finn_susie_converged = fit2$fit$converged,
      eqtl_susie_iterations = fit1$fit$niter,
      finn_susie_iterations = fit2$fit$niter,
      eqtl_susie_pip_max = max(fit1$fit$pip),
      finn_susie_pip_max = max(fit2$fit$pip),
      eqtl_susie_sigma2 = fit1$fit$sigma2,
      finn_susie_sigma2 = fit2$fit$sigma2,
      eqtl_susie_top_snp = names(which.max(fit1$fit$pip)),
      finn_susie_top_snp = names(which.max(fit2$fit$pip))
    )]
    results[[length(results) + 1L]] <- current
    next
  }

  current <- copy(summary_fit)
  current[, `:=`(
    cs1_index = idx1,
    cs2_index = idx2,
    cs1_lead = hit1,
    cs2_lead = hit2
  )]
  setnames(
    current,
    old = c("PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf"),
    new = c("pp_h0", "pp_h1", "pp_h2", "pp_h3", "pp_h4"),
    skip_absent = TRUE
  )
  current[, `:=`(
    gene = input$gene,
    gene_id = input$gene_id,
    tissue = input$tissue,
    dataset_id = input$dataset_id,
    chrom = input$chrom,
    lead_pos = input$lead_pos,
    region_start = input$region_start,
    region_stop = input$region_stop,
    gtex_n = input$gtex_n,
    finn_n = input$finngen_n,
    status = "ok",
    error = NA_character_,
    n_eqtl_raw = nrow(input$eqtl),
    n_finn_raw = nrow(input$finn),
    min_eqtl_p = min(input$eqtl$eqtl_p, na.rm = TRUE),
    n_eqtl_credible_sets = cs1,
    n_finn_credible_sets = cs2,
    eqtl_susie_converged = fit1$fit$converged,
    finn_susie_converged = fit2$fit$converged,
    eqtl_susie_iterations = fit1$fit$niter,
    finn_susie_iterations = fit2$fit$niter,
    eqtl_susie_pip_max = max(fit1$fit$pip),
    finn_susie_pip_max = max(fit2$fit$pip),
    eqtl_susie_sigma2 = fit1$fit$sigma2,
    finn_susie_sigma2 = fit2$fit$sigma2,
    eqtl_susie_top_snp = names(which.max(fit1$fit$pip)),
    finn_susie_top_snp = names(which.max(fit2$fit$pip))
  )]
  current[, names(base_counts) := base_counts]
  if ("SNP.PP.H4" %in% names(fit$results) && nrow(fit$results)) {
    hit <- fit$results[which.max(SNP.PP.H4)]
    current[, `:=`(
      top_snp = hit$snp,
      top_snp_pp_h4 = max(fit$results$SNP.PP.H4)
    )]
  } else {
    current[, `:=`(top_snp = NA_character_, top_snp_pp_h4 = NA_real_)]
  }
  results[[length(results) + 1L]] <- current
  cat("  PP.H4 max=", max(current$pp_h4, na.rm = TRUE),
      " credible sets=", cs1, "/", cs2, "\n", sep = "")
}

result <- rbindlist(results, fill = TRUE)
preferred_order <- c(
  "gene", "gene_id", "tissue", "dataset_id", "chrom", "lead_pos",
  "region_start", "region_stop", "gtex_n", "finn_n", "status", "error",
  "nsnps", "n_eqtl_raw", "n_finn_raw", "min_eqtl_p", "n_exact_overlap", "n_after_maf",
  "n_ld_matched", "n_common", "n_excluded_ld", "n_eqtl_credible_sets",
  "n_finn_credible_sets", "eqtl_susie_converged", "finn_susie_converged",
  "eqtl_susie_iterations", "finn_susie_iterations", "eqtl_susie_pip_max",
  "finn_susie_pip_max", "eqtl_susie_sigma2", "finn_susie_sigma2",
  "eqtl_susie_top_snp", "finn_susie_top_snp", "cs1_index",
  "cs2_index", "cs1_lead", "cs2_lead", "pp_h0", "pp_h1", "pp_h2", "pp_h3", "pp_h4",
  "top_snp", "top_snp_pp_h4", "idx1", "idx2"
)
setcolorder(
  result,
  c(intersect(preferred_order, names(result)), setdiff(names(result), preferred_order))
)
fwrite(
  result,
  file.path(
    output_dir,
    paste0("full_locus_coloc_susie_pairs", output_suffix, ".csv")
  )
)

summary_result <- result[, .(
  status = if (any(status == "ok")) "ok" else status[1],
  error = paste(na.omit(unique(error)), collapse = " | "),
  colocalisation_method = "coloc.susie_full_locus",
  credible_set_pairs = sum(status == "ok"),
  pp_h4_max = if (any(status == "ok")) max(pp_h4, na.rm = TRUE) else NA_real_,
  pp_h0_best = if (any(status == "ok")) pp_h0[which.max(pp_h4)] else NA_real_,
  pp_h1_best = if (any(status == "ok")) pp_h1[which.max(pp_h4)] else NA_real_,
  pp_h2_best = if (any(status == "ok")) pp_h2[which.max(pp_h4)] else NA_real_,
  pp_h3_best = if (any(status == "ok")) pp_h3[which.max(pp_h4)] else NA_real_,
  pp_h4_best = if (any(status == "ok")) pp_h4[which.max(pp_h4)] else NA_real_,
  best_cs1 = if (any(status == "ok")) idx1[which.max(pp_h4)] else NA_integer_,
  best_cs2 = if (any(status == "ok")) idx2[which.max(pp_h4)] else NA_integer_,
  eqtl_credible_lead = if (any(status == "ok")) cs1_lead[which.max(pp_h4)] else NA_character_,
  finn_credible_lead = if (any(status == "ok")) cs2_lead[which.max(pp_h4)] else NA_character_,
  top_snp = if (any(status == "ok")) cs2_lead[which.max(pp_h4)] else NA_character_,
  top_snp_pp_h4 = NA_real_,
  nsnps = if (any(status == "ok")) max(nsnps, na.rm = TRUE) else NA_integer_,
  n_eqtl_raw = n_eqtl_raw[1],
  n_finn_raw = n_finn_raw[1],
  min_eqtl_p = min_eqtl_p[1],
  n_exact_overlap = n_exact_overlap[1],
  n_after_maf = n_after_maf[1],
  n_ld_matched = n_ld_matched[1],
  n_common = n_common[1],
  n_excluded_ld = n_excluded_ld[1],
  n_eqtl_credible_sets = n_eqtl_credible_sets[1],
  n_finn_credible_sets = n_finn_credible_sets[1],
  eqtl_susie_converged = eqtl_susie_converged[1],
  finn_susie_converged = finn_susie_converged[1],
  eqtl_susie_iterations = eqtl_susie_iterations[1],
  finn_susie_iterations = finn_susie_iterations[1],
  eqtl_susie_pip_max = eqtl_susie_pip_max[1],
  finn_susie_pip_max = finn_susie_pip_max[1],
  eqtl_susie_sigma2 = eqtl_susie_sigma2[1],
  finn_susie_sigma2 = finn_susie_sigma2[1],
  eqtl_susie_top_snp = eqtl_susie_top_snp[1],
  finn_susie_top_snp = finn_susie_top_snp[1]
), by = .(gene, gene_id, tissue, dataset_id, chrom, lead_pos, region_start, region_stop,
          gtex_n, finn_n)]
fwrite(
  summary_result,
  file.path(
    output_dir,
    paste0("full_locus_coloc_susie_summary", output_suffix, ".csv")
  )
)

cat(
  "Completed", nrow(summary_result), "gene-tissue tests;",
  "PP.H4 >= 0.8:", sum(summary_result$pp_h4_max >= 0.8, na.rm = TRUE),
  "PP.H4 >= 0.5:", sum(summary_result$pp_h4_max >= 0.5, na.rm = TRUE),
  "\n"
)
