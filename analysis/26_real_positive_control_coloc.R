suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
})

root <- normalizePath(getwd(), mustWork = TRUE)
tests <- data.table(
  gene = c("LRP1", "PHACTR1"),
  input = c(
    "LRP1__Skin_Sun_Exposed_Lower_leg.rds",
    "PHACTR1__Artery_Tibial.rds"
  ),
  ld = c(
    "LRP1.full_locus_ld.rds",
    "PHACTR1.full_locus_ld.rds"
  ),
  external = c(
    "LRP1_GCST90000016.csv",
    "PHACTR1_GCST90000016.csv"
  )
)

results <- list()
for (index in seq_len(nrow(tests))) {
  current <- tests[index]
  input <- readRDS(file.path(
    root, "data", "full_locus", "inputs", current$input
  ))
  ld_object <- readRDS(file.path(
    root, "data", "full_locus", "ld", current$ld
  ))
  external <- fread(file.path(
    root, "data", "positive_control", "external_regions", current$external
  ))
  external[, `:=`(
    chromosome = as.character(chromosome),
    base_pair_location = as.integer(base_pair_location),
    odds_ratio = as.numeric(odds_ratio),
    standard_error = as.numeric(standard_error),
    p_value = as.numeric(p_value)
  )]
  external[, `:=`(
    log_or = log(odds_ratio),
    derived_se = abs(log(odds_ratio)) / abs(qnorm(p_value / 2))
  )]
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
    ),
    external_beta = log_or,
    external_se = standard_error
  )]
  direct <- external[, .(
    variant_canonical = variant_direct,
    external_beta,
    external_se,
    external_p = p_value
  )]
  flipped <- external[, .(
    variant_canonical = variant_flip,
    external_beta = -external_beta,
    external_se,
    external_p = p_value
  )]
  external_matched <- rbind(direct, flipped)
  external_matched <- external_matched[
    !duplicated(variant_canonical)
  ]
  merged <- merge(input$eqtl, external_matched, by = "variant_canonical")
  merged <- merged[
    eqtl_maf >= 0.01 & is.finite(external_beta) &
      is.finite(external_se) & external_se > 0
  ]
  merged <- merged[match(ld_object$variant_id, merged$variant_canonical)]
  merged <- merged[!is.na(variant_canonical)]
  common <- merged$variant_canonical
  ld <- ld_object$r[common, common, drop = FALSE]
  dataset1 <- list(
    snp = common,
    beta = merged$eqtl_beta,
    varbeta = merged$eqtl_se^2,
    N = as.integer(input$gtex_n),
    type = "quant",
    sdY = 1,
    LD = ld
  )
  dataset2 <- list(
    snp = common,
    beta = merged$external_beta,
    varbeta = merged$external_se^2,
    N = 554569L,
    s = 0.05,
    type = "cc",
    LD = ld
  )
  fit1 <- coloc:::runsusie(
    dataset1, suffix = 1L, maxit = 500L,
    repeat_until_convergence = FALSE, L = 10L,
    estimate_residual_variance = FALSE
  )
  fit2 <- coloc:::runsusie(
    dataset2, suffix = 2L, maxit = 500L,
    repeat_until_convergence = FALSE, L = 10L,
    estimate_residual_variance = FALSE
  )
  if (!length(fit1$sets$cs) || !length(fit2$sets$cs)) {
    results[[length(results) + 1L]] <- data.table(
      gene = current$gene,
      tissue = input$tissue,
      n_common = length(common),
      status = "no_credible_set_pair",
      pp_h4 = NA_real_,
      pp_h3 = NA_real_
    )
    next
  }
  fit <- coloc.susie(
    fit1, fit2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5
  )
  summary <- as.data.table(fit$summary)
  results[[length(results) + 1L]] <- data.table(
    gene = current$gene,
    tissue = input$tissue,
    n_common = length(common),
    status = if (nrow(summary)) "ok" else "no_credible_set_pair",
    pp_h4 = if (nrow(summary)) max(summary$PP.H4.abf, na.rm = TRUE) else NA_real_,
    pp_h3 = if (nrow(summary)) max(summary$PP.H3.abf, na.rm = TRUE) else NA_real_
  )
}

result <- rbindlist(results, fill = TRUE)
fwrite(
  result,
  file.path(root, "data", "positive_control_real_migraine_coloc.csv")
)
fwrite(
  result,
  file.path(root, "tables", "tableS19c_real_positive_control_coloc.csv")
)
print(result)
