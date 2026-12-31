suppressPackageStartupMessages({
  library(coloc)
  library(data.table)
})

root <- normalizePath(getwd(), mustWork = TRUE)
arguments <- commandArgs(trailingOnly = TRUE)
iterations <- 20L
for (argument in arguments) {
  if (startsWith(argument, "--iterations=")) {
    iterations <- as.integer(sub("^--iterations=", "", argument))
  }
}

set.seed(20261205)
n_variants <- 300L
common <- paste0("snp", seq_len(n_variants))
ld <- 0.7 ^ abs(outer(seq_len(n_variants), seq_len(n_variants), "-"))
diag(ld) <- 1
dimnames(ld) <- list(common, common)
causal_1 <- 150L
causal_2 <- 250L

simulate_dataset <- function(causal_index, true_effect, se, dataset_type,
                             n, case_fraction = NA_real_) {
  beta <- rnorm(length(common), 0, se)
  beta[causal_index] <- beta[causal_index] + true_effect
  result <- list(
    snp = common,
    beta = beta,
    varbeta = rep(se^2, length(common)),
    N = as.integer(n),
    type = dataset_type,
    LD = ld
  )
  if (dataset_type == "cc") {
    result$s <- case_fraction
  } else {
    result$sdY <- 1
  }
  result
}

run_one <- function(shared) {
  eqtl <- simulate_dataset(
    causal_1, 0.50, 0.10, "quant", 500L
  )
  disease_causal <- if (shared) causal_1 else causal_2
  disease_effect <- if (shared) 0.40 else 0.60
  disease <- simulate_dataset(
    disease_causal,
    disease_effect,
    0.05,
    "cc",
    5000L,
    0.10
  )
  fit1_error <- NA_character_
  fit2_error <- NA_character_
  fit1 <- tryCatch(
    coloc:::runsusie(
      eqtl, suffix = 1L, maxit = 500L,
      repeat_until_convergence = FALSE, L = 10L,
      estimate_residual_variance = FALSE
    ),
    error = function(error) {
      fit1_error <<- conditionMessage(error)
      NULL
    }
  )
  fit2 <- tryCatch(
    coloc:::runsusie(
      disease, suffix = 2L, maxit = 500L,
      repeat_until_convergence = FALSE, L = 10L,
      estimate_residual_variance = FALSE
    ),
    error = function(error) {
      fit2_error <<- conditionMessage(error)
      NULL
    }
  )
  if (is.null(fit1) || is.null(fit2)) {
    return(data.table(
      status = "fit_error",
      error = paste(na.omit(c(fit1_error, fit2_error)), collapse = " | ")
    ))
  }
  coloc_fit <- tryCatch(
    coloc.susie(fit1, fit2, p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
    error = function(error) NULL
  )
  if (is.null(coloc_fit) || is.null(coloc_fit$summary) ||
      !nrow(coloc_fit$summary)) {
    return(data.table(
      status = "no_credible_set_pair",
      error = "No credible-set pair from the fitted models"
    ))
  }
  summary <- as.data.table(coloc_fit$summary)
  max_h4 <- which.max(summary$PP.H4.abf)
  max_h3 <- which.max(summary$PP.H3.abf)
  data.table(
    status = "ok",
    error = NA_character_,
    pp_h4 = max(summary$PP.H4.abf, na.rm = TRUE),
    pp_h3_at_max_h4 = summary$PP.H3.abf[max_h4],
    pp_h3 = max(summary$PP.H3.abf, na.rm = TRUE),
    pp_h4_at_max_h3 = summary$PP.H4.abf[max_h3],
    same_pair_both_ge_0_8 = any(
      summary$PP.H4.abf >= 0.8 & summary$PP.H3.abf >= 0.8,
      na.rm = TRUE
    ),
    n_pairs = nrow(summary)
  )
}

positive <- rbindlist(lapply(seq_len(iterations), function(index) {
  cbind(simulation = index, scenario = "shared_causal", run_one(TRUE))
}), fill = TRUE)
negative <- rbindlist(lapply(seq_len(iterations), function(index) {
  cbind(simulation = index, scenario = "distinct_causal", run_one(FALSE))
}), fill = TRUE)
results <- rbind(positive, negative, fill = TRUE)
fwrite(
  results,
  file.path(root, "data", "positive_control_coloc_simulations.csv")
)

summarise <- function(block) {
  ok <- block[status == "ok"]
  list(
    simulations = nrow(block),
    estimable = nrow(ok),
    pp_h4_ge_0_8 = if (nrow(ok)) sum(ok$pp_h4 >= 0.8) else 0L,
    pp_h4_ge_0_5 = if (nrow(ok)) sum(ok$pp_h4 >= 0.5) else 0L,
    pp_h3_ge_0_8 = if (nrow(ok)) sum(ok$pp_h3 >= 0.8) else 0L,
    same_pair_both_ge_0_8 = if (nrow(ok)) {
      sum(ok$same_pair_both_ge_0_8, na.rm = TRUE)
    } else {
      0L
    }
  )
}
summary <- list(
  locus = "Synthetic 300-variant AR(0.7) LD matrix",
  variants = length(common),
  shared_causal = summarise(positive),
  distinct_causal = summarise(negative)
)
jsonlite::write_json(
  summary,
  file.path(root, "data", "positive_control_coloc_simulation_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
print(summary)
