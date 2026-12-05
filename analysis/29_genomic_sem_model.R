suppressPackageStartupMessages({
  library(GenomicSEM)
  library(jsonlite)
})

root <- normalizePath(getwd(), mustWork = TRUE)
sumstats_dir <- file.path(root, "data", "ldsc")
ld_dir <- file.path(root, "data", "genomic_sem", "ld")
wld_dir <- file.path(root, "data", "genomic_sem", "wld")
endpoints <- read.csv(
  file.path(root, "tables", "table1_finngen_endpoints.csv"),
  stringsAsFactors = FALSE
)

codes <- c(
  "G6_MIGRAINE",
  "G6_HEADACHE",
  "M13_LOWBACKPAINORANDSCIATICA",
  "K11_IBS",
  "F5_DEPRESSIO",
  "F5_ALLANXIOUS",
  "PAIN"
)
trait_names <- c(
  "Migraine",
  "Headache",
  "BackPain",
  "IBS",
  "Depression",
  "Anxiety",
  "BroadPain"
)
traits <- file.path(sumstats_dir, paste0(codes, ".sumstats.gz"))
if (!all(file.exists(traits))) {
  stop("Missing LDSC-ready summary statistics")
}
selected <- endpoints[match(codes, endpoints$phenocode), ]
sample_prev <- rep(NA_real_, length(codes))
population_prev <- rep(NA_real_, length(codes))

ldsc_output <- ldsc(
  traits = traits,
  sample.prev = sample_prev,
  population.prev = population_prev,
  ld = ld_dir,
  wld = wld_dir,
  trait.names = trait_names,
  n.blocks = 200
)
save(ldsc_output, file = file.path(root, "data", "genomic_sem_ldsc_output.RData"))

model <- '
  Shared =~ NA*Headache + BackPain + IBS + Depression + Anxiety + BroadPain
  Migraine ~ Shared
'
fit <- usermodel(
  covstruc = ldsc_output,
  estimation = "DWLS",
  model = model,
  CFIcalc = TRUE,
  std.lv = TRUE,
  imp_cov = FALSE
)
save(fit, file = file.path(root, "data", "genomic_sem_fit.RData"))

results <- as.data.frame(fit$results)
write.csv(
  results,
  file.path(root, "tables", "tableS21_genomic_sem_model.csv"),
  row.names = FALSE
)

regression <- results[
  grepl("Migraine", results$lhs) &
    grepl("Shared", results$rhs) &
    results$op == "~",
]
regression_std <- if ("STD_All" %in% names(regression)) {
  regression$STD_All[1]
} else {
  regression$STD_Genotype[1]
}
shared_fraction <- regression_std^2
specific_fraction <- max(0, 1 - shared_fraction)

summary <- list(
  traits = trait_names,
  endpoint_codes = codes,
  scale = "observed scale; no liability conversion",
  ldsc_covariance = ldsc_output$S,
  model_fit = as.list(fit$modelfit),
  migraine_shared_path = regression_std,
  migraine_variance_captured_by_shared_factor = shared_fraction,
  migraine_specific_variance_fraction = specific_fraction,
  interpretation_boundary = paste(
    "The comparator-only shared factor was fitted with GenomicSEM",
    "using FinnGen R12 summary statistics and 1000G European LD scores.",
    "The migraine residual is a model-based specificity fraction, not a",
    "validated biological target or a causal decomposition."
  )
)
write_json(
  summary,
  file.path(root, "data", "genomic_sem_summary.json"),
  pretty = TRUE,
  auto_unbox = TRUE
)
print(summary)
