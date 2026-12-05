suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
})

root <- normalizePath(getwd(), mustWork = TRUE)
tables_dir <- file.path(root, "tables")
data_dir <- file.path(root, "data")

screen <- read.csv(
  file.path(tables_dir, "tableS8_tissue_eqtl_screen.csv"),
  stringsAsFactors = FALSE
)
candidates <- read.csv(
  file.path(tables_dir, "table4_candidate_targets.csv"),
  stringsAsFactors = FALSE
)
endpoints <- read.csv(
  file.path(tables_dir, "table1_finngen_endpoints.csv"),
  stringsAsFactors = FALSE
)

multi <- screen[screen$n_independent_eqtl >= 2, ]

parse_gt_variant <- function(value) {
  bits <- strsplit(value, "_", fixed = TRUE)[[1]]
  if (length(bits) < 4) {
    return(NULL)
  }
  list(
    chrom = sub("^chr", "", bits[1]),
    pos = as.integer(bits[2]),
    ref = bits[3],
    alt = bits[4]
  )
}

read_independent <- function(gene_id) {
  files <- list.files(
    file.path(
      root, "data", "processed", "gtex_all",
      "GTEx_Analysis_v8_eQTL_independent"
    ),
    pattern = "\\.independent_eqtls\\.txt\\.gz$",
    full.names = TRUE
  )
  pieces <- lapply(files, function(path) {
    tissue <- sub(
      "\\.v8\\.independent_eqtls\\.txt\\.gz$", "",
      basename(path)
    )
    frame <- read.delim(
      gzfile(path),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    frame$gene_base <- sub("\\..*$", "", frame$gene_id)
    frame <- frame[frame$gene_base == gene_id, , drop = FALSE]
    if (!nrow(frame)) {
      return(NULL)
    }
    frame$tissue <- tissue
    frame
  })
  result <- do.call(rbind, pieces)
  rownames(result) <- NULL
  result
}

all_exposure <- do.call(
  rbind,
  lapply(seq_len(nrow(candidates)), function(index) {
    gene_id <- sub("\\..*$", "", candidates$target_id[index])
    block <- read_independent(gene_id)
    if (is.null(block)) {
      return(NULL)
    }
    data.frame(
      gene = candidates$approved_symbol[index],
      gene_id = block$gene_id,
      tissue = block$tissue,
      variant_id = block$variant_id,
      pval = block$pval_nominal,
      slope = block$slope,
      slope_se = block$slope_se,
      stringsAsFactors = FALSE
    )
  })
)

multi_key <- paste(multi$gene, multi$tissue, sep = "\r")
all_exposure$key <- paste(all_exposure$gene, all_exposure$tissue, sep = "\r")
exposure <- all_exposure[all_exposure$key %in% multi_key, ]
exposure$f_stat <- (exposure$slope / exposure$slope_se)^2
exposure$parsed <- lapply(exposure$variant_id, parse_gt_variant)
exposure <- exposure[!vapply(exposure$parsed, is.null, logical(1)), ]

get_matching_rows <- function(frame, chrom, pos) {
  if (!nrow(frame)) {
    return(frame)
  }
  frame[
    as.character(frame[["#chrom"]]) == chrom &
      as.integer(frame$pos) == pos,
    ,
    drop = FALSE
  ]
}

query_finngen <- function(endpoint_code, exposure) {
  path <- file.path(
    root, "data", "raw", "finngen_r12",
    paste0("finngen_R12_", endpoint_code, ".gz")
  )
  tabix_file <- TabixFile(path, index = paste0(path, ".tbi"))
  results <- vector("list", nrow(exposure))
  for (index in seq_len(nrow(exposure))) {
    parsed <- exposure$parsed[[index]]
    ranges <- GRanges(
      seqnames = parsed$chrom,
      ranges = IRanges(parsed$pos, parsed$pos)
    )
    lines <- unlist(
      scanTabix(tabix_file, param = ranges),
      use.names = FALSE
    )
    if (!length(lines)) {
      next
    }
    fields <- strsplit(lines, "\t", fixed = TRUE)
    for (parts in fields) {
      if (
        identical(parts[1], parsed$chrom) &&
          identical(parts[2], as.character(parsed$pos))
      ) {
        results[[index]] <- list(
          finn_ref = parts[3],
          finn_alt = parts[4],
          beta = as.numeric(parts[9]),
          se = as.numeric(parts[10]),
          af_alt = as.numeric(parts[11])
        )
        break
      }
    }
  }
  results
}

prepare_pair_outcome <- function(pair_exposure, finn_rows) {
  rows <- lapply(seq_len(nrow(pair_exposure)), function(index) {
    parsed <- pair_exposure$parsed[[index]]
    outcome <- finn_rows[[index]]
    if (is.null(outcome)) {
      return(NULL)
    }
    if (identical(parsed$alt, outcome$finn_alt)) {
      sign <- 1
    } else if (identical(parsed$alt, outcome$finn_ref)) {
      sign <- -1
    } else {
      return(NULL)
    }
    data.frame(
      variant_id = pair_exposure$variant_id[index],
      bx = pair_exposure$slope[index],
      sx = pair_exposure$slope_se[index],
      by = sign * outcome$beta,
      sy = outcome$se,
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, rows)
  if (is.null(result)) {
    return(NULL)
  }
  result <- result[
    is.finite(result$bx) & result$bx != 0 &
      is.finite(result$by) & is.finite(result$sy) & result$sy > 0,
    ,
    drop = FALSE
  ]
  if (!nrow(result)) {
    return(NULL)
  }
  result
}

ivw_fit <- function(data) {
  weights <- 1 / data$sy^2
  beta <- sum(data$bx * data$by * weights) / sum(data$bx^2 * weights)
  se <- sqrt(1 / sum(data$bx^2 * weights))
  q_stat <- sum((data$by - beta * data$bx)^2 * weights)
  q_df <- nrow(data) - 1
  heterogeneity_scale <- if (q_df > 0) {
    max(1, sqrt(q_stat / q_df))
  } else {
    1
  }
  se <- se * heterogeneity_scale
  list(
    beta = beta,
    se = se,
    p = 2 * pnorm(-abs(beta / se)),
    q = q_stat,
    q_df = q_df,
    q_p = if (q_df > 0) pchisq(q_stat, q_df, lower.tail = FALSE) else NA_real_
  )
}

weighted_median_value <- function(ratio, weights) {
  keep <- is.finite(ratio) & is.finite(weights) & weights > 0
  ratio <- ratio[keep]
  weights <- weights[keep]
  if (!length(ratio)) {
    return(NA_real_)
  }
  order_index <- order(ratio)
  ratio <- ratio[order_index]
  weights <- weights[order_index] / sum(weights[order_index])
  cumulative <- cumsum(weights)
  if (cumulative[1] >= 0.5) {
    return(ratio[1])
  }
  below <- max(which(cumulative <= 0.5))
  if (is.finite(below) && cumulative[below] == 0.5) {
    return((ratio[below] + ratio[below + 1]) / 2)
  }
  ratio[below + 1]
}

weighted_median_fit <- function(data, n_boot = 1000) {
  if (nrow(data) < 3) {
    return(list(beta = NA_real_, se = NA_real_, p = NA_real_))
  }
  ratio <- data$by / data$bx
  weights <- (data$bx / data$sy)^2
  estimate <- weighted_median_value(ratio, weights)
  bootstrap <- replicate(n_boot, {
    by_boot <- rnorm(nrow(data), mean = data$by, sd = data$sy)
    weighted_median_value(by_boot / data$bx, weights)
  })
  se <- sd(bootstrap)
  list(
    beta = estimate,
    se = se,
    p = 2 * pnorm(-abs(estimate / se))
  )
}

egger_fit <- function(data) {
  if (nrow(data) < 3) {
    return(list(
      beta = NA_real_,
      se = NA_real_,
      p = NA_real_,
      intercept = NA_real_,
      intercept_p = NA_real_
    ))
  }
  fit <- lm(by ~ bx, data = data, weights = 1 / data$sy^2)
  coefficients <- summary(fit)$coefficients
  list(
    beta = coefficients["bx", "Estimate"],
    se = coefficients["bx", "Std. Error"],
    p = coefficients["bx", "Pr(>|t|)"],
    intercept = coefficients["(Intercept)", "Estimate"],
    intercept_p = coefficients["(Intercept)", "Pr(>|t|)"]
  )
}

run_pair <- function(key, endpoint_code) {
  pair_exposure <- exposure[exposure$key == key, ]
  finn_rows <- query_finngen(endpoint_code, pair_exposure)
  data <- prepare_pair_outcome(pair_exposure, finn_rows)
  if (is.null(data) || nrow(data) < 2) {
    return(NULL)
  }
  ivw <- ivw_fit(data)
  wm <- weighted_median_fit(data)
  egger <- egger_fit(data)
  data.frame(
    gene = pair_exposure$gene[1],
    tissue = pair_exposure$tissue[1],
    endpoint = endpoint_code,
    n_instruments = nrow(data),
    f_min = min(pair_exposure$f_stat),
    f_max = max(pair_exposure$f_stat),
    ivw_beta = ivw$beta,
    ivw_se = ivw$se,
    ivw_p = ivw$p,
    q_p = ivw$q_p,
    wm_beta = wm$beta,
    wm_se = wm$se,
    wm_p = wm$p,
    egger_beta = egger$beta,
    egger_se = egger$se,
    egger_p = egger$p,
    egger_intercept = egger$intercept,
    egger_intercept_p = egger$intercept_p,
    stringsAsFactors = FALSE
  )
}

keys <- unique(exposure$key)
codes <- c("G6_MIGRAINE", "G6_HEADACHE",
           "M13_LOWBACKPAINORANDSCIATICA", "K11_IBS",
           "F5_DEPRESSIO", "F5_ALLANXIOUS", "PAIN")
rows <- list()
for (key in keys) {
  for (code in codes) {
    cat("Running", key, code, "\n")
    value <- run_pair(key, code)
    if (!is.null(value)) {
      rows[[length(rows) + 1]] <- value
    }
  }
}
results <- do.call(rbind, rows)
write.csv(
  results,
  file.path(data_dir, "multitool_mr_results.csv"),
  row.names = FALSE
)

# Per-gene-tissue heterogeneity and method summaries.
summaries <- lapply(split(results, paste(results$gene, results$tissue)), function(block) {
  primary <- block[block$endpoint == "G6_MIGRAINE", ]
  data.frame(
    gene = block$gene[1],
    tissue = block$tissue[1],
    n_instruments = unique(block$n_instruments)[1],
    primary_ivw_beta = if (nrow(primary)) primary$ivw_beta else NA_real_,
    primary_ivw_p = if (nrow(primary)) primary$ivw_p else NA_real_,
    primary_wm_p = if (nrow(primary)) primary$wm_p else NA_real_,
    primary_egger_p = if (nrow(primary)) primary$egger_p else NA_real_,
    primary_egger_intercept_p = if (nrow(primary)) primary$egger_intercept_p else NA_real_,
    max_q_p = suppressWarnings(max(block$q_p, na.rm = TRUE))
  )
})
summary <- do.call(rbind, summaries)
write.csv(
  summary,
  file.path(tables_dir, "tableS10_multitool_mr_primary.csv"),
  row.names = FALSE
)

# Direction-aligned primary-vs-comparator specificity using IVW.
specificity <- list()
for (key in unique(results$gene_tissue)) {
  # Placeholder; populated below from split to avoid accidental cross-key joins.
}
results$key <- paste(results$gene, results$tissue, sep = "\r")
for (key in unique(results$key)) {
  block <- results[results$key == key, ]
  primary <- block[block$endpoint == "G6_MIGRAINE", ]
  if (!nrow(primary)) {
    next
  }
  for (code in codes[-1]) {
    comparator <- block[block$endpoint == code, ]
    if (!nrow(comparator)) {
      next
    }
    direction <- if (primary$ivw_beta >= 0) 1 else -1
    delta <- abs(primary$ivw_beta) - direction * comparator$ivw_beta
    delta_se <- sqrt(primary$ivw_se^2 + comparator$ivw_se^2)
    specificity[[length(specificity) + 1]] <- data.frame(
      gene = primary$gene,
      tissue = primary$tissue,
      comparator = code,
      delta = delta,
      delta_se = delta_se,
      delta_p = 2 * pnorm(-abs(delta / delta_se)),
      n_instruments = primary$n_instruments
    )
  }
}
specificity <- do.call(rbind, specificity)
specificity$delta_fdr <- p.adjust(specificity$delta_p, method = "BH")
write.csv(
  specificity,
  file.path(data_dir, "multitool_mr_specificity.csv"),
  row.names = FALSE
)

cat("Multi-instrument gene-tissue pairs:", length(keys), "\n")
cat("Primary IVW P<0.05:",
    sum(results$endpoint == "G6_MIGRAINE" & results$ivw_p < 0.05),
    "of", sum(results$endpoint == "G6_MIGRAINE"), "\n")
cat("Specificity raw P<0.05:",
    sum(specificity$delta_p < 0.05),
    "of", nrow(specificity), "\n")
cat("Minimum specificity FDR:", min(specificity$delta_fdr, na.rm = TRUE), "\n")
