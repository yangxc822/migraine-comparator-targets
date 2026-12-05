suppressPackageStartupMessages({
  library(Rsamtools)
  library(GenomicRanges)
  library(coloc)
})

root <- normalizePath(getwd(), mustWork = TRUE)
prepared <- read.csv(
  gzfile(file.path(root, "data", "finemapped_coloc_inputs.csv.gz")),
  stringsAsFactors = FALSE
)
candidates <- read.csv(
  file.path(root, "tables", "table4_candidate_targets.csv"),
  stringsAsFactors = FALSE
)
leads <- read.csv(
  file.path(root, "tables", "table3_locus_specificity_summary.csv"),
  stringsAsFactors = FALSE
)
lead_lookup <- split(leads, leads$lead_id)
candidates$lead_id <- vapply(
  strsplit(candidates$lead_ids, ",", fixed = TRUE),
  `[`,
  character(1),
  1
)
candidates$chrom <- vapply(
  candidates$lead_id,
  function(value) as.character(lead_lookup[[value]]$chrom[1]),
  character(1)
)
candidates$lead_pos <- vapply(
  candidates$lead_id,
  function(value) as.integer(lead_lookup[[value]]$lead_pos[1]),
  integer(1)
)

finn_path <- file.path(
  root, "data", "raw", "finngen_r12",
  "finngen_R12_G6_MIGRAINE.gz"
)
finn_tabix <- TabixFile(finn_path, index = paste0(finn_path, ".tbi"))
finn_cache <- list()

query_finn <- function(gene, chromosome, start, stop) {
  if (!is.null(finn_cache[[gene]])) {
    return(finn_cache[[gene]])
  }
  lines <- unlist(
    scanTabix(
      finn_tabix,
      param = GRanges(chromosome, IRanges(start, stop))
    ),
    use.names = FALSE
  )
  if (!length(lines)) {
    return(NULL)
  }
  parts <- strsplit(lines, "\t", fixed = TRUE)
  result <- data.frame(
    variant_canonical = vapply(parts, function(x) {
      paste(x[1], x[2], x[3], x[4], sep = ":")
    }, character(1)),
    finn_beta = as.numeric(vapply(parts, `[`, character(1), 9)),
    finn_se = as.numeric(vapply(parts, `[`, character(1), 10)),
    finn_p = as.numeric(vapply(parts, `[`, character(1), 7)),
    finn_af = as.numeric(vapply(parts, `[`, character(1), 11)),
    stringsAsFactors = FALSE
  )
  finn_cache[[gene]] <<- result
  result
}

sample_size <- function(tissue) {
  path <- file.path(
    root, "data", "processed", "gtex_all",
    "expression_covariates",
    paste0(tissue, ".v8.EUR.covariates.txt")
  )
  if (!file.exists(path)) {
    return(NA_integer_)
  }
  length(strsplit(readLines(path, n = 1), "\t", fixed = TRUE)[[1]]) - 1
}

prune_by_ld <- function(frame, gene, threshold = 0.2) {
  ld <- readRDS(
    file.path(
      root, "data", "processed", "ld_grch38",
      paste0(gene, ".ld.rds")
    )
  )
  index <- match(frame$variant_canonical, ld$variant_id)
  keep <- !is.na(index)
  frame <- frame[keep, , drop = FALSE]
  index <- index[keep]
  if (nrow(frame) < 3) {
    return(frame)
  }
  order_index <- order(frame$pval_nominal)
  frame <- frame[order_index, , drop = FALSE]
  index <- index[order_index]
  kept <- integer()
  for (position in seq_len(nrow(frame))) {
    if (!length(kept)) {
      kept <- c(kept, position)
      next
    }
    r <- abs(ld$r[index[position], index[kept], drop = TRUE])
    if (all(r^2 < threshold, na.rm = TRUE)) {
      kept <- c(kept, position)
    }
  }
  frame[kept, , drop = FALSE]
}

results <- list()
keys <- unique(prepared[, c("gene", "tissue")])
for (index in seq_len(nrow(keys))) {
  gene <- keys$gene[index]
  tissue <- keys$tissue[index]
  block <- prepared[
    prepared$gene == gene & prepared$tissue == tissue,
    ,
    drop = FALSE
  ]
  candidate <- candidates[candidates$approved_symbol == gene, ][1, ]
  block <- block[
    abs(block$pos - candidate$lead_pos) <= 500000,
    ,
    drop = FALSE
  ]
  if (nrow(block) < 3) {
    next
  }
  finn <- query_finn(
    gene,
    unique(block$chrom),
    min(block$pos),
    max(block$pos)
  )
  if (is.null(finn)) {
    next
  }
  merged <- merge(
    block,
    finn,
    by = "variant_canonical"
  )
  cat(
    " ", gene, tissue, "prepared", nrow(block),
    "finn", nrow(finn), "merged", nrow(merged), "\n"
  )
  merged <- merged[
    !duplicated(merged$variant_canonical) &
      merged$finn_af >= 0.01 &
      merged$finn_af <= 0.99,
  ]
  ld_path <- file.path(
    root, "data", "processed", "ld_grch38",
    paste0(gene, ".ld.rds")
  )
  n_ld_matched <- if (file.exists(ld_path)) {
    ld_object <- readRDS(ld_path)
    sum(merged$variant_canonical %in% ld_object$variant_id)
  } else {
    0L
  }
  pruned <- prune_by_ld(merged, gene)
  n_pruned <- nrow(pruned)
  if (n_pruned >= 1) {
    merged <- pruned
    colocalisation_set <- "LD-pruned credible set"
  } else {
    colocalisation_set <- "credible-set fallback"
  }
  cat("  analysed SNPs", nrow(merged), "\n")
  if (nrow(merged) < 1) {
    next
  }
  n <- sample_size(tissue)
  if (!is.finite(n)) {
    next
  }
  fit <- suppressWarnings(
    coloc.abf(
      dataset1 = list(
        snp = merged$variant_canonical,
        beta = merged$slope,
        varbeta = merged$slope_se^2,
        type = "quant",
        N = as.integer(n),
        sdY = 1
      ),
      dataset2 = list(
        snp = merged$variant_canonical,
        beta = merged$finn_beta,
        varbeta = merged$finn_se^2,
        type = "cc",
        N = 401499,
        s = 26894 / 401499
      ),
      p1 = 1e-4,
      p2 = 1e-4,
      p12 = 1e-5
    )
  )
  results[[length(results) + 1]] <- data.frame(
    gene = gene,
    tissue = tissue,
    n_snps = nrow(merged),
    n_ld_matched = n_ld_matched,
    n_pruned = n_pruned,
    colocalisation_set = colocalisation_set,
    min_eqtl_p = min(merged$pval_nominal),
    pp_h0 = unname(fit$summary["PP.H0.abf"]),
    pp_h1 = unname(fit$summary["PP.H1.abf"]),
    pp_h2 = unname(fit$summary["PP.H2.abf"]),
    pp_h3 = unname(fit$summary["PP.H3.abf"]),
    pp_h4 = unname(fit$summary["PP.H4.abf"]),
    top_snp = fit$results$snp[which.max(fit$results$SNP.PP.H4)],
    top_snp_pp_h4 = max(fit$results$SNP.PP.H4)
  )
  cat(gene, tissue, "PP.H4", unname(fit$summary["PP.H4.abf"]), "\n")
}

result <- if (length(results)) do.call(rbind, results) else data.frame()
dir.create(
  file.path(root, "data", "coloc"),
  recursive = TRUE,
  showWarnings = FALSE
)
write.csv(
  result,
  file.path(root, "data", "coloc", "caviar_restricted_coloc.csv"),
  row.names = FALSE
)
cat(
  "Completed", nrow(result), "tests;",
  "PP.H4 >= 0.8:", sum(result$pp_h4 >= 0.8, na.rm = TRUE),
  "PP.H4 >= 0.5:", sum(result$pp_h4 >= 0.5, na.rm = TRUE), "\n"
)
