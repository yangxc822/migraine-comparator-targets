suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(Rsamtools)
})

root <- normalizePath(getwd(), mustWork = TRUE)
window_bp <- 1000000L

arguments <- commandArgs(trailingOnly = TRUE)
part <- 1L
n_parts <- 1L
gene_filter <- NULL
positive_controls <- FALSE
for (argument in arguments) {
  if (startsWith(argument, "--part=")) {
    part <- as.integer(sub("^--part=", "", argument))
  } else if (startsWith(argument, "--parts=")) {
    n_parts <- as.integer(sub("^--parts=", "", argument))
  } else if (startsWith(argument, "--gene=")) {
    gene_filter <- toupper(sub("^--gene=", "", argument))
  } else if (identical(argument, "--positive-controls")) {
    positive_controls <- TRUE
  }
}
stopifnot(part >= 1L, n_parts >= 1L, part <= n_parts)

coloc_tests <- fread(file.path(root, "data", "coloc", "caviar_restricted_coloc.csv"))
candidates <- fread(file.path(root, "tables", "table4_candidate_targets.csv"))
leads <- fread(file.path(root, "tables", "table3_locus_specificity_summary.csv"))
metadata <- fread(
  file.path(root, "data", "raw", "eqtl_catalogue_dataset_metadata_r7.tsv")
)

coloc_tests <- unique(coloc_tests[, .(gene, tissue)])

tissue_to_group <- c(
  Adipose_Subcutaneous = "adipose_subcutaneous",
  Artery_Aorta = "artery_aorta",
  Artery_Tibial = "artery_tibial",
  Brain_Caudate_basal_ganglia = "brain_caudate",
  Brain_Cerebellum = "brain_cerebellum",
  Brain_Frontal_Cortex_BA9 = "brain_frontal_cortex",
  Brain_Hippocampus = "brain_hippocampus",
  Brain_Putamen_basal_ganglia = "brain_putamen",
  Brain_Substantia_nigra = "brain_substantia_nigra",
  Cells_Cultured_fibroblasts = "fibroblast",
  `Cells_EBV-transformed_lymphocytes` = "LCL",
  Colon_Transverse = "colon_transverse",
  Esophagus_Mucosa = "esophagus_mucosa",
  Nerve_Tibial = "nerve_tibial",
  Pituitary = "pituitary",
  Skin_Sun_Exposed_Lower_leg = "skin_sun_exposed",
  Testis = "testis",
  Whole_Blood = "blood"
)

if (positive_controls) {
  positive_pairs <- fread(
    file.path(
      root, "data", "positive_control", "real_positive_control_pairs.csv"
    )
  )
  coloc_tests <- unique(rbind(
    coloc_tests[, .(gene, tissue)],
    positive_pairs[, .(gene, tissue)],
    use.names = TRUE
  ))
}

if (!is.null(gene_filter)) {
  coloc_tests <- coloc_tests[toupper(gene) %in% gene_filter]
}
setorder(coloc_tests, gene, tissue)
row_index <- seq_len(nrow(coloc_tests))
coloc_tests <- coloc_tests[row_index %% n_parts == (part - 1L)]

missing_tissue_map <- setdiff(unique(coloc_tests$tissue), names(tissue_to_group))
if (length(missing_tissue_map)) {
  stop("No eQTL Catalogue mapping for: ", paste(missing_tissue_map, collapse = ", "))
}

gtex_metadata <- metadata[
  study_label == "GTEx" & quant_method == "ge",
  .(dataset_id, sample_group, sample_size)
]
gtex_metadata <- unique(gtex_metadata)

candidates[, first_lead := sub(",.*$", "", lead_ids)]
candidates <- merge(
  candidates,
  unique(leads[, .(first_lead = lead_id, chrom, lead_pos)]),
  by = "first_lead",
  all.x = TRUE,
  sort = FALSE
)
stopifnot(!anyNA(candidates$chrom), !anyNA(candidates$lead_pos))

finn_path <- file.path(
  root, "data", "raw", "finngen_r12", "finngen_R12_G6_MIGRAINE.gz"
)
finn_tabix <- TabixFile(finn_path, index = paste0(finn_path, ".tbi"))

eqtl_columns <- c(
  "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
  "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
  "molecular_trait_object_id", "gene_id", "median_tpm", "rsid"
)
finn_columns <- c(
  "chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp",
  "beta", "se", "af_alt", "af_alt_cases", "af_alt_controls"
)

parse_lines <- function(lines, columns) {
  if (!length(lines)) {
    return(NULL)
  }
  text <- paste(lines, collapse = "\n")
  result <- fread(
    text = text,
    sep = "\t",
    header = FALSE,
    fill = TRUE,
    quote = "",
    col.names = columns,
    showProgress = FALSE
  )
  if (ncol(result) < length(columns)) {
    stop("Unexpected column count while parsing tabix output")
  }
  result[, seq_len(length(columns)), with = FALSE]
}

query_eqtl <- function(dataset_id, chromosome, start, stop, target_gene_id) {
  base <- paste0(
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/",
    "QTS000015/", dataset_id, "/", dataset_id, ".all.tsv.gz"
  )
  local_index <- file.path(
    root, "data", "raw", "eqtl_catalogue_gt_expr",
    paste0(dataset_id, ".all.tsv.gz.tbi")
  )
  tabix_file <- if (file.exists(local_index)) {
    TabixFile(base, index = local_index)
  } else {
    TabixFile(base, index = paste0(base, ".tbi"))
  }
  chunks <- scanTabix(
    tabix_file,
    param = GRanges(as.character(chromosome), IRanges(start, stop))
  )
  frame <- parse_lines(unlist(chunks, use.names = FALSE), eqtl_columns)
  if (is.null(frame)) {
    return(NULL)
  }
  frame <- frame[gene_id == target_gene_id, ]
  if (!nrow(frame)) {
    return(NULL)
  }
  frame[, `:=`(
    chromosome = as.character(chromosome),
    position = as.integer(position),
    maf = as.numeric(maf),
    pvalue = as.numeric(pvalue),
    beta = as.numeric(beta),
    se = as.numeric(se)
  )]
  frame <- frame[
    !is.na(position) & !is.na(beta) & !is.na(se) &
      is.finite(beta) & is.finite(se) & se > 0 &
      nchar(ref) == 1L & nchar(alt) == 1L &
      ref %in% c("A", "C", "G", "T") &
      alt %in% c("A", "C", "G", "T")
  ]
  frame[, variant_canonical := paste(
    chromosome, position, ref, alt, sep = ":"
  )]
  frame <- frame[!duplicated(variant_canonical)]
  frame[, .(
    variant_canonical,
    eqtl_chrom = chromosome,
    eqtl_pos = position,
    eqtl_ref = ref,
    eqtl_alt = alt,
    eqtl_rsid = rsid,
    eqtl_maf = maf,
    eqtl_p = pvalue,
    eqtl_beta = beta,
    eqtl_se = se
  )]
}

query_finn <- function(chromosome, start, stop) {
  chunks <- scanTabix(
    finn_tabix,
    param = GRanges(as.character(chromosome), IRanges(start, stop))
  )
  frame <- parse_lines(unlist(chunks, use.names = FALSE), finn_columns)
  if (is.null(frame)) {
    return(NULL)
  }
  frame[, `:=`(
    chrom = as.character(chrom),
    pos = as.integer(pos),
    beta = as.numeric(beta),
    se = as.numeric(se),
    af_alt = as.numeric(af_alt),
    pval = as.numeric(pval)
  )]
  frame <- frame[
    !is.na(pos) & !is.na(beta) & !is.na(se) &
      is.finite(beta) & is.finite(se) & se > 0 &
      nchar(ref) == 1L & nchar(alt) == 1L &
      ref %in% c("A", "C", "G", "T") &
      alt %in% c("A", "C", "G", "T")
  ]
  frame[, variant_canonical := paste(chrom, pos, ref, alt, sep = ":")]
  frame <- frame[!duplicated(variant_canonical)]
  frame[, .(
    variant_canonical,
    finn_chrom = chrom,
    finn_pos = pos,
    finn_ref = ref,
    finn_alt = alt,
    finn_rsid = rsids,
    finn_af = af_alt,
    finn_p = pval,
    finn_beta = beta,
    finn_se = se
  )]
}

output_dir <- file.path(root, "data", "full_locus", "inputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (index in seq_len(nrow(coloc_tests))) {
  selected_gene <- coloc_tests$gene[index]
  selected_tissue <- coloc_tests$tissue[index]
  candidate <- candidates[approved_symbol == selected_gene]
  if (nrow(candidate) != 1L) {
    stop(
      "Expected one candidate row for ", selected_gene,
      ", found ", nrow(candidate)
    )
  }
  requested_sample_group <- unname(tissue_to_group[selected_tissue])
  dataset <- gtex_metadata[sample_group == requested_sample_group]
  if (nrow(dataset) != 1L) {
    stop(
      "Expected one GTEx dataset for ", selected_tissue,
      ", found ", nrow(dataset)
    )
  }

  chromosome <- as.character(candidate$chrom)
  lead_pos <- as.integer(candidate$lead_pos)
  start <- max(1L, lead_pos - window_bp)
  stop_pos <- lead_pos + window_bp
  gene_id <- candidate$target_id

  output_path <- file.path(
    output_dir, paste0(selected_gene, "__", selected_tissue, ".rds")
  )
  if (file.exists(output_path)) {
    current <- readRDS(output_path)
    if (identical(current$status, "ok")) {
      cat(
        "[", part, "/", n_parts, "] cached:",
        selected_gene, selected_tissue, "\n"
      )
      next
    }
  }

  cat(
    "[", part, "/", n_parts, "] extracting:", selected_gene, selected_tissue,
    dataset$dataset_id, paste0("chr", chromosome, ":", start, "-", stop_pos),
    "\n"
  )
  result <- list(
    gene = selected_gene,
    gene_id = gene_id,
    tissue = selected_tissue,
    dataset_id = dataset$dataset_id,
    chrom = chromosome,
    lead_pos = lead_pos,
    region_start = start,
    region_stop = stop_pos,
    gtex_n = as.integer(dataset$sample_size),
    finngen_n = 401499L,
    finngen_cases = 26894L,
    extraction_time = as.character(Sys.time())
  )

  extraction_error <- NULL
  tryCatch({
    result$eqtl <- query_eqtl(
      dataset$dataset_id, chromosome, start, stop_pos, gene_id
    )
    result$finn <- query_finn(chromosome, start, stop_pos)
    result$n_eqtl_locus <- if (is.null(result$eqtl)) 0L else nrow(result$eqtl)
    result$n_finn_locus <- if (is.null(result$finn)) 0L else nrow(result$finn)
    if (is.null(result$eqtl) || is.null(result$finn)) {
      result$status <- "no_data"
    } else {
      result$status <- "ok"
    }
  }, error = function(error) {
    extraction_error <<- conditionMessage(error)
    result$status <<- "error"
  })
  result$error <- extraction_error
  saveRDS(result, output_path)
  cat(
    "  status=", result$status,
    " eQTL=", result$n_eqtl_locus,
    " FinnGen=", result$n_finn_locus, "\n",
    sep = ""
  )
}

cat("PART_DONE", part, "of", n_parts, "\n")
