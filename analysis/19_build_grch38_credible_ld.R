suppressPackageStartupMessages({
  library(Rsamtools)
  library(VariantAnnotation)
  library(GenomicRanges)
})

root <- normalizePath(getwd(), mustWork = TRUE)
prepared <- read.csv(
  gzfile(file.path(root, "data", "finemapped_coloc_inputs.csv.gz")),
  stringsAsFactors = FALSE
)
gene_filter <- commandArgs(trailingOnly = TRUE)
if (length(gene_filter)) {
  prepared <- prepared[
    toupper(prepared$gene) %in% toupper(gene_filter),
    ,
    drop = FALSE
  ]
}
panel <- read.delim(
  file.path(
    root, "data", "raw",
    "1000G_integrated_call_samples_v3.20130502.ALL.panel"
  ),
  stringsAsFactors = FALSE
)
eur <- panel$sample[panel$super_pop == "EUR"]

parse_variant <- function(value) {
  bits <- strsplit(value, ":", fixed = TRUE)[[1]]
  if (
    length(bits) != 4 ||
      nchar(bits[3]) != 1 ||
      nchar(bits[4]) != 1
  ) {
    return(NULL)
  }
  list(
    chrom = bits[1],
    pos = as.integer(bits[2]),
    ref = bits[3],
    alt = bits[4],
    id = value
  )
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

vcf_base <- paste0(
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/",
  "1000G_2504_high_coverage/working/20201028_3202_phased/",
  "CCDG_14151_B01_GRM_WGS_2020-08-05_chr{chrom}",
  ".filtered.shapeit2-duohmm-phased.vcf.gz"
)
output_dir <- file.path(root, "data", "processed", "ld_grch38")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (gene in unique(prepared$gene)) {
  subset <- prepared[prepared$gene == gene, ]
  parsed <- lapply(unique(subset$variant_canonical), parse_variant)
  parsed <- parsed[!vapply(parsed, is.null, logical(1))]
  if (length(parsed) < 2) {
    next
  }
  by_chromosome <- split(parsed, vapply(parsed, function(x) x$chrom, character(1)))
  dosage_rows <- list()
  id_rows <- list()
  for (chromosome in names(by_chromosome)) {
    variants <- by_chromosome[[chromosome]]
    ranges <- GRanges(
      rep(paste0("chr", chromosome), length(variants)),
      IRanges(
        vapply(variants, function(x) x$pos, integer(1)),
        vapply(variants, function(x) x$pos, integer(1))
      )
    )
    vcf <- sub("\\{chrom\\}", chromosome, vcf_base)
    tabix_file <- TabixFile(vcf, index = paste0(vcf, ".tbi"))
    params <- ScanVcfParam(
      which = ranges,
      samples = eur,
      info = NA,
      fixed = c("ALT", "QUAL")
    )
    chunks <- scanVcf(tabix_file, param = params)
    for (chunk_index in seq_along(chunks)) {
      chunk <- chunks[[chunk_index]]
      if (!length(chunk$rowRanges)) {
        next
      }
      requested <- variants[[chunk_index]]
      refs <- as.character(chunk$REF)
      alts <- vapply(
        chunk$ALT,
        function(x) if (length(x) == 1) as.character(x[1]) else NA_character_,
        character(1)
      )
      matched <- which(
        refs == requested$ref &
          alts == requested$alt
      )
      if (!length(matched)) {
        next
      }
      matched <- matched[1]
      dosage_rows[[length(dosage_rows) + 1]] <-
        dosage_from_gt(chunk$GENO$GT[matched, , drop = FALSE])[1, ]
      id_rows[[length(id_rows) + 1]] <- requested$id
    }
  }
  if (!length(dosage_rows)) {
    next
  }
  dosage <- do.call(rbind, dosage_rows)
  variant_id <- unlist(id_rows, use.names = FALSE)
  keep <- rowSums(is.na(dosage)) <= 0.2 * ncol(dosage)
  dosage <- dosage[keep, , drop = FALSE]
  variant_id <- variant_id[keep]
  if (nrow(dosage) < 2) {
    next
  }
  r <- suppressWarnings(cor(t(dosage), use = "pairwise.complete.obs"))
  rownames(r) <- variant_id
  colnames(r) <- variant_id
  saveRDS(
    list(gene = gene, variant_id = variant_id, r = r),
    file.path(output_dir, paste0(gene, ".ld.rds"))
  )
  cat(gene, "matched", length(variant_id), "of", length(unique(subset$variant_canonical)), "\n")
}
