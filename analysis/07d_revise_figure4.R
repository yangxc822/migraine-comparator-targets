root <- normalizePath(getwd(), mustWork = TRUE)
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")

mr_long <- read.csv(
  file.path(data_dir, "target_cis_mr_long.csv"),
  stringsAsFactors = FALSE
)
mr_compare <- read.csv(
  file.path(data_dir, "target_cis_mr_comparisons.csv"),
  stringsAsFactors = FALSE
)

soft <- list(
  navy = "#365F78",
  blue = "#8DB5C9",
  pale_blue = "#DDEAF0",
  teal = "#4F928F",
  pale_teal = "#D8ECE9",
  gold = "#C49A52",
  pale_gold = "#F4E7C9",
  rose = "#A96772",
  grey = "#777777",
  light_grey = "#E8E8E8",
  ink = "#111111"
)

tissue_label <- function(value) {
  labels <- c(
    Whole_Blood = "Blood",
    Brain_Cortex = "Cortex",
    Brain_Cerebellar_Hemisphere = "Cerebellum",
    Brain_Nucleus_accumbens_basal_ganglia = "Nucleus accumbens",
    Cells_Cultured_fibroblasts = "Fibroblasts",
    Colon_Transverse = "Transverse colon",
    Skin_Not_Sun_Exposed_Suprapubic = "Non-sun skin",
    Skin_Sun_Exposed_Lower_leg = "Sun-exposed skin",
    Heart_Atrial_Appendage = "Atrial appendage",
    Adipose_Subcutaneous = "Subcutaneous fat",
    Esophagus_Muscularis = "Esophageal muscle",
    Nerve_Tibial = "Tibial nerve",
    Testis = "Testis"
  )
  output <- unname(labels[value])
  output[is.na(output)] <- gsub("_", " ", value[is.na(output)])
  output
}

png(
  file.path(figure_dir, "Figure4_targets.png"),
  width = 8.5,
  height = 11.2,
  units = "in",
  res = 300,
  pointsize = 14,
  bg = "white",
  type = "cairo"
)
layout(
  matrix(c(1, 2, 3), nrow = 3, byrow = TRUE),
  heights = c(3.6, 4.0, 3.0)
)
par(family = "sans", col.axis = soft$ink, col.lab = soft$ink)

# A. Instrument strength.
instrument <- aggregate(
  eqtl_f ~ gene + tissue,
  data = mr_long,
  FUN = max
)
instrument$label <- paste(
  instrument$gene,
  tissue_label(instrument$tissue),
  sep = " | "
)
instrument <- instrument[order(instrument$eqtl_f), ]
y <- seq_len(nrow(instrument))
par(mar = c(5.0, 13.0, 3.3, 4.0))
plot(
  instrument$eqtl_f,
  y,
  pch = 21,
  cex = 1.45,
  bg = ifelse(instrument$tissue == "Whole_Blood", soft$rose, soft$teal),
  col = soft$ink,
  yaxt = "n",
  ylab = "",
  xlab = "Maximum cis-eQTL F statistic",
  xlim = c(0, max(instrument$eqtl_f) * 1.12),
  ylim = c(0.5, nrow(instrument) + 0.5),
  bty = "l"
)
segments(
  0,
  y,
  instrument$eqtl_f,
  y,
  col = soft$blue,
  lwd = 2
)
points(
  instrument$eqtl_f,
  y,
  pch = 21,
  cex = 1.45,
  bg = ifelse(instrument$tissue == "Whole_Blood", soft$rose, soft$teal),
  col = soft$ink
)
axis(
  2,
  at = y,
  labels = instrument$label,
  las = 1,
  cex.axis = 0.82,
  tick = FALSE
)
abline(v = 10, lty = 2, col = soft$grey)
mtext("A", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.2)
title(
  main = "Strength of available cis-eQTL instruments",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)

# B. Single-instrument MR estimates.
primary <- mr_long[mr_long$phenocode == "G6_MIGRAINE", ]
primary$label <- paste(
  primary$gene,
  tissue_label(primary$tissue),
  sep = " | "
)
primary <- primary[order(primary$mr_beta), ]
y <- seq_len(nrow(primary))
par(mar = c(5.0, 13.0, 3.3, 1.5))
plot(
  primary$mr_beta,
  y,
  xlim = range(c(
    primary$mr_beta - 1.96 * primary$mr_se,
    primary$mr_beta + 1.96 * primary$mr_se
  )),
  ylim = c(0.5, nrow(primary) + 0.5),
  pch = 21,
  cex = 1.35,
  bg = ifelse(primary$mr_p < 0.05, soft$gold, soft$pale_blue),
  col = soft$ink,
  yaxt = "n",
  ylab = "",
  xlab = "MR estimate (log odds per eQTL effect)",
  bty = "l"
)
segments(
  primary$mr_beta - 1.96 * primary$mr_se,
  y,
  primary$mr_beta + 1.96 * primary$mr_se,
  y,
  col = soft$grey,
  lwd = 1.5
)
points(
  primary$mr_beta,
  y,
  pch = 21,
  cex = 1.35,
  bg = ifelse(primary$mr_p < 0.05, soft$gold, soft$pale_blue),
  col = soft$ink
)
axis(
  2,
  at = y,
  labels = primary$label,
  las = 1,
  cex.axis = 0.84,
  tick = FALSE
)
abline(v = 0, lty = 2, col = soft$grey)
mtext("B", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.2)
title(
  main = "Primary migraine cis-eQTL MR estimates",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)

# C. Specificity FDR distribution.
par(mar = c(5.0, 5.5, 3.3, 1.5))
fdr <- sort(mr_compare$delta_mr_fdr)
plot(
  seq_along(fdr),
  fdr,
  type = "h",
  col = soft$teal,
  lwd = 2.2,
  xlab = "Ranked gene-tissue-comparator contrast",
  ylab = "Specificity FDR",
  ylim = c(0, 1.02),
  bty = "l"
)
points(
  seq_along(fdr),
  fdr,
  pch = 21,
  bg = soft$pale_gold,
  col = soft$ink,
  cex = 0.55
)
abline(h = 0.05, lty = 2, col = soft$rose, lwd = 1.5)
text(2, 0.09, "FDR = 0.05", adj = 0, cex = 0.84)
text(
  length(fdr) - 2,
  min(fdr) + 0.10,
  paste0("minimum FDR = ", sprintf("%.2f", min(fdr))),
  adj = 1,
  cex = 0.84,
  font = 2
)
mtext("C", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.2)
title(
  main = "Gene-level specificity tests",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)
dev.off()

cat(file.path(figure_dir, "Figure4_targets.png"), "\n")
