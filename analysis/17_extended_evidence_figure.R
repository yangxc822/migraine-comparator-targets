root <- normalizePath(getwd(), mustWork = TRUE)
figure_dir <- file.path(root, "figures")

screen <- read.csv(
  file.path(root, "tables", "tableS8_tissue_eqtl_screen.csv"),
  stringsAsFactors = FALSE
)
mr <- read.csv(
  file.path(root, "data", "multitool_mr_results.csv"),
  stringsAsFactors = FALSE
)
coloc <- read.csv(
  file.path(
    root, "data", "full_locus", "results",
    "full_locus_coloc_susie_summary.csv"
  ),
  stringsAsFactors = FALSE
)

soft <- list(
  navy = "#486581",
  blue = "#9FB3C8",
  pale_blue = "#D9E2EC",
  teal = "#7AA6A6",
  pale_teal = "#D8EBE8",
  gold = "#C6A15B",
  pale_gold = "#F4E8CF",
  rose = "#B58A91",
  pale_rose = "#F0DFE2",
  grey = "#8C8C8C",
  ink = "#000000",
  white = "#FFFFFF"
)

tissue_label <- function(value) {
  labels <- c(
    Adipose_Subcutaneous = "Subcutaneous fat",
    Adipose_Visceral_Omentum = "Visceral fat",
    Artery_Aorta = "Aorta",
    Artery_Tibial = "Tibial artery",
    Brain_Amygdala = "Amygdala",
    Brain_Anterior_cingulate_cortex_BA24 = "ACC",
    Brain_Caudate_basal_ganglia = "Caudate",
    Brain_Cerebellar_Hemisphere = "Cerebellar hemisphere",
    Brain_Cerebellum = "Cerebellum",
    Brain_Cortex = "Cortex",
    Brain_Frontal_Cortex_BA9 = "Prefrontal cortex",
    Brain_Hippocampus = "Hippocampus",
    Brain_Hypothalamus = "Hypothalamus",
    Brain_Nucleus_accumbens_basal_ganglia = "Nucleus accumbens",
    Brain_Putamen_basal_ganglia = "Putamen",
    Brain_Spinal_cord_cervical_c.1 = "Cervical cord",
    Brain_Substantia_nigra = "Substantia nigra",
    Cells_Cultured_fibroblasts = "Fibroblasts",
    Cells_EBV.transformed_lymphocytes = "EBV-LCL",
    Colon_Transverse = "Transverse colon",
    Esophagus_Mucosa = "Esophageal mucosa",
    Esophagus_Muscularis = "Esophageal muscle",
    Heart_Atrial_Appendage = "Atrial appendage",
    Lung = "Lung",
    Muscle_Skeletal = "Skeletal muscle",
    Nerve_Tibial = "Tibial nerve",
    Pituitary = "Pituitary",
    Skin_Not_Sun_Exposed_Suprapubic = "Non-sun skin",
    Skin_Sun_Exposed_Lower_leg = "Sun-exposed skin",
    Testis = "Testis",
    Thyroid = "Thyroid",
    Whole_Blood = "Blood"
  )
  output <- unname(labels[value])
  output[is.na(output)] <- gsub("_", " ", value[is.na(output)])
  output
}

panel_label <- function(label, line = 1.6) {
  mtext(label, side = 3, adj = 0, line = line, font = 2, cex = 1.15)
}

figure_format <- tolower(Sys.getenv("FIGURE7_FORMAT", unset = "png"))
if (identical(figure_format, "svg")) {
  figure_path <- file.path(figure_dir, "Figure7_tissue_mr_coloc.svg")
  svg(
    figure_path,
    width = 10.8,
    height = 10.8,
    pointsize = 14,
    bg = "white",
    family = "sans"
  )
} else {
  figure_path <- file.path(figure_dir, "Figure7_tissue_mr_coloc.png")
  png(
    figure_path,
    width = 10.8,
    height = 10.8,
    units = "in",
    res = 300,
    pointsize = 14,
    bg = "white",
    type = "cairo"
  )
}

layout(
  matrix(c(1, 1, 2, 3, 4, 4), nrow = 3, byrow = TRUE),
  heights = c(1.05, 1.35, 1.05)
)
par(family = "sans", col.axis = soft$ink, col.lab = soft$ink)

# A. Tissue-wide eQTL coverage.
par(mar = c(5.0, 6.2, 3.5, 1.2))
coverage <- as.data.frame.matrix(table(screen$gene, screen$tissue_role))
coverage <- coverage[order(coverage[["priority"]], decreasing = TRUE), ]
coverage_max <- max(rowSums(coverage))
coverage_axis_max <- ceiling(coverage_max / 5) * 5
barplot(
  t(as.matrix(coverage)),
  horiz = TRUE,
  beside = FALSE,
  col = c(soft$pale_blue, soft$pale_gold),
  border = soft$ink,
  las = 1,
  cex.names = 0.86,
  xlab = "Tissue-specific eGene pairs",
  xlim = c(0, coverage_axis_max),
  axes = FALSE
)
axis(
  1,
  at = seq(0, coverage_axis_max, by = 5),
  labels = seq(0, coverage_axis_max, by = 5)
)
legend(
  "topright",
  legend = c(
    "Brain, nerve, artery, pituitary, blood",
    "Other GTEx tissues"
  ),
  fill = c(soft$pale_blue, soft$pale_gold),
  border = soft$ink,
  bty = "n",
  cex = 0.70
)
panel_label("A", 1.5)
title(
  main = "Coverage of the extended eQTL screen",
  line = 2.0,
  cex.main = 1.04,
  font.main = 2
)

# B. Multi-instrument MR.
par(mar = c(5.0, 9.2, 3.4, 1.0))
primary <- mr[mr$endpoint == "G6_MIGRAINE", ]
primary <- primary[order(primary$ivw_p), ]
primary <- head(primary, 10)
primary$label <- paste(
  primary$gene,
  tissue_label(primary$tissue),
  sep = " / "
)
primary <- primary[order(primary$ivw_beta), ]
y <- seq_len(nrow(primary))
xlim <- range(c(
  primary$ivw_beta - 1.96 * primary$ivw_se,
  primary$ivw_beta + 1.96 * primary$ivw_se,
  primary$wm_beta - 1.96 * primary$wm_se,
  primary$wm_beta + 1.96 * primary$wm_se
), na.rm = TRUE)
plot(
  primary$ivw_beta,
  y,
  xlim = xlim,
  ylim = c(0.5, nrow(primary) + 0.5),
  pch = 21,
  cex = 1.35,
  bg = ifelse(primary$ivw_p < 0.05, soft$teal, soft$pale_blue),
  col = soft$ink,
  yaxt = "n",
  xlab = "MR estimate (log odds per SD expression)",
  ylab = "",
  bty = "l"
)
segments(
  primary$ivw_beta - 1.96 * primary$ivw_se,
  y,
  primary$ivw_beta + 1.96 * primary$ivw_se,
  y,
  col = soft$grey
)
points(
  primary$ivw_beta,
  y,
  pch = 21,
  cex = 1.35,
  bg = ifelse(primary$ivw_p < 0.05, soft$teal, soft$pale_blue),
  col = soft$ink
)
wm_rows <- which(is.finite(primary$wm_beta) & is.finite(primary$wm_se))
if (length(wm_rows)) {
  segments(
    primary$wm_beta[wm_rows] - 1.96 * primary$wm_se[wm_rows],
    y[wm_rows],
    primary$wm_beta[wm_rows] + 1.96 * primary$wm_se[wm_rows],
    y[wm_rows],
    col = soft$gold,
    lwd = 1.4
  )
  points(
    primary$wm_beta[wm_rows],
    y[wm_rows],
    pch = 24,
    cex = 0.95,
    bg = soft$gold,
    col = soft$ink
  )
}
axis(
  2,
  at = y,
  labels = primary$label,
  las = 1,
  cex.axis = 0.69,
  tick = FALSE
)
abline(v = 0, lty = 2, col = soft$grey)
legend(
  "topright",
  legend = c("IVW", "Weighted median"),
  pch = c(21, 24),
  pt.bg = c(soft$pale_blue, soft$gold),
  col = soft$ink,
  bty = "n",
  cex = 0.68
)
panel_label("B", 1.5)
title(
  main = "Random-effects multi-instrument MR",
  line = 2.0,
  cex.main = 0.98,
  font.main = 2
)

# C. Full-locus colocalisation. Empty rows are not estimable and are not zero.
par(mar = c(5.0, 9.0, 3.4, 1.0))
coloc$not_estimable <- is.na(coloc$pp_h4_max)
coloc <- coloc[order(coloc$not_estimable, coloc$pp_h4_max), ]
coloc$label <- paste(
  coloc$gene,
  tissue_label(coloc$tissue),
  sep = " / "
)
y <- seq_len(nrow(coloc))
plot(
  NA,
  xlim = c(0, 1.03),
  ylim = c(0.5, nrow(coloc) + 0.5),
  yaxt = "n",
  xlab = "Posterior probability of a shared causal variant (PP.H4)",
  ylab = "",
  bty = "l"
)
estimable <- which(!coloc$not_estimable)
segments(
  0,
  y[estimable],
  coloc$pp_h4_max[estimable],
  y[estimable],
  col = soft$blue,
  lwd = 1.35
)
points(
  coloc$pp_h4_max[estimable],
  y[estimable],
  pch = 21,
  cex = 1.35,
  bg = ifelse(
    coloc$pp_h4_max[estimable] >= 0.8,
    soft$teal,
    soft$pale_gold
  ),
  col = soft$ink
)
axis(
  2,
  at = y,
  labels = coloc$label,
  las = 1,
  cex.axis = 0.62,
  tick = FALSE
)
abline(v = 0.8, lty = 2, col = soft$rose)
mtext(
  "Empty rows: no credible-set pair",
  side = 1,
  line = 3.7,
  cex = 0.65,
  col = soft$grey
)
panel_label("C", 1.5)
title(
  main = "Full-locus SuSiE colocalisation",
  line = 2.0,
  cex.main = 0.96,
  font.main = 2
)

# D. Evidence attrition.
par(mar = c(5.0, 11.0, 3.4, 1.1))
evidence <- c(
  "Tissue gene pairs" = nrow(screen),
  "Multi-instrument MR" = 31,
  "MR models evaluable" = 26,
  "Primary IVW P<0.05" = 5,
  "Full-locus PP.H4>=0.8" = sum(coloc$pp_h4_max >= 0.8, na.rm = TRUE),
  "All robustness criteria" = 0
)
barplot(
  rev(evidence),
  horiz = TRUE,
  names.arg = rev(names(evidence)),
  las = 1,
  col = rev(c(
    soft$navy, soft$blue, soft$teal, soft$gold, soft$pale_gold, soft$grey
  )),
  border = soft$ink,
  xlim = c(0, max(evidence) * 1.12),
  xlab = "Gene-tissue units",
  cex.names = 0.76
)
text(
  rev(evidence) + 1.6,
  seq_along(evidence),
  labels = rev(evidence),
  adj = 0,
  cex = 0.74,
  font = 1
)
panel_label("D", 1.5)
title(
  main = "Evidence attrition",
  line = 2.0,
  cex.main = 1.02,
  font.main = 2
)

dev.off()
cat(figure_path, "\n")
