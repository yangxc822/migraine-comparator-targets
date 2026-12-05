root <- normalizePath(getwd(), mustWork = TRUE)
table_dir <- file.path(root, "tables")
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")

screen <- read.csv(
  file.path(table_dir, "tableS8_tissue_eqtl_screen.csv"),
  stringsAsFactors = FALSE
)
mr <- read.csv(
  file.path(data_dir, "multitool_mr_results.csv"),
  stringsAsFactors = FALSE
)
coloc <- read.csv(
  file.path(
    data_dir, "full_locus", "results",
    "full_locus_coloc_susie_summary.csv"
  ),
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
  pale_rose = "#F1DDE1",
  grey = "#777777",
  light_grey = "#E8E8E8",
  ink = "#111111"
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

panel_label <- function(label, line = 2.0) {
  mtext(label, side = 3, adj = 0, line = line, font = 2, cex = 1.2)
}

figure_format <- tolower(Sys.getenv("FIGURE7_FORMAT", unset = "png"))
if (identical(figure_format, "svg")) {
  figure_path <- file.path(
    figure_dir, "Figure7_tissue_mr_coloc.svg"
  )
  svg(
    figure_path,
    width = 10,
    height = 13.4,
    pointsize = 16,
    bg = "white",
    family = "sans"
  )
} else {
  figure_path <- file.path(
    figure_dir, "Figure7_tissue_mr_coloc.png"
  )
  png(
    figure_path,
    width = 10,
    height = 13.4,
    units = "in",
    res = 300,
    pointsize = 16,
    bg = "white",
    type = "cairo"
  )
}
layout(
  matrix(c(1, 2, 3, 4), nrow = 4, byrow = TRUE),
  heights = c(2.6, 3.9, 5.0, 2.3)
)
par(family = "sans", col.axis = soft$ink, col.lab = soft$ink)

# A. Tissue coverage.
coverage <- aggregate(
  n_independent_eqtl ~ gene + tissue_role,
  data = screen,
  FUN = length
)
coverage <- reshape(
  coverage,
  idvar = "gene",
  timevar = "tissue_role",
  direction = "wide"
)
coverage[is.na(coverage)] <- 0
coverage$total <- coverage$n_independent_eqtl.priority +
  coverage$n_independent_eqtl.secondary
coverage <- coverage[order(coverage$total), ]
coverage_matrix <- rbind(
  priority = coverage$n_independent_eqtl.priority,
  secondary = coverage$n_independent_eqtl.secondary
)
colnames(coverage_matrix) <- coverage$gene
par(mar = c(5.0, 6.0, 3.3, 2.0))
barplot(
  coverage_matrix,
  horiz = TRUE,
  col = c(soft$blue, soft$pale_gold),
  border = soft$ink,
  las = 1,
  cex.names = 0.90,
  xlab = "Number of tissue-specific eGene pairs",
  xlim = c(0, max(coverage$total) * 1.14)
)
text(
  coverage$total + 0.4,
  seq_len(nrow(coverage)),
  labels = coverage$total,
  adj = 0,
  cex = 0.84,
  font = 2
)
panel_label("A", 2.0)
title(
  main = "Extended tissue eQTL coverage",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)

# B. Top primary-migraine MR estimates.
primary <- mr[mr$endpoint == "G6_MIGRAINE", ]
primary <- primary[order(primary$ivw_p), ]
primary <- head(primary, 10)
primary$label <- paste(
  primary$gene,
  tissue_label(primary$tissue),
  sep = " | "
)
primary <- primary[order(primary$ivw_beta), ]
y <- seq_len(nrow(primary))
par(mar = c(5.0, 13.5, 3.3, 1.8))
plot(
  primary$ivw_beta,
  y,
  xlim = range(c(
    primary$ivw_beta - 1.96 * primary$ivw_se,
    primary$ivw_beta + 1.96 * primary$ivw_se
  )),
  ylim = c(0.5, nrow(primary) + 0.5),
  pch = 21,
  cex = 1.25,
  bg = ifelse(primary$ivw_p < 0.05, soft$teal, soft$pale_gold),
  col = soft$ink,
  yaxt = "n",
  ylab = "",
  xlab = "MR estimate (log odds per SD expression)",
  bty = "l"
)
segments(
  primary$ivw_beta - 1.96 * primary$ivw_se,
  y,
  primary$ivw_beta + 1.96 * primary$ivw_se,
  y,
  col = soft$grey,
  lwd = 1.5
)
points(
  primary$ivw_beta,
  y,
  pch = 21,
  cex = 1.25,
  bg = ifelse(primary$ivw_p < 0.05, soft$teal, soft$pale_gold),
  col = soft$ink
)
axis(
  2,
  at = y,
  labels = primary$label,
  las = 1,
  cex.axis = 0.82,
  tick = FALSE
)
abline(v = 0, lty = 2, col = soft$grey)
panel_label("B", 2.0)
title(
  main = "Top multi-instrument MR estimates",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)

# C. Full-locus colocalisation.
coloc$not_estimable <- is.na(coloc$pp_h4_max)
coloc <- coloc[order(coloc$not_estimable, -coloc$pp_h4_max), ]
coloc$label <- paste(
  coloc$gene,
  tissue_label(coloc$tissue),
  sep = " | "
)
coloc$label[coloc$not_estimable] <- paste0(
  coloc$label[coloc$not_estimable],
  " [NE]"
)
estimable <- which(!coloc$not_estimable)
not_estimable <- which(coloc$not_estimable)
y <- seq_len(nrow(coloc))
par(mar = c(5.0, 16.0, 3.3, 3.0))
plot(
  NA,
  xlim = c(0, 1.08),
  ylim = c(0.5, nrow(coloc) + 0.5),
  yaxt = "n",
  ylab = "",
  xlab = "Maximum PP.H4 across credible-set pairs",
  bty = "l"
)

if (length(not_estimable)) {
  rect(
    0,
    min(not_estimable) - 0.45,
    1.0,
    max(not_estimable) + 0.45,
    col = "#F3F3F3",
    border = NA
  )
  text(
    0.50,
    mean(not_estimable),
    "Not estimable: no credible-set pair",
    cex = 0.78,
    col = soft$grey
  )
}

y_est <- y[estimable]
segments(
  0,
  y_est,
  coloc$pp_h4_max[estimable],
  y_est,
  col = soft$blue,
  lwd = 1.5
)
points(
  coloc$pp_h4_max[estimable],
  y_est,
  pch = 21,
  cex = 1.15,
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
  cex.axis = 0.80,
  tick = FALSE
)
abline(v = 0.8, lty = 2, col = soft$rose)
legend(
  "bottomright",
  legend = c("PP.H4 < 0.80", "PP.H4 >= 0.80"),
  pch = 21,
  pt.bg = c(soft$pale_gold, soft$teal),
  col = soft$ink,
  bty = "n",
  cex = 0.75
)
panel_label("C", 2.0)
title(
  main = "Full-locus SuSiE colocalisation",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)

# D. Evidence attrition.
evidence <- c(
  "Tissue gene pairs" = 147,
  "Multiple instruments" = 31,
  "MR models evaluable" = 26,
  "Primary IVW P<0.05" = 5,
  "Full-locus PP.H4>=0.8" = 1
)
par(mar = c(5.0, 11.5, 3.3, 2.0))
barplot(
  rev(evidence),
  horiz = TRUE,
  names.arg = rev(names(evidence)),
  las = 1,
  col = rev(c(
    soft$navy, soft$blue, soft$teal, soft$gold, soft$pale_gold
  )),
  border = soft$ink,
  xlim = c(0, max(evidence) * 1.12),
  cex.names = 0.84,
  xlab = "Gene-tissue units"
)
text(
  rev(evidence) + 2,
  seq_along(evidence),
  labels = rev(evidence),
  adj = 0,
  cex = 0.80,
  font = 2
)
panel_label("D", 2.0)
title(
  main = "Evidence attrition",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)
dev.off()

cat(figure_path, "\n")
