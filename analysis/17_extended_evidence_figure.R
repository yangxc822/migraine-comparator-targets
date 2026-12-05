root <- normalizePath(getwd(), mustWork = TRUE)
figure_dir <- file.path(root, "figures")
figure_path <- file.path(figure_dir, "Figure7_tissue_mr_coloc.png")

screen <- read.csv(
  file.path(root, "tables", "tableS8_tissue_eqtl_screen.csv"),
  stringsAsFactors = FALSE
)
mr <- read.csv(
  file.path(root, "data", "multitool_mr_results.csv"),
  stringsAsFactors = FALSE
)
coloc_path <- file.path(
  root, "data", "full_locus", "results",
  "full_locus_coloc_susie_summary.csv"
)
if (file.exists(coloc_path)) {
  coloc <- read.csv(coloc_path, stringsAsFactors = FALSE)
  names(coloc)[names(coloc) == "pp_h4_max"] <- "pp_h4"
} else {
  coloc <- read.csv(
    file.path(root, "data", "coloc", "caviar_restricted_coloc.csv"),
    stringsAsFactors = FALSE
  )
}

soft <- list(
  navy = "#486581",
  blue = "#9fb3c8",
  pale_blue = "#d9e2ec",
  teal = "#7aa6a6",
  pale_teal = "#d8ebe8",
  gold = "#c6a15b",
  pale_gold = "#f4e8cf",
  rose = "#b58a91",
  pale_rose = "#f0dfe2",
  grey = "#8c8c8c",
  ink = "#000000",
  white = "#ffffff"
)

panel_label <- function(label, line = 1.6) {
  mtext(label, side = 3, adj = 0, line = line, font = 2, cex = 1.15)
}

png(
  figure_path,
  width = 7.2,
  height = 8.4,
  units = "in",
  res = 300,
  bg = "white",
  type = "cairo"
)
layout(matrix(c(1, 1, 2, 3, 4, 4), nrow = 3, byrow = TRUE),
       heights = c(1.1, 1.15, 1))
par(family = "sans")

# A. Tissue-wide eQTL coverage.
par(mar = c(5.0, 5.3, 3.1, 1.0))
coverage <- as.data.frame.matrix(
  table(screen$gene, screen$tissue_role)
)
coverage <- coverage[order(coverage[["priority"]], decreasing = TRUE), ]
barplot(
  t(as.matrix(coverage)),
  horiz = TRUE,
  beside = FALSE,
  col = c(soft$pale_blue, soft$pale_gold),
  border = soft$ink,
  las = 1,
  cex.names = 0.72,
  xlab = "Tissue-specific eGene pairs",
  axes = TRUE
)
legend(
  "bottomright",
  legend = c("Brain, nerve, artery, pituitary, blood", "Other GTEx tissues"),
  fill = c(soft$pale_blue, soft$pale_gold),
  border = soft$ink,
  bty = "n",
  cex = 0.62
)
panel_label("A", 1.4)
title(main = "Coverage of the extended eQTL screen", line = 1.8,
      cex.main = 1.04, font.main = 2)

# B. Multi-instrument MR.
par(mar = c(5.0, 8.4, 3.0, 1.0))
primary <- mr[mr$endpoint == "G6_MIGRAINE", ]
primary <- primary[order(primary$ivw_p), ]
primary <- head(primary, 10)
primary$label <- paste(primary$gene, primary$tissue, sep = " / ")
primary <- primary[order(primary$ivw_beta), ]
y <- seq_len(nrow(primary))
xlim <- range(c(
  primary$ivw_beta - 1.96 * primary$ivw_se,
  primary$ivw_beta + 1.96 * primary$ivw_se,
  primary$wm_beta - 1.96 * primary$wm_se,
  primary$wm_beta + 1.96 * primary$wm_se
), na.rm = TRUE)
plot(
  primary$ivw_beta, y,
  xlim = xlim,
  ylim = c(0.5, nrow(primary) + 0.5),
  pch = 21,
  cex = 1.45,
  bg = ifelse(primary$ivw_p < 0.05, soft$teal, soft$pale_blue),
  col = soft$ink,
  yaxt = "n",
  xlab = "MR estimate (log odds per SD expression)",
  ylab = "",
  bty = "l"
)
segments(
  primary$ivw_beta - 1.96 * primary$ivw_se, y,
  primary$ivw_beta + 1.96 * primary$ivw_se, y,
  col = soft$grey
)
points(
  primary$ivw_beta, y, pch = 21, cex = 1.45,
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
    lwd = 1.3
  )
  points(
    primary$wm_beta[wm_rows], y[wm_rows],
    pch = 24, cex = 0.9, bg = soft$gold, col = soft$ink
  )
}
axis(2, at = y, labels = primary$label, las = 2, cex.axis = 0.58, tick = FALSE)
abline(v = 0, lty = 2, col = soft$grey)
panel_label("B", 1.4)
title(main = "Random-effects multi-instrument MR", line = 1.8,
      cex.main = 1.00, font.main = 2)

# C. Full-locus colocalization.
par(mar = c(5.0, 8.8, 3.0, 1.0))
coloc <- coloc[order(coloc$pp_h4), ]
coloc$label <- paste(coloc$gene, coloc$tissue, sep = " / ")
y <- seq_len(nrow(coloc))
plot(
  coloc$pp_h4, y,
  xlim = c(0, 1.03),
  ylim = c(0.5, nrow(coloc) + 0.5),
  pch = 21,
  cex = 1.45,
  bg = ifelse(coloc$pp_h4 >= 0.8, soft$teal, soft$pale_gold),
  col = soft$ink,
  yaxt = "n",
  xlab = "Posterior probability of a shared causal variant (PP.H4)",
  ylab = "",
  bty = "l"
)
segments(0, y, coloc$pp_h4, y, col = soft$blue, lwd = 1.3)
abline(v = 0.8, lty = 2, col = soft$rose)
axis(2, at = y, labels = coloc$label, las = 2, cex.axis = 0.58, tick = FALSE)
panel_label("C", 1.4)
title(main = "Full-locus SuSiE colocalization", line = 1.8,
      cex.main = 0.98, font.main = 2)

# D. Evidence funnel.
par(mar = c(4.8, 5.5, 3.0, 1.0))
evidence <- c(
  "Tissue gene pairs" = nrow(screen),
  "Multi-instrument MR" = 31,
  "MR models evaluable" = 26,
  "Primary IVW P<0.05" = 5,
  "Full-locus coloc PP.H4>=0.8" = sum(coloc$pp_h4 >= 0.8, na.rm = TRUE),
  "All robustness criteria" = 0
)
barplot(
  rev(evidence),
  horiz = TRUE,
  names.arg = rev(names(evidence)),
  las = 1,
  col = c(
    soft$grey, soft$rose, soft$gold,
    soft$pale_gold, soft$teal, soft$navy
  ),
  border = soft$ink,
  xlim = c(0, max(evidence) * 1.12),
  xlab = "Gene-tissue units",
  cex.names = 0.72
)
text(
  rev(evidence), seq_along(evidence),
  labels = rev(evidence),
  pos = 4,
  cex = 0.72
)
panel_label("D", 1.4)
title(main = "Evidence attrition", line = 1.8,
      cex.main = 1.02, font.main = 2)

dev.off()
cat(figure_path, "\n")
