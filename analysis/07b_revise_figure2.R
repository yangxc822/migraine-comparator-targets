root <- normalizePath(getwd(), mustWork = TRUE)
table_dir <- file.path(root, "tables")
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")

endpoints <- read.csv(
  file.path(table_dir, "table1_finngen_endpoints.csv"),
  stringsAsFactors = FALSE
)
effects <- read.csv(
  file.path(data_dir, "finngen_effect_matrix.csv"),
  stringsAsFactors = FALSE
)
comparisons <- read.csv(
  file.path(data_dir, "comparator_effect_comparisons.csv"),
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
  grey = "#7A7A7A",
  light_grey = "#E8E8E8",
  ink = "#111111",
  white = "#FFFFFF"
)

endpoint_labels <- c(
  F5_ALLANXIOUS = "Anxiety disorder",
  F5_DEPRESSIO = "Depression",
  G6_HEADACHE = "Other headache",
  G6_MIGRAINE = "Clinical migraine",
  G6_MIGRAINE_NO_AURA = "Migraine without aura",
  G6_MIGRAINE_WITH_AURA = "Migraine with aura",
  K11_IBS = "Irritable bowel syndrome",
  M13_FIBROMYALGIA = "Fibromyalgia",
  M13_LOWBACKPAINORANDSCIATICA = "Low back pain / sciatica",
  MIGRAINE_TRIPTAN = "Triptan-purchase migraine",
  PAIN = "Broad pain"
)

short_columns <- c(
  G6_MIGRAINE = "Migraine",
  G6_HEADACHE = "Headache",
  M13_LOWBACKPAINORANDSCIATICA = "Back pain",
  K11_IBS = "IBS",
  F5_DEPRESSIO = "Depression",
  F5_ALLANXIOUS = "Anxiety",
  PAIN = "Broad pain",
  M13_FIBROMYALGIA = "Fibromyalgia",
  MIGRAINE_TRIPTAN = "Triptan",
  G6_MIGRAINE_WITH_AURA = "With aura",
  G6_MIGRAINE_NO_AURA = "Without aura"
)

role_fill <- c(
  primary = soft$gold,
  comparator = soft$teal,
  sensitivity = soft$rose
)

panel_label <- function(label, line = 2.0) {
  mtext(label, side = 3, adj = 0, line = line, font = 2, cex = 1.15)
}

png(
  file.path(figure_dir, "Figure2_endpoints.png"),
  width = 8.5,
  height = 10.8,
  units = "in",
  res = 300,
  pointsize = 14,
  bg = "white",
  type = "cairo"
)
layout(
  matrix(c(1, 2, 3), nrow = 3, byrow = TRUE),
  heights = c(3.2, 4.9, 2.7)
)
par(family = "sans", col.axis = soft$ink, col.lab = soft$ink)

# A. Readable ranking with case counts.
endpoints$display <- unname(endpoint_labels[endpoints$phenocode])
endpoints$fill <- unname(role_fill[endpoints$role])
endpoints <- endpoints[order(endpoints$num_gw_significant), ]
y <- seq_len(nrow(endpoints))
x <- endpoints$num_gw_significant
par(mar = c(4.8, 15.5, 3.2, 5.8))
plot(
  NA,
  xlim = c(0, 135),
  ylim = c(0.4, nrow(endpoints) + 0.6),
  yaxt = "n",
  xlab = "Genome-wide significant loci",
  ylab = "",
  bty = "l",
  axes = FALSE
)
abline(v = seq(0, 100, 20), col = soft$light_grey, lwd = 1)
segments(0, y, x, y, col = soft$blue, lwd = 2.2)
points(
  x, y,
  pch = 21,
  cex = 2.1,
  bg = endpoints$fill,
  col = soft$ink,
  lwd = 1.2
)
text(
  x, y,
  labels = x,
  cex = 0.75,
  font = 2,
  col = ifelse(endpoints$num_gw_significant > 55, "white", soft$ink)
)
axis(1, at = seq(0, 100, 20), cex.axis = 0.9)
axis(
  2,
  at = y,
  labels = endpoints$display,
  las = 1,
  cex.axis = 0.88,
  tick = FALSE
)
text(
  x + 4,
  y,
  labels = paste0(format(round(endpoints$num_cases / 1000, 1), nsmall = 1), "k cases"),
  adj = 0,
  cex = 0.78,
  col = soft$grey
)
legend(
  "bottomright",
  legend = c("Primary", "Comparator", "Sensitivity"),
  pt.bg = unname(role_fill),
  pch = 21,
  col = soft$ink,
  pt.cex = 1.2,
  bty = "n",
  cex = 0.82
)
panel_label("A", 1.8)
title(
  main = "Phenotype scale and genetic yield",
  line = 1.7,
  cex.main = 1.05,
  font.main = 2
)

# B. Signed endpoint effects.
codes <- names(short_columns)
heat <- xtabs(
  beta ~ lead_id + phenocode,
  data = effects[effects$phenocode %in% codes, ]
)
heat <- heat[order(as.numeric(sub("L", "", rownames(heat)))), codes, drop = FALSE]
heat_cap <- pmax(pmin(heat, 0.25), -0.25)
palette_div <- colorRampPalette(
  c("#95515C", "#FFFFFF", "#2E7481")
)(101)
par(mar = c(6.5, 4.2, 3.2, 1.2))
image(
  seq_len(ncol(heat_cap)),
  seq_len(nrow(heat_cap)),
  t(heat_cap),
  col = palette_div,
  axes = FALSE,
  xlab = "",
  ylab = "",
  zlim = c(-0.25, 0.25),
  useRaster = FALSE
)
axis(
  1,
  at = seq_len(ncol(heat_cap)),
  labels = unname(short_columns[colnames(heat_cap)]),
  las = 2,
  cex.axis = 0.78,
  tick = FALSE,
  line = -0.2
)
axis(
  2,
  at = seq_len(nrow(heat_cap)),
  labels = rownames(heat_cap),
  las = 1,
  cex.axis = 0.82,
  tick = FALSE
)
panel_label("B", 2.0)
title(
  main = "Signed effects across endpoints",
  line = 1.7,
  cex.main = 1.03,
  font.main = 2
)
mtext(
  "Effect scale: rose = negative; blue = positive; capped at absolute beta 0.25",
  side = 1,
  line = 5.4,
  cex = 0.68,
  col = soft$grey
)

# C. Comparator classification counts.
relations <- as.data.frame.matrix(table(
  comparisons$comparator_label,
  factor(
    comparisons$relation,
    levels = c("migraine-predominant", "similar", "power-limited")
  )
))
relations <- relations[
  order(relations[["migraine-predominant"]], decreasing = FALSE),
]
par(mar = c(4.8, 8.2, 3.2, 1.2))
barplot(
  t(as.matrix(relations)),
  horiz = TRUE,
  beside = FALSE,
  col = c(soft$teal, soft$pale_gold, soft$light_grey),
  border = soft$ink,
  las = 1,
  cex.names = 0.82,
  xlab = "Contrasts",
  xlim = c(0, max(rowSums(relations)) * 1.08),
  axes = TRUE
)
panel_label("C", 2.0)
title(
  main = "Effect-difference classification",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)
dev.off()

cat(file.path(figure_dir, "Figure2_endpoints.png"), "\n")
