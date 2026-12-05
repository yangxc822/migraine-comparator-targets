root <- normalizePath(getwd(), mustWork = TRUE)
table_dir <- file.path(root, "tables")
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")

specificity <- read.csv(
  file.path(table_dir, "table3_locus_specificity_summary.csv"),
  stringsAsFactors = FALSE
)
comparisons <- read.csv(
  file.path(data_dir, "comparator_effect_comparisons.csv"),
  stringsAsFactors = FALSE
)
specificity <- specificity[order(specificity$lead_id), ]

soft <- list(
  teal = "#3F7F7B",
  gold = "#C18B31",
  rose = "#A95E69",
  grey = "#777777",
  light_grey = "#E5E5E5",
  ink = "#111111",
  white = "#FFFFFF"
)

short_endpoint <- c(
  Anxiety = "Anxiety",
  `Back pain` = "Back pain",
  `Broad pain` = "Broad pain",
  Depression = "Depression",
  Headache = "Headache",
  IBS = "IBS"
)

panel_label <- function(label, line = 2.0) {
  mtext(label, side = 3, adj = 0, line = line, font = 2, cex = 1.2)
}

figure_format <- tolower(Sys.getenv("FIGURE3_FORMAT", unset = "png"))
if (identical(figure_format, "svg")) {
  figure_path <- file.path(figure_dir, "Figure3_specificity.svg")
  svg(
    figure_path,
    width = 8.5,
    height = 10.8,
    pointsize = 14,
    bg = "white",
    family = "sans"
  )
} else {
  figure_path <- file.path(figure_dir, "Figure3_specificity.png")
  png(
    figure_path,
    width = 8.5,
    height = 10.8,
    units = "in",
    res = 300,
    pointsize = 14,
    bg = "white",
    type = "cairo"
  )
}
layout(
  matrix(c(1, 2, 3), nrow = 3, byrow = TRUE),
  heights = c(4.2, 4.7, 2.1)
)
par(family = "sans", col.axis = soft$ink, col.lab = soft$ink)

# A. High-contrast sequential heatmap.
delta_matrix <- xtabs(
  delta_z ~ lead_id + comparator_label,
  data = comparisons[comparisons$available %in% c(TRUE, "True"), ]
)
column_order <- c("Headache", "Back pain", "IBS", "Depression", "Anxiety", "Broad pain")
delta_matrix <- delta_matrix[
  order(as.numeric(sub("L", "", rownames(delta_matrix)))),
  column_order,
  drop = FALSE
]
delta_cap <- pmax(pmin(delta_matrix, 12), 0)
palette_seq <- colorRampPalette(
  c("#F4F8F9", "#D6E7EA", "#9FC2C7", "#67939D", "#3B6473", "#173644")
)(101)
par(mar = c(7.0, 4.6, 3.3, 1.3))
image(
  seq_len(ncol(delta_cap)),
  seq_len(nrow(delta_cap)),
  t(delta_cap),
  col = palette_seq,
  axes = FALSE,
  xlab = "",
  ylab = "",
  zlim = c(0, 12),
  useRaster = FALSE
)
axis(
  1,
  at = seq_len(ncol(delta_cap)),
  labels = unname(short_endpoint[colnames(delta_cap)]),
  las = 2,
  cex.axis = 0.85,
  tick = FALSE
)
axis(
  2,
  at = seq_len(nrow(delta_cap)),
  labels = rownames(delta_cap),
  las = 1,
  cex.axis = 0.84,
  tick = FALSE
)
panel_label("A", 2.0)
title(
  main = "Direction-aligned effect differences",
  line = 1.7,
  cex.main = 1.05,
  font.main = 2
)
mtext(
  "Color scale: pale yellow = lower z; dark purple = higher z; values capped at 12",
  side = 1,
  line = 5.8,
  cex = 0.70,
  col = soft$grey
)

# B. One row per lead, with exact counts beside each point.
par(mar = c(6.0, 13.2, 3.3, 6.2))
y <- seq_len(nrow(specificity))
point_fill <- ifelse(
  grepl("Tier 1", specificity$tier),
  soft$teal,
  ifelse(
    grepl("Tier 2", specificity$tier),
    soft$gold,
    ifelse(grepl("Tier 3", specificity$tier), soft$rose, soft$grey)
  )
)
plot(
  specificity$predominant_fraction,
  y,
  pch = 21,
  cex = 1.08,
  bg = point_fill,
  col = soft$ink,
  lwd = 1.15,
  yaxt = "n",
  xlim = c(0.58, 1.14),
  ylim = c(0.5, nrow(specificity) + 0.5),
  xlab = "Proportion of qualified comparisons\nthat are migraine-predominant",
  ylab = "",
  bty = "l"
)
abline(
  v = c(0.60, 0.75, 0.95),
  lty = c(3, 2, 2),
  col = c(soft$grey, soft$grey, soft$grey),
  lwd = 1.2
)
axis(
  2,
  at = y,
  labels = paste(specificity$lead_id, specificity$nearest_genes),
  las = 1,
  cex.axis = 0.74,
  tick = FALSE
)
text(
  1.02,
  y,
  labels = paste0(
    specificity$n_migraine_predominant,
    "/",
    specificity$n_power_qualified
  ),
  adj = 0,
  cex = 0.78,
  col = soft$ink
)
panel_label("B", 2.0)
title(
  main = "Lead-level specificity",
  line = 1.7,
  cex.main = 1.05,
  font.main = 2
)

# C. Threshold sensitivity with explicit callouts.
par(mar = c(5.2, 5.0, 3.3, 1.5))
thresholds <- seq(0.4, 1.0, by = 0.02)
counts <- vapply(
  thresholds,
  function(value) sum(specificity$predominant_fraction >= value),
  integer(1)
)
plot(
  thresholds,
  counts,
  type = "s",
  lwd = 2.2,
  col = soft$ink,
  xlab = "Minimum migraine-predominant proportion",
  ylab = "Lead regions retained",
  ylim = c(0, 22),
  bty = "l"
)
for (index in seq_along(thresholds)) {
  rect(
    thresholds[index],
    0,
    if (index < length(thresholds)) thresholds[index + 1] else 1.0,
    counts[index],
    col = "#BFDCD6",
    border = NA
  )
}
lines(thresholds, counts, type = "s", lwd = 2.2, col = soft$ink)
points(
  thresholds,
  counts,
  pch = 21,
  cex = 0.72,
  bg = soft$gold,
  col = soft$ink
)
abline(v = c(0.60, 0.75), lty = c(3, 2), col = soft$grey)
text(0.605, 20.8, "0.60", adj = 0, cex = 0.78, font = 2)
text(0.755, 20.8, "0.75", adj = 0, cex = 0.78, font = 2)
threshold_080 <- counts[which.min(abs(thresholds - 0.80))]
text(
  0.805,
  14.1,
  paste0("0.80: ", threshold_080),
  adj = 0,
  cex = 0.82,
  font = 2,
  col = "#173644"
)
arrows(
  0.80,
  17.7,
  0.80,
  15.0,
  length = 0.06,
  col = "#173644",
  lwd = 1.2
)
panel_label("C", 2.0)
title(
  main = "Sensitivity to the specificity threshold",
  line = 1.7,
  cex.main = 1.05,
  font.main = 2
)
dev.off()

cat(figure_path, "\n")
