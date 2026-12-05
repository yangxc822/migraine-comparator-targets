root <- normalizePath(getwd(), mustWork = TRUE)
table_dir <- file.path(root, "tables")
figure_dir <- file.path(root, "figures")

specificity <- read.csv(
  file.path(table_dir, "table3_locus_specificity_summary.csv"),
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
  green = "#809B70",
  pale_green = "#DFE8D8",
  grey = "#777777",
  light_grey = "#E8E8E8",
  ink = "#111111"
)

panel_label <- function(label, line = 2.0) {
  mtext(label, side = 3, adj = 0, line = line, font = 2, cex = 1.2)
}

figure_format <- tolower(Sys.getenv("FIGURE1_FORMAT", unset = "png"))
if (identical(figure_format, "svg")) {
  figure_path <- file.path(figure_dir, "Figure1_design.svg")
  svg(
    figure_path,
    width = 8.5,
    height = 11.2,
    pointsize = 14,
    bg = "white",
    family = "sans"
  )
} else {
  figure_path <- file.path(figure_dir, "Figure1_design.png")
  png(
    figure_path,
    width = 8.5,
    height = 11.2,
    units = "in",
    res = 300,
    pointsize = 14,
    bg = "white",
    type = "cairo"
  )
}
layout(
  matrix(c(1, 2, 3), nrow = 3, byrow = TRUE),
  heights = c(2.7, 4.9, 2.6)
)
par(family = "sans", col.axis = soft$ink, col.lab = soft$ink)

# A. Study flow.
par(mar = c(1.2, 1.6, 3.2, 1.6))
plot.new()
plot.window(xlim = c(0, 10), ylim = c(0, 10))
panel_label("A", 1.8)
title(
  main = "Comparator-adjusted evidence cascade",
  line = 1.5,
  cex.main = 1.04,
  font.main = 2
)
boxes <- list(
  c(0.2, 6.3, 3.1, 8.3, "FinnGen R12\n11 endpoints"),
  c(3.55, 6.3, 6.45, 8.3, "Power-qualified\ncomparator panel"),
  c(6.9, 6.3, 9.8, 8.3, "21 migraine\nlead regions"),
  c(0.2, 3.2, 3.1, 5.3, "126 effect-difference\ncontrasts"),
  c(3.55, 3.2, 6.45, 5.3, "FDR and\nprecision rules"),
  c(6.9, 3.2, 9.8, 5.3, "Tiered relative\nspecificity"),
  c(1.75, 0.3, 4.75, 2.3, "cis-eQTL mapping\nand MR"),
  c(5.25, 0.3, 8.25, 2.3, "External and\ntrial evidence")
)
box_fill <- c(
  soft$pale_blue, soft$pale_green, soft$pale_gold,
  soft$pale_teal, soft$pale_blue, soft$pale_green,
  soft$pale_gold, soft$pale_rose
)
for (index in seq_along(boxes)) {
  box <- boxes[[index]]
  rect(
    as.numeric(box[1]), as.numeric(box[2]),
    as.numeric(box[3]), as.numeric(box[4]),
    col = box_fill[index],
    border = soft$ink,
    lwd = 1.1
  )
  text(
    (as.numeric(box[1]) + as.numeric(box[3])) / 2,
    (as.numeric(box[2]) + as.numeric(box[4])) / 2,
    box[5],
    cex = 0.92,
    font = 2
  )
}
arrows(3.15, 7.3, 3.5, 7.3, length = 0.08, lwd = 1.4)
arrows(6.5, 7.3, 6.85, 7.3, length = 0.08, lwd = 1.4)
arrows(8.35, 6.2, 8.35, 5.35, length = 0.08, lwd = 1.4)
arrows(6.85, 4.25, 6.5, 4.25, length = 0.08, lwd = 1.4)
arrows(3.5, 4.25, 3.15, 4.25, length = 0.08, lwd = 1.4)
arrows(1.65, 3.1, 2.85, 2.4, length = 0.08, lwd = 1.4)
arrows(6.9, 3.1, 6.65, 2.4, length = 0.08, lwd = 1.4)
arrows(4.8, 1.3, 5.2, 1.3, length = 0.08, lwd = 1.4)

# B. Attenuation, one lead per row.
par(mar = c(5.3, 13.0, 3.3, 4.8))
x <- 1 - specificity$predominant_fraction
order_index <- order(x)
specificity <- specificity[order_index, ]
x <- x[order_index]
y <- seq_len(length(x))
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
  x,
  y,
  pch = 21,
  cex = 1.15,
  bg = point_fill,
  col = soft$ink,
  yaxt = "n",
  ylab = "",
  xlab = "Attenuation from complete\nmigraine predominance",
  xlim = c(0, 0.58),
  ylim = c(0.5, length(x) + 0.5),
  bty = "l"
)
axis(
  2,
  at = y,
  labels = paste(specificity$lead_id, specificity$nearest_genes),
  las = 1,
  cex.axis = 0.78,
  tick = FALSE
)
abline(v = c(0.25, 0.40), lty = c(2, 3), col = soft$grey)
panel_label("B", 2.0)
title(
  main = "Regional attenuation profile",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)

# C. Evidence layers.
evidence_labels <- c(
  "Regional association",
  "Effect-difference FDR",
  "cis-eQTL instrument",
  "Direction consistency",
  "External replication",
  "Stopped-trial audit"
)
evidence_values <- c(21, 126, 88, 42, 14, 5)
evidence_col <- c(
  soft$navy, soft$teal, soft$gold, soft$green, soft$blue, soft$rose
)
par(mar = c(5.0, 14.0, 3.3, 3.0))
barplot(
  rev(evidence_values),
  names.arg = rev(evidence_labels),
  horiz = TRUE,
  las = 1,
  col = rev(evidence_col),
  border = soft$ink,
  xlim = c(0, 150),
  cex.names = 0.86,
  xlab = "Observations or records",
  axes = TRUE
)
text(
  rev(evidence_values) + 3,
  seq_along(evidence_values),
  labels = rev(evidence_values),
  adj = 0,
  cex = 0.82,
  font = 2
)
panel_label("C", 2.0)
title(
  main = "Evidence layers retained for interpretation",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)
dev.off()

cat(figure_path, "\n")
