root <- normalizePath(getwd(), mustWork = TRUE)
table_dir <- file.path(root, "tables")
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")

definitions <- read.csv(
  file.path(table_dir, "table3_locus_specificity_summary.csv"),
  stringsAsFactors = FALSE
)
external <- read.csv(
  file.path(table_dir, "table5_external_replication.csv"),
  stringsAsFactors = FALSE
)
effects <- read.csv(
  file.path(data_dir, "finngen_effect_matrix.csv"),
  stringsAsFactors = FALSE
)

soft <- list(
  pale_blue = "#DDEAF0",
  pale_teal = "#D8ECE9",
  pale_gold = "#F4E7C9",
  pale_rose = "#F1DDE1",
  teal = "#4F928F",
  gold = "#C49A52",
  rose = "#A96772",
  grey = "#777777",
  ink = "#111111"
)

png(
  file.path(figure_dir, "Figure5_validation.png"),
  width = 8.5,
  height = 9.6,
  units = "in",
  res = 300,
  pointsize = 14,
  bg = "white",
  type = "cairo"
)
layout(matrix(1:4, nrow = 2, byrow = TRUE))
par(family = "sans", col.axis = soft$ink, col.lab = soft$ink)

# A. Exact-RSID direction concordance.
matched <- external[external$external_match == "exact_rsid", ]
matched <- merge(
  matched,
  definitions[, c("lead_id", "beta")],
  by = "lead_id",
  suffixes = c("", ".finn")
)
par(mar = c(5.2, 5.2, 3.5, 1.5))
plot(
  matched$beta,
  log(matched$external_or),
  xlab = "FinnGen log(OR)",
  ylab = "External log(OR)",
  pch = 21,
  cex = 1.4,
  bg = soft$pale_teal,
  col = soft$ink,
  bty = "l"
)
abline(
  lm(log(matched$external_or) ~ matched$beta),
  lty = 2,
  col = soft$grey
)
mtext("A", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.15)
title(
  main = "Exact-RSID external match",
  line = 1.7,
  cex.main = 0.98,
  font.main = 2
)

# B. Direction counts.
par(mar = c(5.2, 5.2, 3.5, 1.5))
barplot(
  c(14, 14),
  names.arg = c("Exact match", "Concordant\ndirection"),
  col = c(soft$pale_blue, soft$pale_teal),
  border = soft$ink,
  ylim = c(0, 16),
  ylab = "Lead regions",
  cex.names = 0.86
)
text(c(0.7, 1.9), c(14.5, 14.5), c("14", "14"), cex = 0.9, font = 2)
mtext("B", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.15)
title(
  main = "External direction check",
  line = 1.7,
  cex.main = 0.98,
  font.main = 2
)

# C. Triptan-purchase concordance.
triptan <- reshape(
  effects[
    effects$phenocode %in% c("G6_MIGRAINE", "MIGRAINE_TRIPTAN"),
    c("lead_id", "phenocode", "beta")
  ],
  idvar = "lead_id",
  timevar = "phenocode",
  direction = "wide"
)
par(mar = c(5.2, 5.2, 3.5, 1.5))
plot(
  triptan$beta.G6_MIGRAINE,
  triptan$beta.MIGRAINE_TRIPTAN,
  pch = 21,
  cex = 1.4,
  bg = soft$pale_gold,
  col = soft$ink,
  xlab = "Clinical migraine beta",
  ylab = "Triptan-purchase beta",
  bty = "l"
)
abline(h = 0, v = 0, lty = 2, col = soft$grey)
mtext("C", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.15)
title(
  main = "Triptan-purchase sensitivity",
  line = 1.7,
  cex.main = 0.98,
  font.main = 2
)

# D. Aura subtype concordance.
aura <- reshape(
  effects[
    effects$phenocode %in% c(
      "G6_MIGRAINE_WITH_AURA",
      "G6_MIGRAINE_NO_AURA"
    ),
    c("lead_id", "phenocode", "beta")
  ],
  idvar = "lead_id",
  timevar = "phenocode",
  direction = "wide"
)
par(mar = c(5.2, 5.2, 3.5, 1.5))
plot(
  aura$beta.G6_MIGRAINE_WITH_AURA,
  aura$beta.G6_MIGRAINE_NO_AURA,
  pch = 21,
  cex = 1.4,
  bg = soft$pale_rose,
  col = soft$ink,
  xlab = "Migraine with-aura beta",
  ylab = "Migraine without-aura beta",
  bty = "l"
)
abline(a = 0, b = 1, lty = 2, col = soft$grey)
mtext("D", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.15)
title(
  main = "Aura subtype concordance",
  line = 1.7,
  cex.main = 0.98,
  font.main = 2
)
dev.off()

cat(file.path(figure_dir, "Figure5_validation.png"), "\n")
