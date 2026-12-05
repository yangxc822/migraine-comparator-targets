root <- normalizePath(file.path(getwd()), mustWork = TRUE)
table_dir <- file.path(root, "tables")
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)

endpoints <- read.csv(file.path(table_dir, "table1_finngen_endpoints.csv"),
                      stringsAsFactors = FALSE)
specificity <- read.csv(file.path(table_dir, "table3_locus_specificity_summary.csv"),
                        stringsAsFactors = FALSE)
comparisons <- read.csv(file.path(data_dir, "comparator_effect_comparisons.csv"),
                        stringsAsFactors = FALSE)
effects <- read.csv(file.path(data_dir, "finngen_effect_matrix.csv"),
                    stringsAsFactors = FALSE)
candidates <- read.csv(file.path(table_dir, "table4_candidate_targets.csv"),
                       stringsAsFactors = FALSE)
mr_long <- read.csv(file.path(data_dir, "target_cis_mr_long.csv"),
                    stringsAsFactors = FALSE)
mr_compare <- read.csv(file.path(data_dir, "target_cis_mr_comparisons.csv"),
                       stringsAsFactors = FALSE)
external <- read.csv(file.path(table_dir, "table5_external_replication.csv"),
                     stringsAsFactors = FALSE)
trials <- read.csv(file.path(table_dir, "table4_trial_stop_summary.csv"),
                   stringsAsFactors = FALSE)
trial_cases <- read.csv(file.path(table_dir, "tableS4_trial_safety_audit.csv"),
                        stringsAsFactors = FALSE)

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
  green = "#809b70",
  pale_green = "#dfe8d8",
  grey = "#8c8c8c",
  pale_grey = "#e8e8e8",
  ink = "#000000",
  white = "#ffffff"
)

palette_div <- colorRampPalette(c(soft$pale_rose, soft$white, soft$pale_teal))(101)
palette_seq <- colorRampPalette(c(soft$white, soft$pale_blue, soft$navy))(101)
palette_reason <- c(soft$navy, soft$teal, soft$gold, soft$rose,
                    soft$green, soft$blue, soft$pale_gold, soft$pale_teal)

panel_label <- function(label, line = 1.8) {
  mtext(label, side = 3, adj = 0, line = line, font = 2, cex = 1.15)
}

open_png <- function(filename, height = 8.0, width = 7.2) {
  png(file.path(figure_dir, filename), width = width, height = height,
      units = "in", res = 300, bg = "white", type = "cairo")
}

close_png <- function() dev.off()

# Figure 1. Study design.
open_png("Figure1_design.png", height = 8.4, width = 7.2)
layout(matrix(c(1, 1, 2, 2, 3, 3), nrow = 3, byrow = TRUE),
       heights = c(2.5, 2.3, 2.3))
par(mar = c(1.2, 1.2, 3.0, 1.2), family = "sans")
plot.new()
plot.window(xlim = c(0, 10), ylim = c(0, 10))
panel_label("A", 1.0)
title(main = "Comparator-adjusted evidence cascade", line = 1.4,
      cex.main = 1.15, font.main = 2)
boxes <- list(
  c(0.3, 6.2, 3.0, 8.2, "FinnGen R12\n11 endpoints"),
  c(3.6, 6.2, 6.4, 8.2, "Power-qualified\ncomparator panel"),
  c(7.0, 6.2, 9.7, 8.2, "21 migraine\nlead regions"),
  c(0.3, 3.2, 3.0, 5.3, "126 effect-difference\ncontrasts"),
  c(3.6, 3.2, 6.4, 5.3, "FDR and\nleave-one checks"),
  c(7.0, 3.2, 9.7, 5.3, "Tiered relative\nspecificity"),
  c(1.8, 0.3, 4.8, 2.3, "cis-eQTL mapping\nand MR"),
  c(5.2, 0.3, 8.2, 2.3, "External and\ntrial evidence")
)
box_fill <- c(soft$pale_blue, soft$pale_green, soft$pale_gold,
              soft$pale_teal, soft$pale_blue, soft$pale_green,
              soft$pale_gold, soft$pale_rose)
for (i in seq_along(boxes)) {
  b <- boxes[[i]]
  rect(as.numeric(b[1]), as.numeric(b[2]), as.numeric(b[3]), as.numeric(b[4]),
       col = box_fill[i], border = soft$ink, lwd = 1.1)
  text((as.numeric(b[1]) + as.numeric(b[3])) / 2,
       (as.numeric(b[2]) + as.numeric(b[4])) / 2,
       b[5], cex = 0.85, font = 2)
}
arrows(3.1, 7.2, 3.55, 7.2, length = 0.08, lwd = 1.4)
arrows(6.45, 7.2, 6.95, 7.2, length = 0.08, lwd = 1.4)
arrows(8.35, 6.1, 8.35, 5.42, length = 0.08, lwd = 1.4)
arrows(6.95, 4.25, 6.4, 4.25, length = 0.08, lwd = 1.4)
arrows(3.55, 4.25, 3.0, 4.25, length = 0.08, lwd = 1.4)
arrows(1.65, 3.1, 3.0, 2.4, length = 0.08, lwd = 1.4)
arrows(7.0, 3.1, 6.7, 2.4, length = 0.08, lwd = 1.4)
arrows(4.9, 1.3, 5.1, 1.3, length = 0.08, lwd = 1.4)

par(mar = c(4.0, 5.4, 3.0, 1.0))
x <- 1 - specificity$predominant_fraction
ord <- order(x)
plot(x[ord], seq_along(x), pch = 21, cex = 1.6,
     bg = ifelse(grepl("Tier 1", specificity$tier[ord]), soft$teal,
                 ifelse(grepl("Tier 2", specificity$tier[ord]),
                        soft$gold, soft$rose)),
     col = soft$ink, yaxt = "n", ylab = "",
     xlab = "Attenuation from complete migraine predominance",
     xlim = c(0, 0.55), ylim = c(0.5, length(x) + 0.5),
     bty = "l")
axis(2, at = seq_along(x), labels = specificity$nearest_genes[ord],
     las = 2, cex.axis = 0.72, tick = FALSE)
abline(v = c(0.25, 0.4), lty = c(2, 3), col = soft$grey)
legend("bottomright", legend = c("Tier 1", "Tier 2", "Tier 3"),
       pt.bg = c(soft$teal, soft$gold, soft$rose), pch = 21,
       col = soft$ink, bty = "n", cex = 0.75)
panel_label("B", 1.2)
title(main = "Regional attenuation profile", line = 1.6,
      cex.main = 1.05, font.main = 2)

par(mar = c(4.2, 5.4, 3.0, 1.0))
evidence_labels <- c("Regional association",
                     "Effect-difference FDR",
                     "cis-eQTL instrument",
                     "Direction consistency",
                     "External replication",
                     "Stopped-trial audit")
evidence_values <- c(21, 126, 88, 42, 14, 5)
evidence_col <- c(soft$navy, soft$teal, soft$gold, soft$green,
                  soft$blue, soft$rose)
barplot(evidence_values, names.arg = evidence_labels, horiz = TRUE,
        las = 1, col = evidence_col, border = soft$ink,
        xlim = c(0, 140), cex.names = 0.72, xlab = "Observations or records",
        main = "", axes = TRUE)
panel_label("C", 1.2)
title(main = "Evidence layers retained for interpretation", line = 1.6,
      cex.main = 1.05, font.main = 2)
mtext("FDR, false discovery rate.", side = 1, line = 3.2, cex = 0.68)
close_png()

# Figure 2. Endpoint landscape.
open_png("Figure2_endpoints.png", height = 8.2, width = 7.2)
layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE), heights = c(1.15, 1))
par(mar = c(5.2, 5.2, 3.0, 1.2), family = "sans")
cex_bubble <- 1.2 + 4.0 * sqrt(endpoints$num_gw_significant / max(endpoints$num_gw_significant))
plot(endpoints$num_cases / 1000, endpoints$num_gw_significant,
     pch = 21, cex = cex_bubble,
     bg = ifelse(endpoints$role == "primary", soft$gold,
                 ifelse(endpoints$role == "comparator", soft$teal, soft$rose)),
     col = soft$ink, xlab = "Cases (thousands)", ylab = "Genome-wide significant loci",
     bty = "l", xlim = c(0, 270), ylim = c(0, 95))
text(endpoints$num_cases / 1000, endpoints$num_gw_significant,
     labels = endpoints$label, pos = 3, cex = 0.62)
abline(h = 5, lty = 2, col = soft$grey)
panel_label("A", 1.4)
title(main = "Phenotype scale and genetic yield", line = 1.8,
      cex.main = 1.12, font.main = 2)
legend("topleft", legend = c("Primary", "Comparator", "Sensitivity"),
       pt.bg = c(soft$gold, soft$teal, soft$rose), pch = 21,
       col = soft$ink, bty = "n", cex = 0.72)

par(mar = c(5.0, 7.3, 3.0, 1.0))
heat <- xtabs(beta ~ lead_id + short_label, data = effects)
heat <- heat[order(as.numeric(sub("L", "", rownames(heat)))), ,
             drop = FALSE]
heat_cap <- pmax(pmin(heat, 0.25), -0.25)
image(seq_len(ncol(heat_cap)), seq_len(nrow(heat_cap)), t(heat_cap),
      col = palette_div, axes = FALSE, xlab = "", ylab = "",
      zlim = c(-0.25, 0.25))
axis(1, at = seq_len(ncol(heat_cap)), labels = colnames(heat_cap),
     las = 2, cex.axis = 0.66, tick = FALSE)
axis(2, at = seq_len(nrow(heat_cap)), labels = rownames(heat_cap),
     las = 2, cex.axis = 0.60, tick = FALSE)
panel_label("B", 1.4)
title(main = "Signed effects across endpoints", line = 1.8,
      cex.main = 1.0, font.main = 2)

par(mar = c(5.0, 5.2, 3.0, 1.0))
relations <- as.data.frame.matrix(table(
  comparisons$comparator_label,
  factor(comparisons$relation,
         levels = c("migraine-predominant", "similar", "power-limited"))
))
relations <- relations[order(relations[["migraine-predominant"]], decreasing = TRUE), ]
barplot(t(as.matrix(relations)), beside = FALSE, horiz = TRUE,
        col = c(soft$teal, soft$pale_gold, soft$pale_grey),
        border = soft$ink, las = 1, cex.names = 0.65,
        xlab = "Contrasts", axes = TRUE)
legend("bottomright", legend = c("Migraine-predominant", "Similar",
                                  "Power-limited"),
       fill = c(soft$teal, soft$pale_gold, soft$pale_grey),
       border = soft$ink, bty = "n", cex = 0.62)
panel_label("C", 1.4)
title(main = "Effect-difference classification", line = 1.8,
      cex.main = 0.98, font.main = 2)
close_png()

# Figure 3. Specificity landscape.
open_png("Figure3_specificity.png", height = 8.0, width = 7.2)
layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE), heights = c(1.2, 1))
par(mar = c(5.2, 7.2, 3.2, 1.0), family = "sans")
delta_matrix <- xtabs(delta_z ~ lead_id + comparator_label,
                      data = comparisons[comparisons$available == "True", ])
delta_matrix <- delta_matrix[
  order(as.numeric(sub("L", "", rownames(delta_matrix)))), ,
  drop = FALSE
]
delta_cap <- pmax(pmin(delta_matrix, 12), -12)
image(seq_len(ncol(delta_cap)), seq_len(nrow(delta_cap)), t(delta_cap),
      col = palette_div, axes = FALSE, xlab = "", ylab = "",
      zlim = c(-12, 12))
axis(1, at = seq_len(ncol(delta_cap)), labels = colnames(delta_cap),
     las = 2, cex.axis = 0.68, tick = FALSE)
axis(2, at = seq_len(nrow(delta_cap)), labels = rownames(delta_cap),
     las = 2, cex.axis = 0.60, tick = FALSE)
panel_label("A", 1.5)
title(main = "Direction-aligned effect differences (z scale)", line = 1.9,
      cex.main = 1.08, font.main = 2)

par(mar = c(5.0, 7.2, 3.0, 1.0))
frac <- specificity$predominant_fraction
col_tier <- ifelse(grepl("Tier 1", specificity$tier), soft$teal,
                   ifelse(grepl("Tier 2", specificity$tier), soft$gold,
                          ifelse(grepl("Tier 3", specificity$tier), soft$rose,
                                 soft$grey)))
plot(frac, seq_len(nrow(specificity)), pch = 21,
     cex = 1.2 + 0.6 * specificity$n_power_qualified,
     bg = col_tier, col = soft$ink, yaxt = "n",
     xlab = "Proportion of power-qualified comparisons that are migraine-predominant",
     ylab = "", xlim = c(0.4, 1.05), bty = "l")
axis(2, at = seq_len(nrow(specificity)), labels = specificity$lead_id,
     las = 2, cex.axis = 0.68, tick = FALSE)
abline(v = c(0.6, 0.75, 0.95), lty = c(3, 2, 2), col = soft$grey)
panel_label("B", 1.4)
title(main = "Lead-level specificity and qualified comparisons", line = 1.8,
      cex.main = 0.98, font.main = 2)

par(mar = c(5.0, 5.2, 3.0, 1.0))
thresholds <- seq(0.4, 1.0, by = 0.02)
counts <- sapply(thresholds, function(t) sum(frac >= t))
plot(thresholds, counts, type = "b", pch = 21, cex = 0.7,
     bg = soft$pale_blue, col = soft$ink, lwd = 1.7,
     xlab = "Minimum proportion of migraine-predominant comparisons",
     ylab = "Leads meeting threshold", bty = "l")
polygon(c(thresholds, rev(thresholds)), c(counts, rep(0, length(counts))),
        col = adjustcolor(soft$pale_blue, alpha.f = 0.55), border = NA)
lines(thresholds, counts, lwd = 1.8, col = soft$ink)
points(thresholds, counts, pch = 21, bg = soft$pale_gold, col = soft$ink, cex = 0.62)
panel_label("C", 1.4)
title(main = "Sensitivity of the regional cut point", line = 1.8,
      cex.main = 0.98, font.main = 2)
close_png()

# Figure 4. Candidate target evidence.
open_png("Figure4_targets.png", height = 8.0, width = 7.2)
layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE), heights = c(1.15, 1))
par(mar = c(5.0, 5.4, 3.2, 1.0), family = "sans")
gene_tissue <- aggregate(eqtl_f ~ gene + tissue, data = mr_long, max)
gene_tissue$key <- paste(gene_tissue$gene, gene_tissue$tissue,
                         sep = "\n")
gene_tissue <- gene_tissue[order(gene_tissue$eqtl_f), ]
plot(gene_tissue$eqtl_f, seq_len(nrow(gene_tissue)),
     pch = 21, cex = 1.8,
     bg = ifelse(gene_tissue$tissue == "Whole_Blood", soft$rose, soft$teal),
     col = soft$ink, yaxt = "n", ylab = "",
     xlab = "Maximum cis-eQTL F statistic", bty = "l",
     xlim = c(0, max(gene_tissue$eqtl_f) * 1.08))
segments(rep(10, nrow(gene_tissue)), seq_len(nrow(gene_tissue)),
         gene_tissue$eqtl_f, seq_len(nrow(gene_tissue)),
         col = soft$blue, lwd = 1.8)
axis(2, at = seq_len(nrow(gene_tissue)), labels = gene_tissue$key,
     las = 2, cex.axis = 0.68, tick = FALSE)
abline(v = 10, lty = 2, col = soft$grey)
legend("bottomright", legend = c("Brain cortex", "Whole blood"),
       pt.bg = c(soft$teal, soft$rose), pch = 21,
       col = soft$ink, bty = "n", cex = 0.72)
panel_label("A", 1.5)
title(main = "Strength of available cis-eQTL instruments", line = 1.9,
      cex.main = 1.05, font.main = 2)

par(mar = c(5.0, 6.4, 3.0, 1.0))
mr_primary <- mr_long[mr_long$phenocode == "G6_MIGRAINE", ]
mr_primary <- mr_primary[!duplicated(paste(mr_primary$gene, mr_primary$tissue)), ]
mr_primary$key <- paste(mr_primary$gene, mr_primary$tissue, sep = " / ")
mr_primary <- mr_primary[order(mr_primary$mr_beta), ]
plot(mr_primary$mr_beta, seq_len(nrow(mr_primary)),
     xlim = range(c(mr_primary$mr_beta - 1.96 * mr_primary$mr_se,
                    mr_primary$mr_beta + 1.96 * mr_primary$mr_se)),
     pch = 21, cex = 1.5,
     bg = ifelse(mr_primary$mr_p < 0.05, soft$gold, soft$pale_blue),
     col = soft$ink, yaxt = "n", xlab = "MR estimate (log odds per eQTL effect)",
     ylab = "", bty = "l")
segments(mr_primary$mr_beta - 1.96 * mr_primary$mr_se,
         seq_len(nrow(mr_primary)),
         mr_primary$mr_beta + 1.96 * mr_primary$mr_se,
         seq_len(nrow(mr_primary)), col = soft$grey, lwd = 1.2)
points(mr_primary$mr_beta, seq_len(nrow(mr_primary)),
       pch = 21, cex = 1.5,
       bg = ifelse(mr_primary$mr_p < 0.05, soft$gold, soft$pale_blue),
       col = soft$ink)
axis(2, at = seq_len(nrow(mr_primary)), labels = mr_primary$key,
     las = 2, cex.axis = 0.66, tick = FALSE)
abline(v = 0, lty = 2, col = soft$grey)
panel_label("B", 1.4)
title(main = "Migraine cis-eQTL MR estimates", line = 1.8,
      cex.main = 0.96, font.main = 2)

par(mar = c(5.0, 5.2, 3.0, 1.0))
fdr <- sort(mr_compare$delta_mr_fdr)
plot(seq_along(fdr), fdr, type = "h", col = soft$teal, lwd = 2.5,
     xlab = "Ranked specificity contrast", ylab = "FDR",
     ylim = c(0, 1.02), bty = "l")
points(seq_along(fdr), fdr, pch = 21, bg = soft$pale_gold, col = soft$ink, cex = 0.55)
abline(h = 0.05, lty = 2, col = soft$rose, lwd = 1.5)
text(2, 0.11, "FDR = 0.05", adj = 0, cex = 0.7)
panel_label("C", 1.4)
title(main = "Gene-level specificity tests are inconclusive", line = 1.8,
      cex.main = 0.92, font.main = 2)
close_png()

# Figure 5. Replication and subtype consistency.
open_png("Figure5_validation.png", height = 8.4, width = 7.2)
layout(matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE))
par(mar = c(5.0, 5.2, 3.0, 1.0), family = "sans")
matched <- external[external$external_match == "exact_rsid", ]
matched <- merge(matched,
                 specificity[, c("lead_id", "beta")],
                 by = "lead_id", suffixes = c("", ".finn"))
external_logor <- log(matched$external_or)
plot(matched$beta, external_logor,
     xlab = "FinnGen log(OR)", ylab = "External log(OR)",
     bty = "l")
fit <- lm(external_logor ~ matched$beta)
abline(fit, lty = 2, col = soft$grey)
points(matched$beta, external_logor, pch = 21, cex = 1.5,
       bg = soft$pale_teal, col = soft$ink)
panel_label("A", 1.4)
title(main = "Exact-RSID external match", line = 1.8,
      cex.main = 0.95, font.main = 2)

barplot(c(14, 14), names.arg = c("Matched", "Direction\nconsistent"),
        col = c(soft$pale_blue, soft$pale_teal), border = soft$ink,
        ylim = c(0, 16), ylab = "Lead regions", cex.names = 0.72)
text(0.7, 14.6, "14", cex = 0.8)
text(1.9, 14.6, "14", cex = 0.8)
panel_label("B", 1.4)
title(main = "External direction check", line = 1.8,
      cex.main = 0.95, font.main = 2)

piv <- reshape(effects[effects$phenocode %in% c("G6_MIGRAINE", "MIGRAINE_TRIPTAN"),
                       c("lead_id", "phenocode", "beta")],
               idvar = "lead_id", timevar = "phenocode", direction = "wide")
plot(piv$beta.G6_MIGRAINE, piv$beta.MIGRAINE_TRIPTAN,
     pch = 21, cex = 1.5, bg = soft$pale_gold, col = soft$ink,
     xlab = "Clinical migraine beta", ylab = "Triptan-purchase beta", bty = "l")
abline(h = 0, v = 0, lty = 2, col = soft$grey)
panel_label("C", 1.4)
title(main = "Triptan sensitivity", line = 1.8,
      cex.main = 0.95, font.main = 2)

piv2 <- reshape(effects[
  effects$phenocode %in% c("G6_MIGRAINE_WITH_AURA", "G6_MIGRAINE_NO_AURA"),
  c("lead_id", "phenocode", "beta")
], idvar = "lead_id", timevar = "phenocode", direction = "wide")
plot(piv2$beta.G6_MIGRAINE_WITH_AURA, piv2$beta.G6_MIGRAINE_NO_AURA,
     pch = 21, cex = 1.5, bg = soft$pale_rose, col = soft$ink,
     xlab = "With-aura beta", ylab = "Without-aura beta", bty = "l")
abline(a = 0, b = 1, lty = 2, col = soft$grey)
panel_label("D", 1.4)
title(main = "Aura subtype concordance", line = 1.8,
      cex.main = 0.95, font.main = 2)
close_png()

# Figure 6. Stopped-trial evidence.
open_png("Figure6_trials.png", height = 7.8, width = 7.2)
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1.1, 1))
par(mar = c(5.0, 7.3, 3.2, 1.0), family = "sans")
trials <- trials[order(trials$count), ]
plot(trials$count, seq_len(nrow(trials)), pch = 21, cex = 2.0,
     bg = palette_reason[seq_len(nrow(trials))], col = soft$ink,
     yaxt = "n", ylab = "", xlab = "Stopped studies", bty = "l",
     xlim = c(0, max(trials$count) * 1.08))
segments(rep(0, nrow(trials)), seq_len(nrow(trials)),
         trials$count, seq_len(nrow(trials)), col = soft$grey, lwd = 1.4)
axis(2, at = seq_len(nrow(trials)), labels = trials$reason_category,
     las = 2, cex.axis = 0.65, tick = FALSE)
panel_label("A", 1.5)
title(main = "Recorded stop reasons (n = 174)", line = 1.9,
      cex.main = 1.02, font.main = 2)

par(mar = c(4.8, 5.2, 3.0, 1.0))
safety <- trials[trials$reason_category == "Safety or toxicity", ]
clinical <- trials[trials$reason_category == "Efficacy or futility", ]
barplot(c(safety$count, clinical$count),
        names.arg = c("Safety or\ntoxicity", "Efficacy or\nfutility"),
        col = c(soft$pale_rose, soft$pale_gold), border = soft$ink,
        ylim = c(0, 9), ylab = "Stopped studies", cex.names = 0.72)
text(c(0.7, 1.9), c(5.3, 7.3), labels = c("5", "7"), cex = 0.8)
panel_label("B", 1.4)
title(main = "Pharmacologic stop reasons", line = 1.8,
      cex.main = 0.95, font.main = 2)

par(mar = c(1.0, 1.0, 3.0, 1.0))
plot.new()
plot.window(xlim = c(0, 10), ylim = c(0, 10))
panel_label("C", 1.2)
title(main = "Five safety-linked stopped studies", line = 1.6,
      cex.main = 1.02, font.main = 2)
case_labels <- c(
  "Telcagepant\nCGRP receptor",
  "Raseglurant\nmGluR5",
  "LY2300559\nTarget not annotated",
  "PF-05180999\nPDE2",
  "Frovatriptan\n5-HT1B/1D"
)
case_detail <- c(
  "transaminase elevation",
  "liver-function abnormality",
  "ALT/AST elevation",
  "safety concerns",
  "adverse effects in sister study"
)
xpos <- c(1.0, 4.0, 7.0, 2.5, 6.0)
ypos <- c(7.2, 7.2, 7.2, 3.0, 3.0)
points(xpos, ypos, pch = 21, cex = 3.0,
       bg = c(soft$pale_rose, soft$pale_gold, soft$pale_gold,
              soft$pale_rose, soft$pale_teal), col = soft$ink)
text(xpos, ypos - 1.2, case_labels, cex = 0.68, font = 2)
text(xpos, ypos + 1.3, case_detail, cex = 0.62)
text(5, 0.3,
     "Stopped-trial evidence is hypothesis-generating and does not establish on-target toxicity.",
     cex = 0.66, font = 3)
close_png()

cat("Generated figures:\n")
print(list.files(figure_dir, pattern = "^Figure[1-6].*[.]png$", full.names = FALSE))
