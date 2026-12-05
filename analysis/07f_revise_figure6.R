root <- normalizePath(getwd(), mustWork = TRUE)
table_dir <- file.path(root, "tables")
figure_dir <- file.path(root, "figures")

trials <- read.csv(
  file.path(table_dir, "table4_trial_stop_summary.csv"),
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
  grey = "#777777",
  light_grey = "#E8E8E8",
  ink = "#111111"
)

png(
  file.path(figure_dir, "Figure6_trials.png"),
  width = 8.5,
  height = 10.4,
  units = "in",
  res = 300,
  pointsize = 14,
  bg = "white",
  type = "cairo"
)
layout(
  matrix(c(1, 2, 3), nrow = 3, byrow = TRUE),
  heights = c(3.8, 2.6, 3.0)
)
par(family = "sans", col.axis = soft$ink, col.lab = soft$ink)

# A. Stop reasons.
trials <- trials[order(trials$count), ]
reason_fill <- c(
  "Enrollment" = soft$navy,
  "Other" = soft$blue,
  "Funding or business" = soft$teal,
  "Missing reason" = soft$grey,
  "Administrative or logistics" = soft$gold,
  "COVID-19" = soft$green,
  "Efficacy or futility" = soft$pale_gold,
  "Safety or toxicity" = soft$rose
)
par(mar = c(5.0, 16.0, 3.4, 3.5))
y <- seq_len(nrow(trials))
plot(
  trials$count,
  y,
  pch = 21,
  cex = 1.8,
  bg = unname(reason_fill[trials$reason_category]),
  col = soft$ink,
  yaxt = "n",
  ylab = "",
  xlab = "Stopped studies",
  xlim = c(0, max(trials$count) * 1.15),
  ylim = c(0.5, nrow(trials) + 0.5),
  bty = "l"
)
segments(0, y, trials$count, y, col = soft$grey, lwd = 1.5)
points(
  trials$count,
  y,
  pch = 21,
  cex = 1.8,
  bg = unname(reason_fill[trials$reason_category]),
  col = soft$ink
)
axis(
  2,
  at = y,
  labels = trials$reason_category,
  las = 1,
  cex.axis = 0.86,
  tick = FALSE
)
text(
  trials$count + 2,
  y,
  labels = trials$count,
  adj = 0,
  cex = 0.82,
  font = 2
)
mtext("A", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.2)
title(
  main = "Recorded stop reasons (n = 174)",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)

# B. Pharmacologic reasons.
safety <- trials$count[trials$reason_category == "Safety or toxicity"]
clinical <- trials$count[trials$reason_category == "Efficacy or futility"]
par(mar = c(5.0, 8.0, 3.4, 2.0))
barplot(
  c(safety, clinical),
  names.arg = c("Safety or\ntoxicity", "Efficacy or\nfutility"),
  col = c(soft$pale_rose, soft$pale_gold),
  border = soft$ink,
  ylim = c(0, 9),
  ylab = "Stopped studies",
  cex.names = 0.88
)
text(c(0.7, 1.9), c(safety + 0.7, clinical + 0.7), c(safety, clinical),
     cex = 0.9, font = 2)
mtext("B", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.2)
title(
  main = "Pharmacologic stop reasons",
  line = 1.7,
  cex.main = 1.0,
  font.main = 2
)

# C. Safety cases as a clean label list.
par(mar = c(2.0, 1.8, 3.4, 1.8))
plot.new()
plot.window(xlim = c(0, 10), ylim = c(0, 6))
mtext("C", side = 3, adj = 0, line = 2.0, font = 2, cex = 1.2)
title(
  main = "Five safety-linked stopped studies",
  line = 1.7,
  cex.main = 1.02,
  font.main = 2
)
cases <- data.frame(
  drug = c(
    "LY2300559",
    "Frovatriptan",
    "Telcagepant",
    "ADX10059 / GRM5",
    "PF-05180999"
  ),
  reason = c(
    "ALT/AST elevation",
    "Adverse effects in a sister study",
    "Serum transaminase elevation",
    "Liver-function abnormalities",
    "Safety concerns"
  ),
  y = 5:1
)
segments(0.1, cases$y - 0.38, 9.9, cases$y - 0.38, col = soft$light_grey)
text(0.15, cases$y, cases$drug, adj = 0, cex = 0.88, font = 2)
text(3.65, cases$y, cases$reason, adj = 0, cex = 0.86)
text(
  5,
  0.2,
  "Stopped-trial evidence remains hypothesis-generating.",
  cex = 0.78,
  font = 3,
  col = soft$grey
)
dev.off()

cat(file.path(figure_dir, "Figure6_trials.png"), "\n")
