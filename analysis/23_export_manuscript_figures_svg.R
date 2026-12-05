root <- normalizePath(getwd(), mustWork = TRUE)
svg_dir <- file.path(
  "C:/Users/12963/Desktop/1203",
  "migraine_comparator_targets_output",
  "figures svg"
)
dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)

# The original figure scripts call png() with a fixed filename. Redirect that
# call to Cairo SVG while preserving every panel's dimensions and layout.
png <- function(
  filename,
  width = 480,
  height = 480,
  units = "px",
  pointsize = 12,
  bg = "white",
  ...
) {
  stem <- tools::file_path_sans_ext(basename(filename))
  grDevices::svg(
    filename = file.path(svg_dir, paste0(stem, ".svg")),
    width = width,
    height = height,
    pointsize = pointsize,
    bg = bg,
    onefile = FALSE
  )
}

source(file.path(root, "analysis", "07_publication_figures.R"), local = .GlobalEnv)
source(file.path(root, "analysis", "07b_revise_figure2.R"), local = .GlobalEnv)
source(file.path(root, "analysis", "07c_revise_figure3.R"), local = .GlobalEnv)
source(file.path(root, "analysis", "17_extended_evidence_figure.R"), local = .GlobalEnv)

expected <- c(
  "Figure1_design.svg",
  "Figure2_endpoints.svg",
  "Figure3_specificity.svg",
  "Figure4_targets.svg",
  "Figure5_validation.svg",
  "Figure6_trials.svg",
  "Figure7_tissue_mr_coloc.svg"
)
missing <- expected[!file.exists(file.path(svg_dir, expected))]
if (length(missing)) {
  stop("Missing SVG outputs: ", paste(missing, collapse = ", "))
}
cat("SVG_DIR=", svg_dir, "\n", sep = "")
cat(paste(file.path(svg_dir, expected), collapse = "\n"), "\n")
