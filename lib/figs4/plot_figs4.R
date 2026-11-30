#!/usr/bin/env Rscript
# Figure S4 composite as editable vectors.
# a-d from plot_tree_layers.R
# English only; Arial.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(svglite)
})

DATA <- .ebov_data_here
FIGS <- file.path(DATA, "figs")
ART <- file.path(DATA, "artifacts")
dir.create(ART, showWarnings = FALSE, recursive = TRUE)
dir.create(FIGS, showWarnings = FALSE, recursive = TRUE)

options(ebov.save_tree_page = FALSE)
source(.ebov_script("plot_tree_layers.R"), local = FALSE)
if (!exists("page")) {
  stop("tree source did not create page")
}

tree_svg <- file.path(ART, "tree_layers.svg")
svglite::svglite(tree_svg, width = 11.2, height = 10.2, bg = "white")
print(page)
dev.off()
if (!file.exists(tree_svg) || file.info(tree_svg)$size < 1000) {
  stop("failed to write ", tree_svg)
}

py <- Sys.getenv("EBOV_PYTHON", unset = "python3")
if (!file.exists(py) && py != "python3") {
  py <- "python3"
}
compose <- file.path(DATA, "scripts/compose_tree_vector.py")
rc <- system2(py, compose)
if (rc != 0) {
  stop("compose_tree_vector.py failed")
}

message("Wrote ", file.path(FIGS, "figS4.{svg,pdf,png,tiff}"))
