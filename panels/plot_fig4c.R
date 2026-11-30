#!/usr/bin/env Rscript
# Standalone script for Figure 4c: paired fraction by genomic region (in vivo).
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "fig4_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/Fig4c")
panel <- build_fig4c()

# One cell of seven across the 183 mm Fig 4a page.
width_in <- 183 / 7 / 25.4
height_in <- 3.85 * (width_in / 3.25)
save_panel(panel, file.path(outdir, "fig_ebov_fig4c.png"), width = width_in, height = height_in, dpi = 600)
