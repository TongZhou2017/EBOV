#!/usr/bin/env Rscript
# Standalone script for Figure S3d.
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "figs3_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", Sys.getenv("EBOV_FIG_OUTPUT_DIR", "outputs/FigS3d"))
panel <- build_figS3d()
save_panel(panel, file.path(outdir, "fig_ebov_figS3d.png"), width = 33.5, height = 50, units = "mm", dpi = 300)
