#!/usr/bin/env Rscript
# Standalone script for Figure S3a.
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "figs3_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", Sys.getenv("EBOV_FIG_OUTPUT_DIR", "outputs/FigS3a"))
panel <- build_figS3a()
save_panel(panel, file.path(outdir, "fig_ebov_figS3a.png"), width = 183, height = 42, units = "mm", dpi = 300)
