#!/usr/bin/env Rscript
# Standalone script for Figure 5e (Cov6 structure model).
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "fig5_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/Fig5e")
panel <- build_fig5e()
save_panel(panel, file.path(outdir, "fig_ebov_fig5e.png"), width = 4.2, height = 2.5, dpi = 600)
