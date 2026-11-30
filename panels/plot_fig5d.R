#!/usr/bin/env Rscript
# Standalone script for Figure 5d (Gini coefficient by class).
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "fig5_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/Fig5d")
panel <- build_fig5d()
save_panel(panel, file.path(outdir, "fig_ebov_fig5d.png"), width = 2.2, height = 2.2, dpi = 600)
