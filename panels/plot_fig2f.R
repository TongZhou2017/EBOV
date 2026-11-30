#!/usr/bin/env Rscript
# Standalone script for Figure 2f.
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "fig2_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/Fig2f")
panel <- build_fig2f()
save_panel(panel, file.path(outdir, "fig_ebov_fig2f.png"))
