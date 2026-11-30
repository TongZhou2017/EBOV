#!/usr/bin/env Rscript
# Standalone script for Figure S4b.
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "figs4_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/FigS4b")
panel <- build_figS4b()
save_panel(panel, file.path(outdir, "fig_ebov_figS4b.png"), width = 4.0, height = 3.2, limitsize = FALSE)
