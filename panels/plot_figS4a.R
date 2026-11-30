#!/usr/bin/env Rscript
# Standalone script for Figure S4a.
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "figs4_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/FigS4a")
panel <- build_figS4a()
save_panel(panel, file.path(outdir, "fig_ebov_figS4a.png"), width = 7.2, height = 10.2, limitsize = FALSE)
