#!/usr/bin/env Rscript
# Standalone script for Figure S2a.
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "fig2_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/FigS2a")
panel <- build_figS2a()
save_panel(panel, file.path(outdir, "fig_ebov_figS2a.png"))
