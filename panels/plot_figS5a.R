#!/usr/bin/env Rscript
# Standalone script for Figure S5a.
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "figs5_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/FigS5a")
panel <- build_figS5a()
save_panel(panel, file.path(outdir, "fig_ebov_figS5a.png"))
