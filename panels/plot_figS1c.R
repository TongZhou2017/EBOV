#!/usr/bin/env Rscript
# Standalone script for Figure S1c (Vero 18S rRNA ROC curve).
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "figs1_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/FigS1c")
panel <- build_figS1c()
save_panel(panel, file.path(outdir, "fig_ebov_figS1c.png"), width = 3.0, height = 3.0)
