#!/usr/bin/env Rscript
# Standalone script for Figure 5b (dN in unpaired vs paired regions).
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "fig5_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/Fig5b")
panel <- build_fig5b()
save_panel(panel, file.path(outdir, "fig_ebov_fig5b.png"), width = 2.2, height = 2.2, dpi = 600)
