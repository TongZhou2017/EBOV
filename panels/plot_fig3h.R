#!/usr/bin/env Rscript
# Standalone script for Figure 3h.
args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", args[grep("^--file=", args)])
this_dir <- normalizePath(dirname(this_file), winslash = "/")

source(file.path(this_dir, "fig3_common.R"))
source(file.path(this_dir, "panel_common.R"))

outdir <- Sys.getenv("EBOV_OUTPUT_DIR", "outputs/Fig3h")
panel <- build_fig3h()
w <- attr(panel, "width_mm")
h <- attr(panel, "height_mm")
if (is.null(w) || is.null(h)) {
  w <- 7 * 25.4
  h <- 7 * 25.4
}
save_panel(panel, file.path(outdir, "fig_ebov_fig3h.png"), width = w / 25.4, height = h / 25.4)
