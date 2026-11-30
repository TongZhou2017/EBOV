# Figure S1 panel helpers.
#
# Compute ROC curves from rRNA SHAPE .out files, 2'-OH accessibility
# tables, and standard human 18S/28S .dot files placed under data/FigS1.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(extrafont)
})

this_file <- normalizePath(sys.frames()[[1]]$ofile, winslash = "/")
this_dir <- dirname(this_file)
package_root <- normalizePath(file.path(this_dir, ".."), winslash = "/")

data_dir <- Sys.getenv("EBOV_FIG_DATA_DIR", unset = "")
if (!nzchar(data_dir)) {
  data_dir <- Sys.getenv("EBOV_DATA_DIR", unset = "")
}
if (!nzchar(data_dir)) {
  data_dir <- file.path(package_root, "data", "FigS1")
}

out_dir <- Sys.getenv("EBOV_FIG_OUTPUT_DIR", unset = "")
if (!nzchar(out_dir)) {
  out_dir <- Sys.getenv("EBOV_OUTPUT_DIR", unset = "")
}
if (!nzchar(out_dir)) {
  out_dir <- tempdir()
}

roc_script <- file.path(this_dir, "figs1_roc.py")

try(extrafont::loadfonts(device = "pdf", quiet = TRUE), silent = TRUE)
if (!"Arial" %in% extrafont::fonts()) {
  font_dirs <- Sys.getenv(
    "EBOV_FONT_DIR",
    "/usr/share/fonts/truetype/msttcorefonts"
  )
  try(
    extrafont::font_import(
      paths = font_dirs,
      recursive = FALSE,
      prompt = FALSE,
      pattern = "^[Aa]rial"
    ),
    silent = TRUE
  )
  try(extrafont::loadfonts(device = "pdf", quiet = TRUE), silent = TRUE)
}
base_family <- if ("Arial" %in% extrafont::fonts()) "Arial" else "sans"

plus_col <- "#8B1538"

tag_theme <- theme(
  plot.tag = element_text(
    size = 8, face = "bold", family = base_family, hjust = 0, vjust = 1
  ),
  plot.tag.position = c(0.0, 1.0)
)

theme_line <- theme_classic(base_size = 6.5, base_family = base_family) +
  theme(
    axis.line = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks.length = unit(0.9, "mm"),
    axis.title = element_text(size = 6.0, family = base_family),
    axis.text = element_text(size = 5.3, colour = "black", family = base_family),
    plot.subtitle = element_text(
      size = 6.2, face = "bold", hjust = 0.5, family = base_family,
      margin = margin(b = 1)
    ),
    panel.grid = element_blank(),
    plot.background = element_blank(),
    plot.margin = margin(1.2, 1.5, 1.2, 1.5)
  ) +
  tag_theme

compute_roc_tables <- function() {
  if (!file.exists(roc_script)) {
    stop("ROC compute script missing: ", roc_script)
  }
  if (!dir.exists(data_dir)) {
    stop("Fig S1 data directory missing: ", data_dir)
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  status <- system2(
    "python3",
    c(roc_script, "--data-dir", data_dir, "--out-dir", out_dir),
    stdout = "",
    stderr = ""
  )
  if (status != 0L) {
    stop("ROC compute script failed with status ", status)
  }
  pts_path <- file.path(out_dir, "fig_s1_rrna_roc_points.tsv")
  sum_path <- file.path(out_dir, "fig_s1_rrna_roc_summary.tsv")
  if (!file.exists(pts_path) || !file.exists(sum_path)) {
    stop("ROC tables were not written to ", out_dir)
  }
  roc_pts <<- read_tsv(
    pts_path,
    col_types = cols(
      cell = col_character(),
      rrna = col_character(),
      fpr = col_double(),
      tpr = col_double()
    ),
    show_col_types = FALSE
  )
  roc_sum <<- read_tsv(
    sum_path,
    col_types = cols(cell = col_character(), rrna = col_character(), .default = col_guess()),
    show_col_types = FALSE
  )
}

roc_plot <- function(which_cell, which_rrna, show_y = TRUE, tag = NULL) {
  pts <- roc_pts %>%
    filter(.data$cell == .env$which_cell, .data$rrna == .env$which_rrna)
  anno <- roc_sum %>%
    filter(.data$cell == .env$which_cell, .data$rrna == .env$which_rrna)
  if (nrow(pts) == 0L || nrow(anno) == 0L) {
    stop("No ROC rows for ", which_cell, " ", which_rrna)
  }
  ggplot(pts, aes(x = fpr, y = tpr)) +
    geom_abline(slope = 1, intercept = 0, colour = "#B0B0B0", linewidth = 0.3) +
    geom_line(colour = plus_col, linewidth = 0.55) +
    annotate(
      "text", x = 0.98, y = 0.08,
      label = sprintf("AUC = %.3f\nN = %s", anno$auc[[1]], comma(anno$n_sites[[1]])),
      hjust = 1, vjust = 0, size = 2.05, family = base_family, colour = "#222222"
    ) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "on") +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(
      x = "False positive rate",
      y = if (show_y) "True positive rate" else NULL,
      subtitle = paste(which_cell, which_rrna),
      tag = tag
    ) +
    theme_line
}

build_figS1a <- function() roc_plot("Huh7", "18S", show_y = TRUE, tag = "a")
build_figS1b <- function() roc_plot("Huh7", "28S", show_y = FALSE, tag = "b")
build_figS1c <- function() roc_plot("Vero", "18S", show_y = FALSE, tag = "c")
build_figS1d <- function() roc_plot("Vero", "28S", show_y = FALSE, tag = "d")

compute_roc_tables()
