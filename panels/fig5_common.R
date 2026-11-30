# Figure 5 panel helpers. Reads packaged tables under data/Fig5.

source(file.path(dirname(sys.frames()[[1]]$ofile), "package_paths.R"), local = TRUE)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(grid)
  library(magick)
  library(extrafont)
})

try(extrafont::loadfonts(device = "pdf", quiet = TRUE), silent = TRUE)
base_family <- if ("Arial" %in% tryCatch(extrafont::fonts(), error = function(e) character())) {
  "Arial"
} else {
  "sans"
}

col_ss <- "#6B9AC4"
col_ds <- "#7CB87A"
black <- "#222222"
grey <- "#666666"
txt_pt <- 6.5
lab_pt <- 7.5
class_levels <- c("Other", "lowSS only", "Covariation")
class_cols <- c(Other = "#9AA0A6", `lowSS only` = "#C9A8D8", Covariation = "#3AA3D1")
class_labs <- c(Other = "Other", `lowSS only` = "lowSS", Covariation = "Covar.")

theme_fig <- function(base = txt_pt) {
  theme_classic(base_size = base, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = black),
      axis.ticks = element_line(linewidth = 0.35, colour = black),
      axis.ticks.length = unit(-0.7, "mm"),
      axis.title = element_text(size = lab_pt, colour = black),
      axis.text = element_text(size = txt_pt, colour = black),
      legend.title = element_text(size = txt_pt, colour = black),
      legend.text = element_text(size = txt_pt - 0.4, colour = black),
      legend.background = element_blank(),
      legend.key = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_blank(),
      plot.margin = margin(2, 2, 2, 2)
    )
}

.fig5_data_dir <- function() {
  .ebov_data_dir("Fig5")
}

.load_fig5_tables <- function() {
  tab <- .fig5_data_dir()
  ds_path <- file.path(tab, "boxplot_dS.tsv")
  if (!file.exists(ds_path)) {
    stop("Missing Fig 5 table: ", ds_path)
  }
  ds_box <<- read_tsv(ds_path, show_col_types = FALSE) %>%
    mutate(ssds = factor(.data$ssds, levels = c("ss", "ds")))
  dn_box <<- read_tsv(file.path(tab, "boxplot_dN.tsv"), show_col_types = FALSE) %>%
    mutate(ssds = factor(.data$ssds, levels = c("ss", "ds")))
  class_long <<- read_tsv(file.path(tab, "plus_region_class_long.tsv"), show_col_types = FALSE) %>%
    mutate(class = factor(.data$class, levels = class_levels))
  cls_sum <- read_tsv(file.path(tab, "plus_region_class_summary.tsv"), show_col_types = FALSE)
  SHAPE_MED <<- as.numeric(cls_sum$genome_shape_median[[1]])
  GINI_MED <<- as.numeric(cls_sum$genome_gini_median[[1]])
  invisible(tab)
}

star_of <- function(p) {
  if (!is.finite(p)) {
    return("ns")
  }
  if (p < 0.001) {
    return("***")
  }
  if (p < 0.01) {
    return("**")
  }
  if (p < 0.05) {
    return("*")
  }
  "ns"
}

pw_stars <- function(df, ycol) {
  tab <- .fig5_data_dir()
  mr <- read_tsv(file.path(tab, "matched_random.tsv"), show_col_types = FALSE)
  pcol <- if (ycol == "shape") "p_shape_emp" else "p_gini_emp"
  star_for <- function(key) {
    hit <- mr[mr$set %in% key, , drop = FALSE]
    if (nrow(hit) == 0L || !(pcol %in% names(hit))) {
      return("ns")
    }
    star_of(as.numeric(hit[[pcol]][[1]]))
  }
  data.frame(
    x1 = c(1L, 1L),
    x2 = c(2L, 3L),
    yfrac = c(0.85, 0.96),
    lab = c(star_for(c("lowSS", "lowSS only")), star_for(c("covariation", "cov", "Covariation"))),
    stringsAsFactors = FALSE
  )
}

sig_box <- function(df, ycol, ylab, pval, ylim) {
  ybar <- ylim[2] * 0.92
  ggplot(df, aes(x = ssds, y = .data[[ycol]], fill = ssds)) +
    geom_boxplot(width = 0.62, outlier.shape = NA, colour = black, linewidth = 0.35) +
    annotate("segment", x = 1, xend = 2, y = ybar, yend = ybar, linewidth = 0.35, colour = black) +
    annotate(
      "text", x = 1.5, y = ybar, label = star_of(pval),
      vjust = -0.28, size = 2.4, family = base_family
    ) +
    scale_fill_manual(values = c(ss = col_ss, ds = col_ds), guide = "none") +
    scale_x_discrete(labels = c(ss = "Unpaired", ds = "Paired")) +
    coord_cartesian(ylim = ylim, clip = "off") +
    labs(x = NULL, y = ylab) +
    theme_fig() +
    theme(
      axis.title.y = element_text(size = lab_pt, lineheight = 0.88),
      plot.margin = margin(8, 4, 1, 12)
    )
}

class_box <- function(df, ycol, ylab, hline, ylim, ybreaks) {
  pw <- pw_stars(df, ycol)
  pw <- pw[pw$lab != "ns", , drop = FALSE]
  yspan <- ylim[2] - ylim[1]
  pw$y <- ylim[1] + pw$yfrac * yspan
  ggplot(df, aes(x = class, y = .data[[ycol]], fill = class)) +
    geom_boxplot(outlier.shape = NA, width = 0.62, linewidth = 0.32, colour = black) +
    geom_hline(yintercept = hline, linetype = "dashed", linewidth = 0.28, colour = "grey40") +
    geom_segment(
      data = pw, aes(x = x1, xend = x2, y = y, yend = y),
      linewidth = 0.32, colour = black, inherit.aes = FALSE
    ) +
    geom_text(
      data = pw, aes(x = (x1 + x2) / 2, y = y, label = lab),
      vjust = -0.28, size = 2.0, family = base_family, colour = black, inherit.aes = FALSE
    ) +
    scale_fill_manual(values = class_cols, guide = "none") +
    scale_x_discrete(labels = class_labs) +
    scale_y_continuous(breaks = ybreaks) +
    coord_cartesian(ylim = ylim, clip = "off") +
    labs(x = NULL, y = ylab) +
    theme_fig() +
    theme(
      axis.text.x = element_text(size = txt_pt, angle = 28, hjust = 1),
      plot.margin = margin(8, 4, 1, 10)
    )
}

read_stem <- function(path) {
  img <- magick::image_read(path)
  img <- tryCatch(magick::image_trim(img, fuzz = 8), error = function(e) img)
  img <- magick::image_background(img, "white", flatten = TRUE)
  as.raster(img)
}

stem_panel <- function(raster, title, subtitle) {
  ggdraw() +
    draw_label(title, x = 0.50, y = 0.975, hjust = 0.5, vjust = 1, size = lab_pt, fontfamily = base_family, colour = black) +
    draw_label(subtitle, x = 0.50, y = 0.895, hjust = 0.5, vjust = 1, size = txt_pt, fontfamily = base_family, colour = grey) +
    draw_image(raster, x = 0.01, y = 0.02, width = 0.98, height = 0.84)
}

ss_legend <- function() {
  cov <- data.frame(
    y = c(0.88, 0.815, 0.75),
    fill = c("#3AA3D1", "#E8B82E", "#2F9A4C"),
    lab = c("Weak", "Medium", "Strong")
  )
  react <- data.frame(
    y = c(0.60, 0.545, 0.49, 0.435, 0.38),
    fill = c("#B61D22", "#ED9616", "#194399", "#040000", "#828282"),
    lab = c(">= 0.70", ">= 0.50", ">= 0.30", "< 0.30", "NA")
  )
  pair <- data.frame(
    y = c(0.23, 0.175, 0.12, 0.065),
    col = c("#2306f7", "#7167f9", "#b7b2f7", "#e4e3fc"),
    lwd = c(0.60, 0.28, 0.18, 0.12),
    lab = c(">= 0.95", ">= 0.80", ">= 0.60", "< 0.60")
  )
  ggplot() +
    annotate("text", x = 0.02, y = 0.98, label = "Covariation", hjust = 0, vjust = 1, size = 2.05, family = base_family, fontface = "bold", colour = black) +
    annotate("text", x = 0.02, y = 0.68, label = "SHAPE", hjust = 0, vjust = 1, size = 2.05, family = base_family, fontface = "bold", colour = black) +
    annotate("text", x = 0.02, y = 0.30, label = "Pairing P", hjust = 0, vjust = 1, size = 2.05, family = base_family, fontface = "bold", colour = black) +
    geom_rect(data = cov, aes(xmin = 0.04, xmax = 0.34, ymin = y - 0.014, ymax = y + 0.014, fill = I(fill)), colour = NA) +
    geom_text(data = cov, aes(x = 0.40, y = y, label = lab), hjust = 0, size = 1.85, family = base_family, colour = black) +
    geom_point(data = react, aes(x = 0.19, y = y, colour = I(fill)), size = 1.7) +
    geom_text(data = react, aes(x = 0.40, y = y, label = lab), hjust = 0, size = 1.85, family = base_family, colour = black) +
    geom_segment(data = pair, aes(x = 0.04, xend = 0.34, y = y, yend = y, colour = I(col)), linewidth = pair$lwd * 1.15, lineend = "butt") +
    geom_text(data = pair, aes(x = 0.40, y = y, label = lab), hjust = 0, size = 1.85, family = base_family, colour = black) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void(base_family = base_family) +
    theme(plot.margin = margin(1, 1, 1, 1), plot.background = element_rect(fill = "white", colour = NA))
}

source_fig5_main <- function() {
  .load_fig5_tables()
}

build_fig5a <- function() {
  source_fig5_main()
  p_ds <- wilcox.test(dS ~ ssds, data = ds_box, exact = FALSE)$p.value
  sig_box(ds_box, "dS", "Synonymous substitution\nrate (dS)", p_ds, c(0.65, 3.45))
}

build_fig5b <- function() {
  source_fig5_main()
  p_dn <- wilcox.test(dN ~ ssds, data = dn_box, exact = FALSE)$p.value
  sig_box(dn_box, "dN", "Nonsynonymous substitution\nrate (dN)", p_dn, c(0.27, 1.05))
}

build_fig5c <- function() {
  source_fig5_main()
  class_box(
    class_long %>% filter(is.finite(.data$shape)),
    "shape", "SHAPE reactivity", SHAPE_MED, c(0, 1.62), c(0, 0.3, 0.6, 1.0)
  )
}

build_fig5d <- function() {
  source_fig5_main()
  class_box(
    class_long %>% filter(is.finite(.data$gini)),
    "gini", "Gini coefficient", GINI_MED, c(0.20, 1.06), c(0.3, 0.4, 0.5, 0.6)
  )
}

build_fig5e <- function() {
  source_fig5_main()
  stem_dir <- file.path(.fig5_data_dir(), "stems")
  pngs <- list.files(stem_dir, pattern = "^cropped_.*\\.(png|svg)$", full.names = TRUE)
  if (length(pngs) < 1L) {
    stop("Missing Fig 5 stem image under ", stem_dir)
  }
  stem <- pngs[[1]]
  title <- "Structure"
  subtitle <- ""
  lab_path <- file.path(stem_dir, "labels.tsv")
  if (file.exists(lab_path)) {
    lab <- read_tsv(lab_path, show_col_types = FALSE)
    if (nrow(lab) >= 1L) {
      if ("title" %in% names(lab)) title <- as.character(lab$title[[1]])
      if ("subtitle" %in% names(lab)) subtitle <- as.character(lab$subtitle[[1]])
    }
  }
  lp <- read_stem(stem)
  inner <- plot_grid(
    stem_panel(lp, title, subtitle),
    ss_legend(),
    nrow = 1,
    rel_widths = c(1.60, 0.40),
    align = "h"
  )
  ggdraw() + draw_plot(inner, x = 0.028, y = 0, width = 0.972, height = 1)
}
