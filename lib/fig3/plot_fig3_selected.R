#!/usr/bin/env Rscript
# Four Vero in vivo examples. Search windows stay in the table;
# the drawn interval is the stem span, so lengths differ.
# VP40 (R029) and GP (R036) are not shown.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(grid)
  library(extrafont)
  library(scales)
  library(magick)
  library(xml2)
  library(ggsignif)
  library(rstatix)
  library(tidyr)
})
Sys.setenv(R_GSCMD = "/usr/bin/gs")
extrafont::loadfonts(device = "pdf", quiet = TRUE)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Cannot resolve script path from --file")
}
cell_root <- .ebov_cell_root()
figs_dir <- file.path(cell_root, "figs", "selected")
varna_dir <- file.path(figs_dir, "varna")
tabs_dir <- file.path(cell_root, "tables")
dir.create(figs_dir, recursive = TRUE, showWarnings = FALSE)

COL_PLUS <- "#2F6DB3"
COL_MINUS <- "#C23B32"
COL_CONS <- "#2E7D32"
WIN_LEVELS <- as.character(2L * seq(10L, 150L, 10L) + 1L)
G_WIN_BREAKS <- c("21", "101", "201", "301")
REGION_ORDER <- c("R016", "R053", "R057", "R074")
# Panel order follows selected_windows.tsv (lead block, then remaining regions).
LEAD_ID <- "R016"
BOT_ORDER <- c("R053", "R057", "R074")
REGION_LETTERS <- c(R016 = "d", R053 = "j", R057 = "k", R074 = "l")
BOT_MIN_MM <- c(R053 = 0, R057 = 0, R074 = 0)
FIG_W_MM <- 183
HEADER_H_MM <- 42 * 0.9
# Panel b keeps the absolute height set when the header was 42 mm.
B_H_FRAC <- (42 * 0.70) / HEADER_H_MM
# i–l share one row. Heatmap width scales with span; structure height
# is solved so that row still fits beside those heatmaps.
TRACK_H <- c(feat = 3.2, mods = 2.2, heat = 16, arc = 12)
TITLE_H <- 0.8
UNIT_GAP <- 3.6
# NC_002549.1, same intervals as Fig. 2 module regions.
# Paint order: CDS, then 3' UTR, then 5' UTR (5' overwrites overlap).
GENE_REGIONS <- tibble::tibble(
  gene = c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L"),
  tss = c(56L, 3032L, 4390L, 5900L, 8288L, 9885L, 11501L),
  cds_start = c(470L, 3129L, 4479L, 6039L, 8509L, 10345L, 11581L),
  cds_end = c(2689L, 4151L, 5459L, 8068L, 9375L, 11100L, 18219L),
  tts = c(3026L, 4407L, 5894L, 8305L, 9740L, 11518L, 18282L)
)
PART_FILL <- c("5' UTR" = "#E8A317", "CDS" = "#3D5560", "3' UTR" = "#3E7CA8", "IG" = "#E4E4E4")
PART_INK <- c("5' UTR" = "#1A1A1A", "CDS" = "#FFFFFF", "3' UTR" = "#FFFFFF", "IG" = "#1A1A1A")

paint_part <- function(lab, lo, start, end, name) {
  a <- max(as.integer(start), lo)
  b <- min(as.integer(end), lo + length(lab) - 1L)
  if (a <= b) {
    lab[(a - lo + 1L):(b - lo + 1L)] <- name
  }
  lab
}

feature_segments <- function(lo, hi) {
  lab <- rep("IG", hi - lo + 1L)
  for (i in seq_len(nrow(GENE_REGIONS))) {
    lab <- paint_part(lab, lo, GENE_REGIONS$cds_start[i], GENE_REGIONS$cds_end[i], "CDS")
  }
  for (i in seq_len(nrow(GENE_REGIONS))) {
    lab <- paint_part(lab, lo, GENE_REGIONS$cds_end[i] + 1L, GENE_REGIONS$tts[i], "3' UTR")
  }
  for (i in seq_len(nrow(GENE_REGIONS))) {
    lab <- paint_part(lab, lo, GENE_REGIONS$tss[i], GENE_REGIONS$cds_start[i] - 1L, "5' UTR")
  }
  runs <- rle(lab)
  end <- lo - 1L + cumsum(runs$lengths)
  start <- end - runs$lengths + 1L
  tibble::tibble(start = start, end = end, part = runs$values, n = runs$lengths) %>%
    mutate(
      label = dplyr::case_when(
        .data$part == "IG" ~ "",
        .data$n >= 80 ~ .data$part,
        .data$n >= 28 & .data$part == "CDS" ~ "CDS",
        .data$n >= 28 & .data$part == "5' UTR" ~ "5'",
        .data$n >= 28 & .data$part == "3' UTR" ~ "3'",
        TRUE ~ ""
      ),
      ink = unname(PART_INK[.data$part])
    )
}

theme_qc <- function(base_size = 6.5) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks.length = unit(1.0, "mm"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.6, colour = "black"),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.margin = margin(1.5, 3, 1, 2)
    )
}

save_pub <- function(plot, filename, width_mm = 183, height_mm = 300, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  stem <- file.path(figs_dir, filename)
  svglite::svglite(paste0(stem, ".svg"), width = w, height = h)
  print(plot)
  dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = dpi, background = "white")
  print(plot)
  dev.off()
  ragg::agg_tiff(paste0(stem, ".tiff"), width = w, height = h, units = "in", res = dpi, compression = "lzw")
  print(plot)
  dev.off()
  pdf_path <- paste0(stem, ".pdf")
  grDevices::pdf(pdf_path, width = w, height = h, family = "Arial", useDingbats = FALSE, title = filename)
  print(plot)
  dev.off()
  tmp_pdf <- paste0(pdf_path, ".embed.tmp")
  extrafont::embed_fonts(pdf_path, outfile = tmp_pdf)
  ok <- file.copy(tmp_pdf, pdf_path, overwrite = TRUE)
  unlink(tmp_pdf)
  if (!isTRUE(ok)) {
    stop("Failed to write embedded Arial PDF: ", pdf_path)
  }
}

blank_x <- theme(
  axis.text.x = element_blank(),
  axis.ticks.x = element_blank(),
  axis.line.x = element_blank()
)

pretty_breaks <- function(start, end) {
  span <- end - start
  step <- if (span <= 280) {
    50
  } else if (span <= 400) {
    100
  } else {
    150
  }
  br <- unique(c(start, seq(ceiling(start / step) * step, floor(end / step) * step, by = step), end))
  br[br >= start & br <= end]
}

wrap_tag <- function(p, tag, plot_w = 0.70, plot_x = NULL) {
  if (is.null(plot_x)) {
    plot_x <- (1 - plot_w) / 2
  }
  ggdraw() +
    theme(plot.background = element_rect(fill = "white", colour = NA)) +
    draw_plot(p, x = plot_x, y = 0, width = plot_w, height = 1) +
    draw_label(tag, x = 0.002, y = 0.995, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial")
}

parse_svg_rgb <- function(s) {
  if (is.na(s) || !nzchar(s) || s == "none") {
    return(NA_character_)
  }
  hit <- regmatches(s, regexec("rgb\\(([0-9.]+)%,\\s*([0-9.]+)%,\\s*([0-9.]+)%\\)", s))[[1]]
  if (length(hit) == 4) {
    return(rgb(as.numeric(hit[2]) / 100, as.numeric(hit[3]) / 100, as.numeric(hit[4]) / 100))
  }
  s
}

parse_svg_style <- function(style) {
  out <- list()
  if (is.na(style) || !nzchar(style)) {
    return(out)
  }
  parts <- strsplit(style, ";", fixed = TRUE)[[1]]
  for (part in parts) {
    kv <- strsplit(part, ":", fixed = TRUE)[[1]]
    if (length(kv) == 2) {
      out[[trimws(kv[1])]] <- trimws(kv[2])
    }
  }
  out
}

parse_path_pts <- function(d) {
  d <- gsub("[MmLlZz,]", " ", d)
  v <- as.numeric(strsplit(trimws(d), "\\s+")[[1]])
  v <- v[is.finite(v)]
  if (length(v) < 6 || length(v) %% 2L != 0L) {
    return(NULL)
  }
  matrix(v, ncol = 2, byrow = TRUE)
}

.varna_cache <- new.env(parent = emptyenv())

varna_prepare <- function(path) {
  key <- normalizePath(path, mustWork = TRUE)
  if (!is.null(.varna_cache[[key]])) {
    return(.varna_cache[[key]])
  }
  doc <- xml2::read_xml(key)
  nodes <- xml2::xml_children(doc)
  tags <- xml2::xml_name(nodes)
  xa <- function(node, attr) as.numeric(xml2::xml_attr(node, attr))
  lines <- nodes[tags == "line"]
  circles <- nodes[tags == "circle"]
  texts <- nodes[tags == "text"]
  paths <- nodes[tags == "path"]
  path_pts <- lapply(paths, function(node) parse_path_pts(xml2::xml_attr(node, "d")))
  path_x <- unlist(lapply(path_pts, function(m) if (is.null(m)) numeric() else m[, 1]))
  path_y <- unlist(lapply(path_pts, function(m) if (is.null(m)) numeric() else m[, 2]))
  xs <- c(xa(lines, "x1"), xa(lines, "x2"), xa(circles, "cx"), xa(texts, "x"), path_x)
  ys <- c(xa(lines, "y1"), xa(lines, "y2"), xa(circles, "cy"), xa(texts, "y"), path_y)
  pad <- 8
  xmin <- min(xs) - pad
  xmax <- max(xs) + pad
  ymin <- min(ys) - pad
  ymax <- max(ys) + pad
  sw <- xmax - xmin
  sh <- ymax - ymin
  nx <- function(x) (x - xmin) / sw
  ny <- function(y) (ymax - y) / sh
  fill_x <- numeric()
  fill_y <- numeric()
  fill_id <- integer()
  fill_col <- character()
  pid <- 0L
  for (i in seq_along(paths)) {
    pts <- path_pts[[i]]
    if (is.null(pts)) {
      next
    }
    st <- parse_svg_style(xml2::xml_attr(paths[[i]], "style"))
    fill <- xml2::xml_attr(paths[[i]], "fill")
    if (is.na(fill) || !nzchar(fill)) {
      fill <- if (is.null(st$fill)) "none" else st$fill
    }
    if (is.na(fill) || fill == "none") {
      next
    }
    pid <- pid + 1L
    fill_x <- c(fill_x, nx(pts[, 1]))
    fill_y <- c(fill_y, ny(pts[, 2]))
    fill_id <- c(fill_id, rep(pid, nrow(pts)))
    fill_col <- c(fill_col, parse_svg_rgb(fill))
  }
  fill_grob <- if (pid == 0L) {
    nullGrob()
  } else {
    pathGrob(
      x = fill_x, y = fill_y, id = fill_id,
      rule = "winding",
      gp = gpar(fill = fill_col[1], col = NA)
    )
  }
  line_grob <- grob(
    x0 = nx(xa(lines, "x1")),
    y0 = ny(xa(lines, "y1")),
    x1 = nx(xa(lines, "x2")),
    y1 = ny(xa(lines, "y2")),
    col = vapply(xml2::xml_attr(lines, "stroke"), parse_svg_rgb, character(1)),
    sw = xa(lines, "stroke-width"),
    svg_w = sw,
    cl = "varna_lines"
  )
  circ_grob <- grob(
    x = nx(xa(circles, "cx")),
    y = ny(xa(circles, "cy")),
    r = xa(circles, "r"),
    fill = vapply(xml2::xml_attr(circles, "fill"), parse_svg_rgb, character(1)),
    svg_w = sw,
    cl = "varna_circles"
  )
  text_grob <- grob(
    x = nx(xa(texts, "x")),
    y = ny(xa(texts, "y")),
    label = xml2::xml_text(texts),
    size = xa(texts, "font-size"),
    col = vapply(xml2::xml_attr(texts, "fill"), parse_svg_rgb, character(1)),
    svg_w = sw,
    cl = "varna_text"
  )
  out <- list(
    grob = grobTree(fill_grob, line_grob, circ_grob, text_grob),
    aspect = sw / sh
  )
  .varna_cache[[key]] <- out
  out
}

drawDetails.varna_circles <- function(x, recording = TRUE) {
  vp_w <- convertWidth(unit(1, "npc"), "pt", valueOnly = TRUE)
  grid.circle(
    x$x, x$y,
    r = unit(x$r * vp_w / x$svg_w, "pt"),
    default.units = "npc",
    gp = gpar(fill = x$fill, col = NA)
  )
}

drawDetails.varna_lines <- function(x, recording = TRUE) {
  vp_w <- convertWidth(unit(1, "npc"), "pt", valueOnly = TRUE)
  scale <- vp_w / x$svg_w
  grid.segments(
    x$x0, x$y0, x$x1, x$y1,
    default.units = "npc",
    gp = gpar(col = x$col, lwd = x$sw * scale / 0.75, lineend = "butt")
  )
}

drawDetails.varna_text <- function(x, recording = TRUE) {
  if (length(x$x) == 0L) {
    return(invisible(NULL))
  }
  vp_w <- convertWidth(unit(1, "npc"), "pt", valueOnly = TRUE)
  vp_h <- convertHeight(unit(1, "npc"), "pt", valueOnly = TRUE)
  scale <- vp_w / x$svg_w
  fs <- x$size * scale
  y <- x$y
  for (s in unique(round(fs, 5))) {
    keep <- abs(fs - s) < 1e-4
    pushViewport(viewport(gp = gpar(fontsize = s, fontfamily = "Arial")))
    asc <- convertHeight(stringAscent("H"), "pt", valueOnly = TRUE)
    desc <- convertHeight(stringDescent("H"), "pt", valueOnly = TRUE)
    popViewport()
    y[keep] <- x$y[keep] + ((asc - desc) / 2) / vp_h
  }
  grid.text(
    x$label, x$x, y,
    default.units = "npc",
    just = "centre",
    gp = gpar(fontsize = fs, col = x$col, fontfamily = "Arial")
  )
}

place_ss <- function(path, box_x, box_y, box_w, box_h) {
  img_ar <- varna_prepare(path)$aspect
  dw <- box_w
  dh <- dw * PANEL_ASPECT / img_ar
  if (dh > box_h) {
    dh <- box_h
    dw <- dh * img_ar / PANEL_ASPECT
  }
  list(
    x = box_x + (box_w - dw) / 2,
    y = box_y + (box_h - dh) / 2,
    w = dw,
    h = dh
  )
}

scan_path <- file.path(tabs_dir, "vero_vivo_stem_colinear_scan.tsv")
mod_path <- file.path(tabs_dir, "vero_vivo_genome_conserved_modules.tsv")
helix_path <- file.path(tabs_dir, "selected_helices.tsv")
arc_path <- file.path(tabs_dir, "selected_arcs.tsv")
win_path <- file.path(tabs_dir, "selected_windows.tsv")
for (p in c(scan_path, mod_path, helix_path, arc_path, win_path)) {
  if (!file.exists(p)) {
    stop("Missing selected-window input: ", p)
  }
}

scan_long <- read_tsv(scan_path, show_col_types = FALSE) %>%
  tidyr::pivot_longer(
    cols = -"pos",
    names_to = "flank",
    values_to = "score"
  ) %>%
  mutate(
    flank = as.integer(sub("^flank_", "", .data$flank)),
    win = factor(as.character(2L * .data$flank + 1L), levels = WIN_LEVELS)
  )
mods <- read_tsv(mod_path, show_col_types = FALSE) %>%
  mutate(mid = as.numeric(.data$mid))
helices <- read_tsv(helix_path, show_col_types = FALSE) %>%
  mutate(
    status = factor(
      .data$status,
      levels = c("conserved_local", "weak_local", "local_unmatched", "long_matched", "long_unmatched")
    ),
    module = suppressWarnings(as.integer(.data$module)),
    module_rep = suppressWarnings(as.integer(.data$module_rep))
  )
arcs <- read_tsv(arc_path, show_col_types = FALSE) %>%
  mutate(
    status = factor(
      .data$status,
      levels = c("conserved_local", "weak_local", "local_unmatched", "long_matched", "long_unmatched")
    ),
    lw = dplyr::recode(
      as.character(.data$status),
      conserved_local = 0.275,
      weak_local = 0.28,
      local_unmatched = 0.22,
      long_matched = 0.12,
      long_unmatched = 0.12,
      .default = 0.20
    )
  )
wins <- read_tsv(win_path, show_col_types = FALSE) %>%
  mutate(
    start = as.integer(.data$start),
    end = as.integer(.data$end)
  ) %>%
  filter(.data$region %in% REGION_ORDER)
col_status <- c(
  conserved_local = COL_CONS,
  weak_local = "#9AA0A6",
  local_unmatched = "#7A9CC6"
)

make_region_block <- function(region, panel_letters, show_y = TRUE) {
  win <- dplyr::filter(wins, .data$region == !!region)
  if (nrow(win) != 1L) {
    stop("Expected one window for ", region)
  }
  gene <- win$gene[[1]]
  lo <- as.integer(win$start[[1]])
  hi <- as.integer(win$end[[1]])
  letters <- panel_letters
  x_breaks <- pretty_breaks(lo, hi)
  feats <- feature_segments(lo, hi)
  gene_mods <- dplyr::filter(mods, .data$left <= hi, .data$right >= lo)
  gene_scan <- dplyr::filter(scan_long, .data$pos >= lo, .data$pos <= hi)
  gene_helices <- dplyr::filter(
    helices,
    .data$region == !!region,
    .data$left >= lo,
    .data$right <= hi
  )
  gene_arcs <- dplyr::filter(
    arcs,
    .data$region == !!region,
    .data$helix_id %in% gene_helices$helix_id,
    !.data$status %in% c("long_matched", "long_unmatched")
  )
  ss_plus <- file.path(varna_dir, sprintf("%s_%s_%d-%d_plus.svg", region, gene, lo, hi))
  ss_minus <- file.path(varna_dir, sprintf("%s_%s_%d-%d_minus.svg", region, gene, lo, hi))
  if (!file.exists(ss_plus) || !file.exists(ss_minus)) {
    stop("Missing VARNA for ", region, ": ", ss_plus)
  }

  fig_feat <- ggplot(feats) +
    geom_rect(
      aes(xmin = .data$start - 0.5, xmax = .data$end + 0.5, ymin = 0, ymax = 1, fill = .data$part),
      colour = NA
    ) +
    geom_text(
      aes(x = (.data$start + .data$end) / 2, y = 0.5, label = .data$label, colour = .data$ink),
      size = 1.55,
      family = "Arial",
      fontface = "bold"
    ) +
    scale_fill_manual(values = PART_FILL, guide = "none") +
    scale_colour_identity() +
    scale_x_continuous(breaks = x_breaks, expand = c(0, 0)) +
    coord_cartesian(xlim = c(lo, hi), ylim = c(0, 1), expand = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_qc(base_size = 5.4) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      legend.position = "none",
      plot.margin = margin(0.2, 1.2, 0.0, 1.2, unit = "mm"),
      plot.title = element_blank()
    )
  fig_heat_mods <- ggplot(gene_mods) +
    geom_rect(
      aes(xmin = .data$left, xmax = .data$right, ymin = 0.22, ymax = 0.78),
      fill = COL_CONS,
      colour = NA
    ) +
    geom_vline(xintercept = gene_mods$mid, colour = COL_CONS, linewidth = 0.18, alpha = 0.85) +
    scale_x_continuous(breaks = x_breaks, expand = c(0, 0)) +
    coord_cartesian(xlim = c(lo, hi), ylim = c(0, 1), expand = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_qc(base_size = 5.4) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      legend.position = "none",
      plot.margin = margin(0.6, 1.2, 0.0, 1.2, unit = "mm"),
      plot.title = element_blank()
    ) +
    blank_x
  fig_heat <- ggplot(gene_scan, aes(x = .data$pos, y = .data$win, fill = .data$score)) +
    geom_raster() +
    geom_vline(xintercept = gene_mods$mid, colour = COL_CONS, linewidth = 0.18, alpha = 0.70) +
    scale_fill_gradient(
      low = "white",
      high = "#C23B32",
      na.value = "#D8D8D8",
      limits = c(0, 1),
      oob = scales::squish,
      guide = "none"
    ) +
    scale_x_continuous(breaks = x_breaks, expand = c(0, 0)) +
    scale_y_discrete(breaks = G_WIN_BREAKS, expand = c(0, 0)) +
    coord_cartesian(xlim = c(lo, hi), expand = FALSE) +
    labs(x = NULL, y = "nt") +
    theme_qc(base_size = 5.8) +
    theme(
      legend.position = "none",
      axis.text.y = element_text(size = 5.0),
      plot.margin = margin(0.0, 1.2, 0.2, 1.2, unit = "mm"),
      plot.title = element_blank()
    ) +
    blank_x
  if (!show_y) {
    drop_y <- theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.title.y = element_blank(),
      axis.line.y = element_blank()
    )
    fig_heat <- fig_heat + drop_y
    fig_heat_mods <- fig_heat_mods + drop_y
  }

  fig_h <- ggplot() +
    geom_vline(xintercept = gene_mods$mid, colour = COL_CONS, linewidth = 0.18, alpha = 0.70) +
    geom_path(
      data = gene_arcs,
      aes(x = .data$x, y = .data$y, group = .data$helix_id, colour = .data$status, linewidth = .data$lw),
      lineend = "round"
    ) +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.25) +
    annotate("text", x = lo + 2, y = 36, label = "positive-sense", hjust = 0, size = 1.2, family = "Arial", colour = COL_PLUS) +
    annotate("text", x = lo + 2, y = -36, label = "negative-sense", hjust = 0, size = 1.2, family = "Arial", colour = COL_MINUS) +
    scale_colour_manual(values = col_status, guide = "none") +
    scale_linewidth_identity() +
    scale_x_continuous(breaks = x_breaks, expand = c(0, 0)) +
    scale_y_continuous(breaks = c(-40, 0, 40), labels = c("301", "201", "21"), expand = c(0, 0)) +
    coord_cartesian(xlim = c(lo, hi), ylim = c(-48, 48), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_qc(base_size = 5.8) +
    theme(
      legend.position = "none",
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.line = element_blank(),
      axis.title.y = element_text(colour = NA, size = 5.8),
      axis.text.y = element_text(colour = NA, size = 5.0),
      plot.margin = margin(0.0, 1.2, 0.2, 1.2, unit = "mm"),
      plot.title = element_blank()
    )
  if (!show_y) {
    fig_h <- fig_h + theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.title.y = element_blank(),
      axis.line.y = element_blank()
    )
  }

  list(
    region = region,
    gene = gene,
    letter = letters,
    lo = lo,
    hi = hi,
    span = hi - lo + 1L,
    feat = fig_feat,
    mods = fig_heat_mods,
    heat = fig_heat,
    arc = fig_h,
    ss_plus = ss_plus,
    ss_minus = ss_minus
  )
}

fi_env <- new.env(parent = globalenv())
fi_env$cell_root <- cell_root
fi_env$tabs_dir <- file.path(cell_root, "tables")
fi_env$figs_dir <- file.path(cell_root, "figs")
fi_env$wrap_tag <- wrap_tag
fi_env$gene_bar <- tibble::tibble(
  name = c("leader", "NP", "VP35", "VP40", "GP", "VP30", "intergenic", "VP24", "L", "trailer"),
  x0 = c(1, 56, 3032, 4390, 5900, 8288, 9741, 9885, 11501, 18283),
  x1 = c(55, 3031, 4389, 5899, 8287, 9740, 9884, 11500, 18282, 18959),
  fill = c("#92B6CE", "#B7857C", "#6FA37F", "#DAD196", "#7B74A8", "#6B8EC4", "#7CB87A", "#5A7DB7", "#34478C", "#1793D3")
) %>%
  mutate(mid = (.data$x0 + .data$x1) / 2)
fi_env$ZOOM_ON_HEAT_ONLY <- TRUE
# Keep the 0.40 mm stroke. Half of it is ~35 nt on this heatmap, so the
# pad puts the inner edge just outside the interval instead of on top of it.
fi_env$ZOOM_BOX_LW <- 0.40
fi_env$ZOOM_BOX_PAD_NT <- 40
# Heatmap boxes mark every example: d–h on the first row, i–l on the second.
fi_env$ZOOM_BOXES <- dplyr::bind_rows(
  wins %>%
    dplyr::slice(match(REGION_ORDER, .data$region)) %>%
    transmute(xmin = .data$start, xmax = .data$end, label = ""),
  tibble::tibble(
    xmin = c(160L, 5900L, 8288L, 9885L, 11501L),
    xmax = c(240L, 5940L, 8400L, 9960L, 11580L),
    label = ""
  )
) %>%
  dplyr::arrange(.data$xmin)
source(.ebov_script("plot_fig3_modules.R"), local = fi_env)
fig_a <- wrap_tag(fi_env$fig_g_core, "a", plot_w = 0.96)
pie_df <- fi_env$pie_df
fig_bar <- ggplot(pie_df, aes(x = .data$region, y = .data$per_kb, fill = .data$region)) +
  geom_col(width = 0.72, colour = NA) +
  geom_text(
    aes(label = sprintf("%.1f", .data$per_kb)),
    vjust = -0.35,
    size = 2.0,
    family = "Arial",
    colour = "black"
  ) +
  scale_fill_manual(
    values = c("5' UTR" = "#2E7D32", CDS = "#B0B0B0", "3' UTR" = "#6B9AC4"),
    guide = "none"
  ) +
  scale_y_continuous(
    breaks = c(0, 5, 10),
    labels = c("0", "5", "10"),
    expand = expansion(mult = c(0, 0)),
    limits = c(0, max(pie_df$per_kb) * 1.28)
  ) +
  labs(x = NULL, y = "Same-locus structural\nelements per kb") +
  theme_qc(base_size = 5.6) +
  theme(
    axis.text.x = element_text(size = 4.4, angle = 40, hjust = 1, vjust = 1, family = "Arial"),
    axis.text.y = element_text(size = 4.6, family = "Arial"),
    axis.title.y = element_text(size = 4.6, family = "Arial", colour = "black", lineheight = 0.95),
    legend.position = "none",
    plot.margin = margin(1.0, 0.4, 0.2, 0.2, unit = "mm")
  )
fig_b_full <- wrap_tag(fig_bar, "b", plot_w = 0.92, plot_x = 0.06)
fig_b <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_plot(fig_b_full, x = 0, y = (1 - B_H_FRAC) / 2, width = 1, height = B_H_FRAC)

mod_sim_path <- file.path(tabs_dir, "fig3c_threedice_flank100.tsv")
if (!file.exists(mod_sim_path)) {
  stop("Missing module similarity table: ", mod_sim_path)
}
mod_wide <- read_tsv(mod_sim_path, show_col_types = FALSE)
if (nrow(mod_wide) < 2L) {
  stop("Figure 3c needs at least two windows in ", mod_sim_path)
}
mod_tt <- stats::t.test(
  mod_wide$dice_ic_mean_exclusive,
  mod_wide$dice_seq_mean_exclusive,
  paired = TRUE,
  alternative = "greater"
)
dice_star <- function(p) {
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
}
mod_star <- dice_star(mod_tt$p.value)
write_tsv(
  tibble::tibble(
    test = "paired_t_one_sided_greater",
    n = nrow(mod_wide),
    mean_icSHAPE = mean(mod_wide$dice_ic_mean_exclusive),
    mean_Sequence = mean(mod_wide$dice_seq_mean_exclusive),
    statistic = unname(mod_tt$statistic),
    df = unname(mod_tt$parameter),
    p = mod_tt$p.value,
    star = mod_star
  ),
  file.path(tabs_dir, "fig3c_threedice_flank100_ttest.tsv")
)
mod_long <- mod_wide %>%
  transmute(
    icSHAPE = .data$dice_ic_mean_exclusive,
    Sequence = .data$dice_seq_mean_exclusive
  ) %>%
  tidyr::pivot_longer(
    cols = c("icSHAPE", "Sequence"),
    names_to = "method",
    values_to = "score"
  ) %>%
  mutate(method = factor(.data$method, levels = c("icSHAPE", "Sequence")))
mod_cols <- c(icSHAPE = "#F2C4B0", Sequence = "#9AA0A6")
mod_y_top <- max(mod_long$score, na.rm = TRUE)
fig_c_core <- ggplot(mod_long, aes(x = .data$method, y = .data$score, fill = .data$method)) +
  geom_boxplot(outlier.shape = NA, width = 0.58, colour = "black", linewidth = 0.32, alpha = 0.88) +
  geom_jitter(aes(colour = .data$method), width = 0.12, height = 0, size = 0.35, alpha = 0.55, stroke = 0.1) +
  geom_signif(
    comparisons = list(c("icSHAPE", "Sequence")),
    annotations = mod_star,
    y_position = mod_y_top + 0.06,
    tip_length = 0.012,
    vjust = -0.05,
    textsize = 1.90,
    size = 0.28,
    family = "Arial",
    colour = "black"
  ) +
  scale_fill_manual(values = mod_cols, guide = "none") +
  scale_colour_manual(values = mod_cols, guide = "none") +
  scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(0, 1.22), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, 1.22), clip = "off") +
  labs(x = NULL, y = "Structure similarity") +
  theme_qc(base_size = 5.2) +
  theme(
    axis.text.x = element_text(size = 4.4, angle = 35, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 4.4),
    axis.title.y = element_text(size = 4.4),
    plot.margin = margin(1.6, 0.4, 0.4, 0.2, unit = "mm"),
    plot.title = element_blank()
  )
fig_c_full <- wrap_tag(fig_c_core, "c", plot_w = 0.86, plot_x = 0.12)
C_H_FRAC <- 0.75
fig_c <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_plot(fig_c_full, x = 0, y = (1 - C_H_FRAC) / 2, width = 1, height = C_H_FRAC)
# Panel b gains 15% of its width on each side.
b_width <- 0.105 * 1.30
b_side <- 0.105 * 0.15
fig_ab <- plot_grid(
  fig_a, fig_b, fig_c,
  nrow = 1,
  rel_widths = c(0.79 - b_side, b_width, 0.105 - b_side)
)

blocks <- lapply(REGION_ORDER, function(region) {
  make_region_block(region, unname(REGION_LETTERS[[region]]), show_y = FALSE)
})
names(blocks) <- REGION_ORDER

ss_aspect <- function(path) varna_prepare(path)$aspect

lock_track <- function(block, panel_mm) {
  plots <- list(block$feat, block$mods, block$heat, block$arc)
  aligned <- cowplot::align_plots(plotlist = plots, align = "v", axis = "l")
  heights <- unname(TRACK_H)
  for (i in seq_along(aligned)) {
    g <- aligned[[i]]
    panel_col <- g$layout$l[g$layout$name == "panel"]
    panel_row <- g$layout$t[g$layout$name == "panel"]
    g$widths[panel_col] <- unit(panel_mm, "mm")
    g$heights[panel_row] <- unit(heights[[i]], "mm")
    aligned[[i]] <- g
  }
  width_mm <- max(vapply(aligned, function(g) {
    sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE))
  }, numeric(1)))
  height_mm <- sum(vapply(aligned, function(g) {
    sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
  }, numeric(1)))
  list(grobs = aligned, width_mm = width_mm, height_mm = height_mm)
}

grob_h <- function(g) sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
bot_blocks <- blocks[BOT_ORDER]
grDevices::pdf(NULL, width = 8, height = 6)
probe <- lapply(bot_blocks, lock_track, panel_mm = 20)
heat_chrome <- grob_h(probe[[1]]$grobs[[3]]) - TRACK_H[["heat"]]
arc_chrome <- grob_h(probe[[1]]$grobs[[4]]) - TRACK_H[["arc"]]
gutter_sum <- sum(vapply(probe, function(p) p$width_mm - 20, numeric(1)))
dev.off()

max_aspect <- vapply(bot_blocks, function(block) {
  max(ss_aspect(block$ss_plus), ss_aspect(block$ss_minus))
}, numeric(1))
span_sum <- sum(vapply(bot_blocks, function(block) block$span, numeric(1)))
gap_sum <- UNIT_GAP * (length(bot_blocks) - 1L)
budget <- 176 - gutter_sum - gap_sum
# Keep a readable nt scale, then give the rest of the row to structure height.
target_mm <- 0.085
STRUCT_H <- (budget - target_mm * span_sum) / sum(max_aspect)
if (!is.finite(STRUCT_H) || STRUCT_H < 6) {
  STRUCT_H <- 6
  target_mm <- (budget - STRUCT_H * sum(max_aspect)) / span_sum
}
# Cap structure height only. Do not pour the leftover row width back
# into mm/nt; that stretched j–l while the gaps were already right.
if (STRUCT_H > 7.2) {
  STRUCT_H <- 7.2
}
if (!is.finite(target_mm) || target_mm <= 0.04) {
  stop("Zoom row does not fit at a usable mm/nt")
}
mm_per_nt <- target_mm
TRACK_H["heat"] <- max(5, STRUCT_H - heat_chrome)
TRACK_H["arc"] <- max(5, STRUCT_H - arc_chrome)

grDevices::pdf(NULL, width = 8, height = 6)
bot_tracks <- lapply(BOT_ORDER, function(id) {
  block <- bot_blocks[[id]]
  panel_mm <- max(block$span * mm_per_nt, unname(BOT_MIN_MM[[id]]))
  lock_track(block, panel_mm = panel_mm)
})
names(bot_tracks) <- BOT_ORDER
bot_aspect <- max_aspect
bot_struct <- STRUCT_H
bot_h <- TITLE_H + bot_tracks[[1]]$height_mm
bot_title <- TITLE_H
bot_mm <- mm_per_nt
dev.off()
bot_gap <- UNIT_GAP
lead_block <- blocks[[LEAD_ID]]
lock_track_wide <- lock_track
ss_aspect_wide <- ss_aspect
figs_keep <- figs_dir
S2_EMBED <- TRUE
S2_HIDE_Y <- TRUE
S2_ROW_BUDGET <- 112
S2_MIN_PANEL_MM <- 0
S2_GENE_ROWS <- list(c("NP", "GP", "VP30", "VP24"))
S2_ROW_LETTERS <- c(NP = "e", GP = "f", VP30 = "g", VP24 = "h")
source(.ebov_script("plot_fig3_loci.R"))
figs_dir <- figs_keep
utr_h <- ZOOM_H_MM
utr_mm <- mm_per_nt
zoom_dir <- file.path(cell_root, "figs", "locus_zoom")
l_block <- make_gene_block(
  "L",
  letter = "i",
  show_y = FALSE,
  plus_path = file.path(zoom_dir, "l_11501-11580_plus.png"),
  minus_path = file.path(zoom_dir, "l_11501-11580_minus.png")
)
blocks[["L"]] <- l_block
tracks[["L"]] <- lock_track(l_block, panel_mm = l_block$span * utr_mm)
grDevices::pdf(NULL, width = 8, height = 6)
lead_track <- lock_track(lead_block, panel_mm = lead_block$span * 0.070)
dev.off()
lead_aspect <- max(ss_aspect_wide(lead_block$ss_plus), ss_aspect_wide(lead_block$ss_minus))
ROW_GAP_MM <- 3.2
top_h <- max(utr_h, TITLE_H + lead_track$height_mm)
bot_h <- max(bot_h, TITLE_H + tracks[["L"]]$height_mm)
FIG_H_MM <- HEADER_H_MM + ROW_GAP_MM + top_h + ROW_GAP_MM + bot_h
header_grob <- cowplot::as_grob(fig_ab)

draw_selected_page <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    x = unit(0, "mm"), y = unit(FIG_H_MM - HEADER_H_MM, "mm"),
    width = unit(FIG_W_MM, "mm"), height = unit(HEADER_H_MM, "mm"),
    just = c("left", "bottom")
  ))
  grid::grid.draw(header_grob)
  grid::popViewport()

  y_top <- FIG_H_MM - HEADER_H_MM - ROW_GAP_MM
  lead_struct <- lead_aspect * grob_h(lead_track$grobs[[3]])
  draw_wide_regions(
    c(LEAD_ID),
    stats::setNames(list(lead_block), LEAD_ID),
    stats::setNames(list(lead_track), LEAD_ID),
    stats::setNames(lead_aspect, LEAD_ID),
    y_top,
    x0 = 2.2,
    title_h = TITLE_H,
    gap = 2.2
  )
  lead_w <- lead_track$width_mm + lead_struct + 2.2
  draw_zoom_keys(
    GENE_ROWS[[1]],
    y_top,
    x_left = 2.2 + lead_w,
    max_right = FIG_W_MM - 1.2
  )

  y_top <- y_top - top_h - ROW_GAP_MM
  x_after_i <- draw_zoom_keys(
    "L",
    y_top,
    x_left = 3.2,
    max_right = FIG_W_MM - 1.2,
    gap = bot_gap
  )
  draw_wide_regions(
    BOT_ORDER,
    bot_blocks,
    bot_tracks,
    bot_aspect,
    y_top,
    x0 = x_after_i,
    title_h = bot_title,
    gap = bot_gap
  )
}

draw_wide_regions <- function(ids, block_map, track_map, aspect_map, y_top, x0, title_h, gap) {
  x <- x0
  y_title <- y_top - title_h
  for (region in ids) {
    block <- block_map[[region]]
    tr <- track_map[[region]]
    struct_w <- unname(aspect_map[[region]]) * grob_h(tr$grobs[[3]])
    y_cursor <- y_title
    for (g in tr$grobs) {
      gh <- grob_h(g)
      y_cursor <- y_cursor - gh
      grid::pushViewport(grid::viewport(
        x = unit(x, "mm"), y = unit(y_cursor, "mm"),
        width = unit(tr$width_mm, "mm"), height = unit(gh, "mm"),
        just = c("left", "bottom"),
        clip = "off"
      ))
      grid::grid.draw(g)
      grid::popViewport()
    }
    img_x <- x + tr$width_mm
    slot_h <- vapply(tr$grobs, grob_h, numeric(1))
    feat <- tr$grobs[[1]]
    panel_col <- feat$layout$l[feat$layout$name == "panel"]
    panel_row <- feat$layout$t[feat$layout$name == "panel"]
    bar_left <- if (panel_col > 1L) {
      sum(grid::convertWidth(feat$widths[seq_len(panel_col - 1L)], "mm", valueOnly = TRUE))
    } else {
      0
    }
    above_mm <- if (panel_row > 1L) {
      sum(grid::convertHeight(feat$heights[seq_len(panel_row - 1L)], "mm", valueOnly = TRUE))
    } else {
      0
    }
    bar_h <- grid::convertHeight(feat$heights[panel_row], "mm", valueOnly = TRUE)
    grid::grid.text(
      block$letter,
      x = unit(x + bar_left - 0.5, "mm"),
      y = unit(y_title - above_mm - bar_h / 2, "mm"),
      just = c("right", "centre"),
      gp = gpar(fontsize = 7, fontface = "bold", fontfamily = "Arial")
    )
    header_h <- sum(slot_h[1:2])
    grid::pushViewport(grid::viewport(
      x = unit(img_x, "mm"),
      y = unit(y_title - header_h, "mm"),
      width = unit(struct_w, "mm"),
      height = unit(header_h, "mm"),
      just = c("left", "bottom"),
      clip = "off"
    ))
    grid::grid.text(
      sprintf("%s\n%d-%d", block$gene, block$lo, block$hi),
      x = unit(0.4, "mm"), y = unit(0.5, "npc"),
      just = c("left", "centre"),
      gp = gpar(fontsize = 6.2, fontface = "bold", fontfamily = "Arial", lineheight = 0.92)
    )
    grid::popViewport()
    heat_bottom <- y_title - sum(slot_h[1:3])
    arc_bottom <- y_title - sum(slot_h[1:4])
    for (item in list(
      list(path = block$ss_plus, y = heat_bottom, h = slot_h[[3]]),
      list(path = block$ss_minus, y = arc_bottom, h = slot_h[[4]])
    )) {
      aspect <- ss_aspect(item$path)
      ih <- item$h
      iw <- aspect * ih
      grid::pushViewport(grid::viewport(
        x = unit(img_x, "mm"),
        y = unit(item$y, "mm"),
        width = unit(iw, "mm"), height = unit(ih, "mm"),
        just = c("left", "bottom")
      ))
      grid::grid.draw(varna_prepare(item$path)$grob)
      grid::popViewport()
    }
    x <- x + tr$width_mm + struct_w + gap
  }
}

save_selected <- function(filename) {
  w <- FIG_W_MM / 25.4
  h <- FIG_H_MM / 25.4
  stem <- file.path(figs_dir, filename)
  svglite::svglite(paste0(stem, ".svg"), width = w, height = h)
  draw_selected_page()
  dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 600, background = "white")
  draw_selected_page()
  dev.off()
  ragg::agg_tiff(paste0(stem, ".tiff"), width = w, height = h, units = "in", res = 600, compression = "lzw")
  draw_selected_page()
  dev.off()
  pdf_path <- paste0(stem, ".pdf")
  grDevices::pdf(pdf_path, width = w, height = h, family = "Arial", useDingbats = FALSE, title = filename)
  draw_selected_page()
  dev.off()
  tmp_pdf <- paste0(pdf_path, ".embed.tmp")
  extrafont::embed_fonts(pdf_path, outfile = tmp_pdf)
  ok <- file.copy(tmp_pdf, pdf_path, overwrite = TRUE)
  unlink(tmp_pdf)
  if (!isTRUE(ok)) {
    stop("Failed to write embedded Arial PDF: ", pdf_path)
  }
}

save_selected("fig_ebov_fig3_selected")
message(sprintf(
  "utr mm/nt = %.3f  bot mm/nt = %.3f  bot struct = %.1f  page_h = %.1f",
  utr_mm, bot_mm, bot_struct, FIG_H_MM
))
message("Wrote selected Figure 3 layout to ", figs_dir)
