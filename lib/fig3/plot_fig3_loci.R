#!/usr/bin/env Rscript
# Figure 3 loci: same-locus structure cartoons
# (zoom heatmap + ticks, plus-up / minus-RC arcs, VARNA radiate).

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
  library(ggtext)
})
Sys.setenv(R_GSCMD = "/usr/bin/gs")
extrafont::loadfonts(device = "pdf", quiet = TRUE)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Cannot resolve script path from --file")
}
cell_root <- .ebov_cell_root()
figs_dir <- file.path(cell_root, "figs")
tabs_dir <- file.path(cell_root, "tables")
dir.create(figs_dir, recursive = TRUE, showWarnings = FALSE)

COL_PLUS <- "#2F6DB3"
COL_MINUS <- "#C23B32"
COL_CONS <- "#2E7D32"
WIN_LEVELS <- as.character(2L * seq(10L, 150L, 10L) + 1L)
G_WIN_BREAKS <- c("21", "101", "201", "301")
GENE_ORDER <- c("NP", "GP", "VP30", "VP24", "L")
ROW_LETTERS <- c(NP = "g", GP = "h", VP30 = "i", VP24 = "j", L = "k")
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

save_pub <- function(plot, filename, width_mm = 183, height_mm = 250, dpi = 600) {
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
        .data$n >= 36 ~ .data$part,
        .data$n >= 28 & .data$part == "CDS" ~ "CDS",
        .data$n >= 28 & .data$part == "5' UTR" ~ "5'",
        .data$n >= 28 & .data$part == "3' UTR" ~ "3'",
        TRUE ~ ""
      ),
      ink = unname(PART_INK[.data$part])
    )
}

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

scan_path <- file.path(tabs_dir, "vero_vivo_stem_colinear_scan.tsv")
mod_path <- file.path(tabs_dir, "vero_vivo_genome_conserved_modules.tsv")
helix_path <- file.path(tabs_dir, "vero_vivo_tss_plus_minus_helices.tsv")
arc_path <- file.path(tabs_dir, "vero_vivo_tss_plus_minus_arcs.tsv")
win_path <- file.path(tabs_dir, "vero_vivo_tss_windows.tsv")
for (p in c(scan_path, mod_path, helix_path, arc_path, win_path)) {
  if (!file.exists(p)) {
    stop("Missing Figure 3 locus input: ", p)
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
  )
col_status <- c(
  conserved_local = COL_CONS,
  weak_local = "#9AA0A6",
  local_unmatched = "#7A9CC6"
)

make_gene_block <- function(
  gene, show_y = TRUE,
  lo = NULL, hi = NULL, letter = NULL,
  helix_src = NULL, arc_src = NULL,
  plus_path = NULL, minus_path = NULL
) {
  if (is.null(lo) || is.null(hi)) {
    win <- dplyr::filter(wins, .data$gene == !!gene)
    if (nrow(win) != 1L) {
      stop("Expected one window for ", gene)
    }
    lo <- as.integer(win$start[[1]])
    hi <- as.integer(win$end[[1]])
  }
  lo <- as.integer(lo)
  hi <- as.integer(hi)
  panel_letter <- if (is.null(letter)) unname(ROW_LETTERS[[gene]]) else letter
  x_breaks <- pretty_breaks(lo, hi)
  feats <- feature_segments(lo, hi)
  if (identical(panel_letter, "f")) {
    feats$label[feats$label == "5' UTR"] <- "5'"
  }
  helix_use <- if (is.null(helix_src)) helices else helix_src
  arc_use <- if (is.null(arc_src)) arcs else arc_src
  gene_mods <- dplyr::filter(mods, .data$left <= hi, .data$right >= lo)
  gene_scan <- dplyr::filter(scan_long, .data$pos >= lo, .data$pos <= hi)
  gene_helices <- dplyr::filter(
    helix_use,
    .data$gene == !!gene,
    .data$left >= lo,
    .data$right <= hi
  )
  gene_arcs <- dplyr::filter(
    arc_use,
    .data$gene == !!gene,
    .data$helix_id %in% gene_helices$helix_id,
    !.data$status %in% c("long_matched", "long_unmatched")
  )
  if (is.null(plus_path)) {
    plus_path <- file.path(figs_dir, "locus_zoom", sprintf("%s_%d-%d_plus.png", tolower(gene), lo, hi))
  }
  if (is.null(minus_path)) {
    minus_path <- file.path(figs_dir, "locus_zoom", sprintf("%s_%d-%d_minus.png", tolower(gene), lo, hi))
  }
  ss_plus <- plus_path
  ss_minus <- minus_path
  if (!file.exists(ss_plus) || !file.exists(ss_minus)) {
    stop("Missing VARNA for ", gene, ": ", ss_plus)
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
      plot.margin = margin(0.0, 0.6, 0.2, 0.4, unit = "mm"),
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
    gene = gene,
    letter = panel_letter,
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

# Five 5' UTR examples. Standalone Figure S3 no longer draws them;
# the main-figure script sources this file with S2_EMBED and its own letters.
GENE_ROWS <- list(c("NP", "GP", "VP30", "VP24", "L"))
if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE)) && exists("S2_GENE_ROWS", inherits = TRUE)) {
  GENE_ROWS <- get("S2_GENE_ROWS", inherits = TRUE)
}
if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE)) && exists("S2_ROW_LETTERS", inherits = TRUE)) {
  ROW_LETTERS <- get("S2_ROW_LETTERS", inherits = TRUE)
}
TRACK_H <- c(feat = 3.2, mods = 2.2, heat = 16, arc = 12)
STRUCT_H <- if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE))) 7.2 else 13.5
STRUCT_GAP <- 1.2
TITLE_H <- 0.8
ROW_GAP <- 4
UNIT_GAP <- 3.6
blocks <- list()
for (genes in GENE_ROWS) {
  for (i in seq_along(genes)) {
    blocks[[genes[[i]]]] <- make_gene_block(
      genes[[i]],
      show_y = i == 1L && !isTRUE(get0("S2_HIDE_Y", ifnotfound = FALSE))
    )
  }
}

.ss_cache <- new.env(parent = emptyenv())
read_ss <- function(path) {
  if (!is.null(.ss_cache[[path]])) {
    return(.ss_cache[[path]])
  }
  img <- if (grepl("\\.svg$", path, ignore.case = TRUE)) {
    magick::image_read_svg(path, width = 1400)
  } else {
    magick::image_read(path)
  }
  img <- tryCatch(magick::image_trim(img, fuzz = 4), error = function(e) img)
  .ss_cache[[path]] <- img
  img
}

ss_width_mm <- function(path) {
  info <- magick::image_info(read_ss(path))
  aspect <- info$width[[1]] / info$height[[1]]
  max(if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE))) 9 else 10, min(40, aspect * STRUCT_H))
}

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

# Axis gutters are fixed; panel width scales with span. Solve one mm/nt.
grob_h <- function(g) sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
grDevices::pdf(NULL, width = 8, height = 6)
probe <- lapply(blocks, lock_track, panel_mm = 20)
heat_chrome <- grob_h(probe[[1]]$grobs[[3]]) - TRACK_H[["heat"]]
arc_chrome <- grob_h(probe[[1]]$grobs[[4]]) - TRACK_H[["arc"]]
TRACK_H["heat"] <- max(6, STRUCT_H - heat_chrome)
TRACK_H["arc"] <- max(6, STRUCT_H - arc_chrome)
probe <- lapply(blocks, lock_track, panel_mm = 20)
grDevices::dev.off()
row_fixed <- vapply(GENE_ROWS, function(genes) {
  sum(vapply(genes, function(gene) probe[[gene]]$width_mm - 20, numeric(1))) +
    sum(vapply(genes, function(gene) {
      max(ss_width_mm(blocks[[gene]]$ss_plus), ss_width_mm(blocks[[gene]]$ss_minus))
    }, numeric(1))) +
    UNIT_GAP * (length(genes) - 1L)
}, numeric(1))
row_span <- vapply(GENE_ROWS, function(genes) sum(vapply(genes, function(gene) blocks[[gene]]$span, numeric(1))), numeric(1))
row_budget <- 178
if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE)) && exists("S2_ROW_BUDGET", inherits = TRUE)) {
  row_budget <- get("S2_ROW_BUDGET", inherits = TRUE)
  UNIT_GAP <- 2.2
}
min_panel <- if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE))) {
  get0("S2_MIN_PANEL_MM", ifnotfound = 0)
} else {
  0
}
panel_mm_for <- function(block, mm) pmax(block$span * mm, min_panel)
avail_panel <- row_budget - row_fixed
mm_per_nt <- avail_panel / row_span
if (length(mm_per_nt) == 1L && min_panel > 0 && sum(vapply(blocks, function(block) panel_mm_for(block, mm_per_nt), numeric(1))) > avail_panel + 0.05) {
  lo_mm <- 0.03
  hi_mm <- mm_per_nt
  for (step in seq_len(24L)) {
    mid_mm <- (lo_mm + hi_mm) / 2
    used <- sum(vapply(blocks, function(block) panel_mm_for(block, mid_mm), numeric(1)))
    if (used > avail_panel) hi_mm <- mid_mm else lo_mm <- mid_mm
  }
  mm_per_nt <- lo_mm
}
if (!is.finite(mm_per_nt) || mm_per_nt <= 0.02) {
  stop("No positive mm/nt fits the page")
}
# Arc y uses the same nucleotide units as x. Match mm/nt to the arc
# panel so a stacked helix stays a circle instead of a wide ellipse.
if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE)) && length(mm_per_nt) == 1L) {
  round_mm <- unname(TRACK_H[["arc"]]) / 96
  mm_per_nt <- min(unname(mm_per_nt), round_mm)
}
grDevices::pdf(NULL, width = 8, height = 6)
tracks <- lapply(blocks, function(block) lock_track(block, panel_mm = panel_mm_for(block, mm_per_nt)))
dev.off()

FIG_W_MM <- 183
row_heights <- vapply(GENE_ROWS, function(genes) TITLE_H + tracks[[genes[[1]]]]$height_mm, numeric(1))
ZOOM_H_MM <- sum(row_heights) + (length(GENE_ROWS) - 1L) * ROW_GAP

draw_zoom_keys <- function(keys, y_top, x_left = 1.5, max_right = FIG_W_MM - 1.2, gap = UNIT_GAP) {
  x <- x_left
  y_title <- y_top - TITLE_H
  for (gene in keys) {
    block <- blocks[[gene]]
    tr <- tracks[[gene]]
    y_cursor <- y_title
    for (g in tr$grobs) {
      gh <- sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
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
    plus <- read_ss(block$ss_plus)
    minus <- read_ss(block$ss_minus)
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
    if (nzchar(block$letter)) {
      grid::grid.text(
        block$letter,
        x = unit(x + bar_left - 0.5, "mm"),
        y = unit(y_title - above_mm - bar_h / 2, "mm"),
        just = c("right", "centre"),
        gp = gpar(fontsize = 7, fontface = "bold", fontfamily = "Arial")
      )
    }
    header_h <- sum(slot_h[1:2])
    heat_bottom <- y_title - sum(slot_h[1:3])
    arc_bottom <- y_title - sum(slot_h[1:4])
    # Reserve only the coordinate text, not a shared wide slot.
    # A flat slot left a large hole beside the narrow 5' UTR structures.
    label_fs <- if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE))) 5.5 else 6.2
    label_lines <- c(block$gene, sprintf("%d-%d", block$lo, block$hi))
    label_w <- max(vapply(label_lines, function(s) {
      grid::convertWidth(
        grid::grobWidth(grid::textGrob(
          s,
          gp = gpar(fontsize = label_fs, fontface = "bold", fontfamily = "Arial")
        )),
        "mm",
        valueOnly = TRUE
      )
    }, numeric(1))) + 1.1
    img_specs <- lapply(list(
      list(img = plus, y = heat_bottom, h = slot_h[[3]]),
      list(img = minus, y = arc_bottom, h = slot_h[[4]])
    ), function(item) {
      info <- magick::image_info(item$img)
      aspect <- info$width[[1]] / info$height[[1]]
      ih <- item$h
      iw <- aspect * ih
      item$iw <- iw
      item$ih <- ih
      item
    })
    drawn_w <- max(label_w, vapply(img_specs, function(item) item$iw, numeric(1)))
    room <- max(8, max_right - img_x - gap)
    if (drawn_w > room) {
      drawn_w <- room
    }
    grid::pushViewport(grid::viewport(
      x = unit(img_x, "mm"),
      y = unit(y_title - header_h, "mm"),
      width = unit(drawn_w, "mm"),
      height = unit(header_h, "mm"),
      just = c("left", "bottom"),
      clip = "on"
    ))
    grid::grid.text(
      sprintf("%s\n%d-%d", block$gene, block$lo, block$hi),
      x = unit(0.4, "mm"), y = unit(0.5, "npc"),
      just = c("left", "centre"),
      gp = gpar(fontsize = if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE))) 5.5 else 6.2, fontface = "bold", fontfamily = "Arial", lineheight = 0.92)
    )
    grid::popViewport()
    for (item in img_specs) {
      iw <- min(item$iw, drawn_w)
      ih <- if (item$iw > 0) item$ih * iw / item$iw else item$ih
      grid::pushViewport(grid::viewport(
        x = unit(img_x, "mm"),
        y = unit(item$y, "mm"),
        width = unit(iw, "mm"), height = unit(ih, "mm"),
        just = c("left", "bottom"),
        clip = "on"
      ))
      grid::grid.raster(
        as.raster(item$img),
        x = unit(0, "npc"), y = unit(0, "npc"),
        width = unit(1, "npc"), height = unit(1, "npc"),
        just = c("left", "bottom")
      )
      grid::popViewport()
    }
    x <- x + tr$width_mm + drawn_w + gap
  }
  invisible(x)
}

if (isTRUE(get0("S2_EMBED", ifnotfound = FALSE))) {
  message(sprintf("S2 embed 5' UTR row: mm/nt = %.3f  height = %.1f", mm_per_nt, ZOOM_H_MM))
} else {

# Panels f–k reuse the supplementary figure's c, a, b, d, e, h.
# The supplementary file itself is not rewritten.
supp_path <- .ebov_script("plot_supp_strand_correspondence.R")
supp_lines <- readLines(supp_path, warn = FALSE)
supp_lines <- sub(
  "readr::write_tsv(df, path)",
  "invisible(NULL)",
  supp_lines,
  fixed = TRUE
)
supp_cut <- grep("^save_pub <-", supp_lines)[1]
supp_env <- new.env(parent = globalenv())
eval(parse(text = supp_lines[seq_len(supp_cut - 1L)]), envir = supp_env)
tag_supp <- function(p, tag) supp_env$wrap_tag(p, tag)
# Cell line stays roman; only "in vivo" / "in vitro" is italic.
cond_html <- function(x) sub(" in (vivo|vitro)", "<br>*in \\1*", x)
cond_html_inline <- function(x) sub(" in (vivo|vitro)", " *in \\1*", x)
supp_env$fig_c_heat <- supp_env$fig_c_heat +
  scale_y_continuous(
    breaks = 4:1,
    labels = cond_html(supp_env$COND_LEVELS),
    limits = c(0.45, 4.55),
    expand = c(0, 0)
  ) +
  labs(fill = "Structure\nsimilarity") +
  theme(axis.text.y = ggtext::element_markdown(size = 5.2, family = "Arial", colour = "black"))
fill_scale <- supp_env$fig_c_heat$scales$get_scales("fill")
if (!is.null(fill_scale)) {
  fill_scale$name <- "Structure\nsimilarity"
}
supp_env$fig_c_heat$labels$fill <- "Structure\nsimilarity"
panel_f <- tag_supp(
  plot_grid(
    supp_env$fig_c_gene, supp_env$fig_c_heat,
    ncol = 1, rel_heights = c(0.16, 0.84), align = "v"
  ),
  "a"
)
panel_g <- tag_supp(
  ggdraw() +
    theme(plot.background = element_rect(fill = "white", colour = NA)) +
    draw_grob(
      gTree(children = supp_env$venn_grob),
      x = 0.02, y = 0.00, width = 0.96, height = 0.96
    ),
  "g"
)
panel_h <- tag_supp(supp_env$fig_b_core, "h")
p_to_star <- function(p) {
  ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
}
cond_shift <- stats::setNames(c(-0.09, -0.03, 0.03, 0.09), supp_env$COND_LEVELS)
region_src <- supp_env$dens_df %>%
  mutate(
    feat = factor(as.character(.data$feat), levels = supp_env$DENS_LEVELS),
    condition = factor(as.character(.data$condition), levels = supp_env$COND_LEVELS),
    x = as.numeric(.data$feat) + unname(cond_shift[as.character(.data$condition)])
  )
region_wide <- region_src %>%
  select("condition", "feat", "per_kb") %>%
  tidyr::pivot_wider(names_from = "feat", values_from = "per_kb")
wt_cds <- stats::wilcox.test(
  region_wide[["5' UTR"]], region_wide[["CDS"]],
  paired = TRUE, exact = TRUE
)
wt_utr3 <- stats::wilcox.test(
  region_wide[["5' UTR"]], region_wide[["3' UTR"]],
  paired = TRUE, exact = TRUE
)
region_brackets <- data.frame(
  xmin = c(1, 1),
  xmax = c(2, 3),
  y = c(12.25, 14.35),
  lab = c(p_to_star(wt_cds$p.value), p_to_star(wt_utr3$p.value)),
  stringsAsFactors = FALSE
)
bracket_tick <- 0.28
fig_i_pair <- ggplot(
  region_src,
  aes(x = .data$x, y = .data$per_kb, colour = .data$condition, group = .data$condition)
) +
  geom_line(linewidth = 0.35) +
  geom_point(size = 1.8) +
  geom_segment(
    data = region_brackets,
    aes(x = .data$xmin, xend = .data$xmax, y = .data$y, yend = .data$y),
    inherit.aes = FALSE, linewidth = 0.35, colour = "black"
  ) +
  geom_segment(
    data = region_brackets,
    aes(x = .data$xmin, xend = .data$xmin, y = .data$y, yend = .data$y - bracket_tick),
    inherit.aes = FALSE, linewidth = 0.35, colour = "black"
  ) +
  geom_segment(
    data = region_brackets,
    aes(x = .data$xmax, xend = .data$xmax, y = .data$y, yend = .data$y - bracket_tick),
    inherit.aes = FALSE, linewidth = 0.35, colour = "black"
  ) +
  geom_text(
    data = region_brackets,
    aes(x = (.data$xmin + .data$xmax) / 2, y = .data$y, label = .data$lab),
    inherit.aes = FALSE, vjust = -0.15, size = 3.2, family = "Arial", colour = "black"
  ) +
  scale_colour_manual(values = supp_env$COND_COLS, name = NULL, drop = FALSE) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_continuous(
    breaks = seq_along(supp_env$DENS_LEVELS),
    labels = supp_env$DENS_LEVELS,
    limits = c(0.55, length(supp_env$DENS_LEVELS) + 0.45),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0, 16.0),
    expand = c(0, 0),
    breaks = seq(0, 12, by = 2)
  ) +
  labs(x = NULL, y = "Same-locus structural elements per kb") +
  supp_env$theme_qc(6.0) +
  theme(
    axis.text.x = element_text(size = 5.2),
    axis.text.y = element_text(size = 5.2),
    axis.title.y = element_text(size = 5.6),
    legend.position = "top",
    legend.text = element_text(size = 5.0),
    legend.key.size = unit(2.4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.spacing.x = unit(0.3, "mm")
  )
fig_i_pair <- fig_i_pair +
  scale_colour_manual(
    values = supp_env$COND_COLS,
    labels = cond_html_inline(names(supp_env$COND_COLS)),
    name = NULL,
    drop = FALSE
  ) +
  theme(legend.text = ggtext::element_markdown(size = 5.0, family = "Arial"))
panel_i <- tag_supp(fig_i_pair, "c")
e_levels <- supp_env$COND_LEVELS[supp_env$COND_LEVELS != "Vero in vivo"]
dice_path <- file.path(tabs_dir, "supp_threedice_flank100.tsv")
if (!file.exists(dice_path)) {
  stop("Missing three-Dice table: ", dice_path)
}
dice_raw <- read_tsv(dice_path, show_col_types = FALSE) %>%
  filter(.data$nonoverlap == 1L, .data$condition %in% e_levels) %>%
  mutate(
    condition = factor(.data$condition, levels = e_levels),
    dice_ic_mean_exclusive = as.numeric(.data$dice_ic_mean_exclusive),
    dice_seq_mean_exclusive = as.numeric(.data$dice_seq_mean_exclusive)
  )
dice_tests <- bind_rows(lapply(e_levels, function(cond) {
  sub <- dice_raw %>% filter(as.character(.data$condition) == cond)
  tt <- stats::t.test(
    sub$dice_ic_mean_exclusive,
    sub$dice_seq_mean_exclusive,
    paired = TRUE,
    alternative = "greater"
  )
  tibble::tibble(
    condition = cond,
    n = nrow(sub),
    mean_icSHAPE = mean(sub$dice_ic_mean_exclusive),
    mean_Sequence = mean(sub$dice_seq_mean_exclusive),
    statistic = unname(tt$statistic),
    df = unname(tt$parameter),
    p = tt$p.value
  )
})) %>%
  mutate(p_bh = p.adjust(.data$p, method = "BH"))
write_tsv(dice_tests, file.path(tabs_dir, "supp_threedice_flank100_ttest.tsv"))
sim_g <- dice_raw %>%
  tidyr::pivot_longer(
    cols = c("dice_ic_mean_exclusive", "dice_seq_mean_exclusive"),
    names_to = "method",
    values_to = "score"
  ) %>%
  mutate(
    method = factor(
      ifelse(.data$method == "dice_seq_mean_exclusive", "Sequence", "icSHAPE"),
      levels = c("icSHAPE", "Sequence")
    ),
    x = as.numeric(.data$condition) + ifelse(.data$method == "Sequence", 0.18, -0.18),
    box_group = paste(.data$condition, .data$method)
  )
dice_y_line <- 1.06
e_brackets <- data.frame(
  x = seq_along(e_levels),
  xmin = seq_along(e_levels) - 0.18,
  xmax = seq_along(e_levels) + 0.18,
  lab = p_to_star(dice_tests$p_bh[match(e_levels, dice_tests$condition)]),
  stringsAsFactors = FALSE
)
fig_j_core <- ggplot(sim_g, aes(x = .data$x, y = .data$score, group = .data$box_group, fill = .data$method)) +
  geom_boxplot(width = 0.28, outlier.shape = NA, linewidth = 0.25, colour = "black") +
  geom_point(
    position = position_jitter(width = 0.04, height = 0, seed = 1),
    size = 0.28, alpha = 0.35, colour = "#333333"
  ) +
  geom_segment(
    data = e_brackets,
    aes(x = .data$xmin, xend = .data$xmax, y = dice_y_line, yend = dice_y_line),
    inherit.aes = FALSE, linewidth = 0.3, colour = "black"
  ) +
  geom_segment(
    data = e_brackets,
    aes(x = .data$xmin, xend = .data$xmin, y = dice_y_line, yend = dice_y_line - 0.035),
    inherit.aes = FALSE, linewidth = 0.3, colour = "black"
  ) +
  geom_segment(
    data = e_brackets,
    aes(x = .data$xmax, xend = .data$xmax, y = dice_y_line, yend = dice_y_line - 0.035),
    inherit.aes = FALSE, linewidth = 0.3, colour = "black"
  ) +
  geom_text(
    data = e_brackets,
    aes(x = .data$x, y = dice_y_line, label = .data$lab),
    inherit.aes = FALSE, vjust = -0.2, size = 3.0, fontface = "bold", family = "Arial", colour = "black"
  ) +
  scale_fill_manual(values = c(icSHAPE = "#F2C4B0", Sequence = "#9AA0A6"), name = NULL) +
  scale_x_continuous(
    breaks = seq_along(e_levels),
    labels = cond_html(e_levels),
    limits = c(0.55, length(e_levels) + 0.45),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0, 1.24),
    expand = c(0, 0),
    breaks = c(0, 0.5, 1)
  ) +
  labs(x = NULL, y = "Structure similarity") +
  supp_env$theme_qc(6.0) +
  theme(
    axis.text.x = ggtext::element_markdown(size = 5.0, family = "Arial", lineheight = 0.82),
    axis.text.y = element_text(size = 5.2),
    axis.title.y = element_text(size = 5.6),
    legend.position = "top",
    legend.text = element_text(size = 5.0),
    legend.key.size = unit(2.4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(0.2, 0.3, 0.2, 0.2, unit = "mm")
  )
# Row order: b counts, c density, d similarity, e overlap.
ROW_SIDE_MM <- 1.2
STAT_GAP_MM <- 1.4
BAND_GAP_MM <- 3.2
A_H_MM <- 42
STAT_H_MM <- 50
STAT_FRAC <- c(0.19, 0.20, 0.19, 0.42)
ARC_ROW_MM <- 22
ARC_LEGEND_MM <- 5.2
K_H_MM <- ARC_LEGEND_MM + 4 * ARC_ROW_MM
venn_w_mm <- (FIG_W_MM - ROW_SIDE_MM * 2 - 3 * STAT_GAP_MM) * STAT_FRAC[[4]]
venn_cex <- 0.46
venn_small <- VennDiagram::draw.quad.venn(
  area1 = supp_env$venn_area[[1]],
  area2 = supp_env$venn_area[[2]],
  area3 = supp_env$venn_area[[3]],
  area4 = supp_env$venn_area[[4]],
  n12 = supp_env$venn_n(c(1, 2)),
  n13 = supp_env$venn_n(c(1, 3)),
  n14 = supp_env$venn_n(c(1, 4)),
  n23 = supp_env$venn_n(c(2, 3)),
  n24 = supp_env$venn_n(c(2, 4)),
  n34 = supp_env$venn_n(c(3, 4)),
  n123 = supp_env$venn_n(c(1, 2, 3)),
  n124 = supp_env$venn_n(c(1, 2, 4)),
  n134 = supp_env$venn_n(c(1, 3, 4)),
  n234 = supp_env$venn_n(c(2, 3, 4)),
  n1234 = supp_env$venn_n(c(1, 2, 3, 4)),
  category = rep("", 4),
  fill = unname(supp_env$COND_COLS[supp_env$VENN_ORDER]),
  alpha = rep(0.45, 4),
  lty = "blank",
  cex = venn_cex,
  fontfamily = rep("Arial", 15),
  cat.cex = 0.01,
  cat.fontfamily = rep("Arial", 4),
  cat.fontface = "bold",
  cat.col = unname(supp_env$COND_COLS[supp_env$VENN_ORDER]),
  cat.dist = c(0.02, 0.02, 0.02, 0.02),
  cat.pos = c(180, 0, 145, 35),
  margin = 0.04,
  ind = FALSE
)
region_bar <- function(ycol, ylab) {
  ggplot(
    supp_env$dens_df,
    aes(x = .data$feat, y = .data[[ycol]], fill = .data$condition)
  ) +
    geom_col(position = position_dodge(width = 0.78), width = 0.68, colour = NA) +
    scale_fill_manual(
      values = supp_env$COND_COLS,
      labels = cond_html_inline(names(supp_env$COND_COLS)),
      name = NULL,
      drop = FALSE
    ) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    scale_x_discrete(limits = supp_env$DENS_LEVELS, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
    labs(x = NULL, y = ylab) +
    supp_env$theme_qc(6.0) +
    theme(
      axis.text.x = element_text(size = 5.2),
      axis.text.y = element_text(size = 5.2),
      axis.title.y = element_text(size = 5.6),
      legend.position = "top",
      legend.text = ggtext::element_markdown(size = 5.0, family = "Arial"),
      legend.key.size = unit(2.4, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.spacing.x = unit(0.3, "mm"),
      panel.grid = element_blank(),
      plot.margin = margin(0.6, 0.4, 0.3, 0.3, unit = "mm")
    )
}
fig_s3_count <- region_bar("n", "Number of same-locus structural elements")
panel_stack <- list(
  tag_supp(fig_s3_count, "b"),
  panel_i,
  tag_supp(fig_j_core, "d"),
  tag_supp(
    {
      venn_lab <- function(cell, mode, pct, x, y, hjust, colour) {
        anchor <- if (hjust <= 0) 0 else if (hjust >= 1) 1 else 0.5
        draw_grob(
          gridtext::richtext_grob(
            sprintf("**%s**<br>*in %s*<br>(%s)", cell, mode, pct),
            x = anchor, y = 0.5, hjust = hjust, vjust = 0.5, halign = anchor,
            gp = gpar(fontsize = 4.8, fontfamily = "Arial", col = colour)
          ),
          x = x, y = y, width = 0.22, height = 0.20, hjust = hjust, vjust = 0.5
        )
      }
      core_n <- as.character(supp_env$venn_n(c(1, 2, 3, 4)))
      callout_path <- file.path(tabs_dir, "venn_callout.tsv")
      venn_callout <- if (file.exists(callout_path)) {
        read_tsv(callout_path, show_col_types = FALSE)
      } else {
        tibble::tibble(condition = character(), pct = character(), core_pct = character())
      }
      pct_of <- function(cond) {
        hit <- venn_callout$pct[venn_callout$condition == cond]
        if (length(hit) == 0L || is.na(hit[[1]])) "" else as.character(hit[[1]])
      }
      core_pct <- if ("core_pct" %in% names(venn_callout) && nrow(venn_callout) > 0L) {
        as.character(venn_callout$core_pct[[1]])
      } else {
        ""
      }
      core_note <- {
        hit <- NULL
        walk <- function(grob) {
          if (!is.null(hit)) return()
          if (inherits(grob, "text") && any(as.character(grob$label) == core_n)) {
            hit <<- grob
            return()
          }
          kids <- grob$children
          if (!is.null(kids)) {
            for (ch in kids) walk(ch)
          }
        }
        for (g in venn_small) walk(g)
        if (is.null(hit)) {
          list(x = 0.50, y = 0.38)
        } else {
          list(
            x = 0.16 + as.numeric(hit$x) * 0.68,
            y = 0.02 + as.numeric(hit$y) * 0.80 - 0.018
          )
        }
      }
      ggdraw() +
        theme(plot.background = element_rect(fill = "white", colour = NA)) +
        draw_grob(gTree(children = venn_small), x = 0.16, y = 0.02, width = 0.68, height = 0.80) +
        venn_lab("Vero", "vivo", pct_of("Vero in vivo"), 0.00, 0.42, 0, unname(supp_env$COND_COLS[["Vero in vivo"]])) +
        venn_lab("Huh7", "vivo", pct_of("Huh7 in vivo"), 1.00, 0.50, 1, unname(supp_env$COND_COLS[["Huh7 in vivo"]])) +
        venn_lab("Vero", "vitro", pct_of("Vero in vitro"), 0.28, 0.96, 0.5, unname(supp_env$COND_COLS[["Vero in vitro"]])) +
        venn_lab("Huh7", "vitro", pct_of("Huh7 in vitro"), 0.72, 0.96, 0.5, unname(supp_env$COND_COLS[["Huh7 in vitro"]])) +
        draw_label(
          core_pct, x = core_note$x, y = core_note$y,
          hjust = 0.5, vjust = 1, size = 4.4, fontfamily = "Arial", colour = "black"
        )
    },
    "e"
  )
)
# Each locus keeps one x-axis, drawn only on the bottom row.
n_arc_row <- length(supp_env$panels_h)
for (r in seq_len(n_arc_row)) {
  for (i in seq_along(supp_env$LOCUS_LEVELS)) {
    locus <- supp_env$LOCUS_LEVELS[[i]]
    d_loc <- supp_env$arc_df[as.character(supp_env$arc_df$locus) == locus, ]
    bottom <- r == n_arc_row
    x_lim <- range(c(d_loc$lo, d_loc$hi), na.rm = TRUE)
    supp_env$panels_h[[r]][[i]] <- supp_env$panels_h[[r]][[i]] +
      scale_x_continuous(
        limits = x_lim,
        breaks = pretty(x_lim, n = 2),
        expand = expansion(mult = 0.04)
      ) +
      labs(x = if (bottom && i == 2L) "Genomic position (nt)" else NULL) +
      theme(
        axis.text.x = if (bottom) element_text(size = 4.8, family = "Arial") else element_blank(),
        axis.ticks.x = if (bottom) element_line(linewidth = 0.3, colour = "black") else element_blank(),
        axis.line.x = if (bottom) element_line(linewidth = 0.3, colour = "black") else element_blank(),
        axis.title.x = if (bottom && i == 2L) element_text(size = 5.0, family = "Arial") else element_blank(),
        plot.margin = margin(0.3, 0.7, if (bottom) 0.2 else 0.02, 0.5, unit = "mm")
      )
  }
}
arc_legend <- cowplot::get_legend(
  supp_env$legend_src +
    theme(legend.position = "top", legend.text = element_text(size = 5.0), legend.key.width = unit(4.5, "mm"))
)
arc_rows <- lapply(supp_env$panels_h, function(row) {
  plot_grid(plotlist = row, nrow = 1, rel_widths = c(0.6, 1, 0.6))
})
panel_k <- plot_grid(
  arc_legend,
  arc_rows[[1]],
  arc_rows[[2]],
  arc_rows[[3]],
  arc_rows[[4]],
  ncol = 1,
  rel_heights = c(ARC_LEGEND_MM, rep(ARC_ROW_MM, 4))
)
stack_grobs <- lapply(panel_stack, cowplot::as_grob)
panel_a_grob <- cowplot::as_grob(panel_f)
FIG_H_MM <- A_H_MM + BAND_GAP_MM + STAT_H_MM + 2


draw_tagged <- function(grob, x_mm, y_mm, w_mm, h_mm, tag = NULL) {
  grid::pushViewport(grid::viewport(
    x = unit(x_mm, "mm"), y = unit(y_mm, "mm"),
    width = unit(w_mm, "mm"), height = unit(h_mm, "mm"),
    just = c("left", "bottom")
  ))
  grid::grid.draw(grob)
  if (!is.null(tag)) {
    grid::grid.text(
      tag,
      x = unit(0.3, "mm"), y = unit(1, "npc") - unit(0.3, "mm"),
      just = c("left", "top"),
      gp = gpar(fontsize = 8, fontface = "bold", fontfamily = "Arial")
    )
  }
  grid::popViewport()
}

draw_s2_page <- function() {
  grid::grid.newpage()
  y <- FIG_H_MM - A_H_MM
  draw_tagged(panel_a_grob, 0, y, FIG_W_MM, A_H_MM)
  y <- y - BAND_GAP_MM - STAT_H_MM
  free_mm <- FIG_W_MM - ROW_SIDE_MM * 2 - STAT_GAP_MM * (length(stack_grobs) - 1L)
  x <- ROW_SIDE_MM
  for (i in seq_along(stack_grobs)) {
    w <- free_mm * STAT_FRAC[[i]]
    draw_tagged(stack_grobs[[i]], x, y, w, STAT_H_MM)
    x <- x + w + STAT_GAP_MM
  }
}

save_drawn <- function(filename) {
  w <- FIG_W_MM / 25.4
  h <- FIG_H_MM / 25.4
  stem <- file.path(figs_dir, filename)
  svglite::svglite(paste0(stem, ".svg"), width = w, height = h)
  draw_s2_page()
  dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 600, background = "white")
  draw_s2_page()
  dev.off()
  pdf_path <- paste0(stem, ".pdf")
  grDevices::pdf(pdf_path, width = w, height = h, family = "Arial", useDingbats = FALSE, title = filename)
  draw_s2_page()
  dev.off()
  tmp_pdf <- paste0(pdf_path, ".embed.tmp")
  extrafont::embed_fonts(pdf_path, outfile = tmp_pdf)
  ok <- file.copy(tmp_pdf, pdf_path, overwrite = TRUE)
  unlink(tmp_pdf)
  if (!isTRUE(ok)) {
    stop("Failed to write embedded Arial PDF: ", pdf_path)
  }
}

save_drawn("fig_ebov_fig3_loci")
message(sprintf("mm/nt = %.3f  heat = %.1f  arc = %.1f", mm_per_nt, TRACK_H[["heat"]], TRACK_H[["arc"]]))
message(sprintf(
  "5' UTR vs CDS P = %.4g %s; 5' UTR vs 3' UTR P = %.4g %s; n = %d",
  wt_cds$p.value, p_to_star(wt_cds$p.value),
  wt_utr3$p.value, p_to_star(wt_utr3$p.value),
  nrow(region_wide)
))
message(sprintf("page %.1f mm", FIG_H_MM))
message("Wrote Figure 3 loci to ", figs_dir)
message(paste(sprintf("%s %d-%d", wins$gene, wins$start, wins$end), collapse = "; "))
}
