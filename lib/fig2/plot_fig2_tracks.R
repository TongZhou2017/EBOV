#!/usr/bin/env Rscript
# Panel a: gene + Huh7 plus vivo/vitro + Vero vivo minus
# (icSHAPE-pipe .out) + Huh7 deltaSHAPE / all4 / r from the same pipe.
# Minus .out is v_2mut; reverse onto plus-genome coordinates.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(ggnewscale)
  library(cowplot)
  library(extrafont)
})
Sys.setenv(R_GSCMD = "/usr/bin/gs")
extrafont::loadfonts(device = "pdf", quiet = TRUE)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Cannot resolve script path from --file")
}
cell_root <- .ebov_cell_root()
pipe_dir <- file.path(.ebov_data_here, "shape_out")
figs_dir <- file.path(cell_root, "figs")
dir.create(figs_dir, recursive = TRUE, showWarnings = FALSE)

SMOOTH_WINDOW_BP <- 50L
TARGET_BINS <- 12000L
MIN_COVERAGE <- 0.25
REF_LEVEL <- 1.0
Y_MAX <- 2.0
GENOME_LEN <- 18959L
COL_ABOVE <- "#8B1538"
COL_BELOW <- "#0B3D6D"
COL_REF <- "#666666"
COL_SEG <- c(
  leader = "#92B6CE",
  NP = "#B7857C",
  VP35 = "#6FA37F",
  VP40 = "#DAD196",
  GP = "#7B74A8",
  VP30 = "#6B8EC4",
  intergenic = "#7CB87A",
  VP24 = "#5A7DB7",
  L = "#34478C",
  trailer = "#1793D3"
)
COL_COV <- c(Weak = "#3AA3D1", Medium = "#E8B82E", Strong = "#2F9A4C")
COL_ALL4 <- "#C9A8D8"
COL_DELTA <- c(
  "vivo higher" = "#C44E52",
  "vitro higher" = "#3D6F8F"
)
PAT_LAB <- "4 Conditions"
COL_PAT <- setNames(COL_ALL4, PAT_LAB)

theme_qc <- function(base_size = 6.5) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks.length = unit(1.0, "mm"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.6, colour = "black"),
      legend.title = element_text(size = base_size - 0.2),
      legend.text = element_text(size = base_size - 0.6),
      legend.key.size = unit(2.2, "mm"),
      plot.title = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(1.0, 2, 1.0, 2),
      axis.title.y = element_text(size = 5.8)
    )
}

save_pub <- function(plot, filename, width_mm = 183, height_mm = 92, dpi = 600) {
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

rolling_mean_centered <- function(y, window) {
  n <- length(y)
  if (window <= 1L || n == 0L) {
    return(y)
  }
  half <- window %/% 2L
  out <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    lo <- max(1L, i - half)
    hi <- min(n, i + half)
    w <- y[lo:hi]
    w <- w[is.finite(w)]
    if (length(w) > 0) {
      out[i] <- mean(w)
    }
  }
  out
}

parse_icshape_out <- function(path, reverse = FALSE) {
  line <- readLines(path, n = 1L, warn = FALSE)
  fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
  if (length(fields) < 4L) {
    stop("icSHAPE .out has <4 fields: ", path)
  }
  vals <- fields[-(1:3)]
  if (length(vals) != GENOME_LEN) {
    stop("icSHAPE .out length ", length(vals), " != ", GENOME_LEN, ": ", path)
  }
  y <- suppressWarnings(as.numeric(vals))
  if (isTRUE(reverse)) {
    y <- rev(y)
  }
  y
}

build_smooth_y <- function(raw_y) {
  bsize <- as.integer(ceiling(GENOME_LEN / TARGET_BINS))
  bin_id <- as.integer(ceiling(seq_len(GENOME_LEN) / bsize))
  bins <- tibble(Position = seq_len(GENOME_LEN), y = raw_y, bin = bin_id) %>%
    group_by(.data$bin) %>%
    summarise(
      x0 = min(.data$Position) - 1L,
      x1 = max(.data$Position),
      coverage = mean(is.finite(.data$y)),
      bin_vals = if (any(is.finite(.data$y))) mean(.data$y[is.finite(.data$y)]) else NA_real_,
      .groups = "drop"
    )
  win_bins <- max(1L, as.integer(ceiling(SMOOTH_WINDOW_BP / max(bsize, 1L))))
  smoothed <- rolling_mean_centered(bins$bin_vals, win_bins)
  cov <- rolling_mean_centered(bins$coverage, win_bins)
  ok_med <- is.finite(smoothed) & is.finite(cov) & cov >= MIN_COVERAGE & smoothed > 0
  med <- if (any(ok_med)) median(smoothed[ok_med]) else 1.0
  if (!is.finite(med) || med <= 0) {
    med <- 1.0
  }
  y_norm <- smoothed / med
  bins %>%
    mutate(
      coverage = pmin(pmax(ifelse(is.finite(cov), cov, 0), 0), 1),
      y = ifelse(.data$coverage >= MIN_COVERAGE & is.finite(y_norm), y_norm, NA_real_),
      above = is.finite(.data$y) & .data$y >= REF_LEVEL,
      below = is.finite(.data$y) & .data$y < REF_LEVEL
    )
}

genes <- tibble::tibble(
  gene = c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L"),
  cds0 = c(470, 3129, 4479, 6039, 8509, 10345, 11581),
  cds1 = c(2689, 4151, 5459, 8068, 9375, 11100, 18219),
  u5_0 = c(56, 3032, 4390, 5900, 8288, 9885, 11501),
  u5_1 = c(469, 3128, 4478, 6038, 8508, 10344, 11580),
  u3_0 = c(2690, 4152, 5460, 8069, 9376, 11101, 18220),
  u3_1 = c(3026, 4407, 5894, 8305, 9740, 11496, 18282)
)
# Adjacent genome blocks (tiny gaps absorbed). Intergenic = VP30–VP24 only.
BAR_Y0 <- 0.34
BAR_H <- 0.32 * 0.46
BAR_Y1 <- BAR_Y0 + BAR_H
BAR_YM <- (BAR_Y0 + BAR_Y1) / 2
RULER_BASE <- 0.78
RULER_MINOR <- 0.08 * 0.40
RULER_MID <- 0.14 * 0.40
RULER_MAJOR <- 0.20 * 0.40
# ~152 mm data panel; ggplot text size 1.35 ≈ 0.70 mm / char.
label_fits <- function(width_nt, lab) {
  (width_nt / GENOME_LEN) * 152 > nchar(lab) * 0.70 + 1.0
}
round_arc <- function(cx, cy, rx, ry, t0, t1, n = 7) {
  t <- seq(t0, t1, length.out = n)
  data.frame(x = cx + rx * cos(t), y = cy + ry * sin(t))
}
# Slight corner rounding on a square-ish rect (not a pill).
round_rect_poly <- function(x0, x1, ymin, ymax, id, fill) {
  rx <- min(32, max(4, (x1 - x0) * 0.12))
  ry <- min((ymax - ymin) * 0.22, (ymax - ymin) / 2 - 1e-4)
  bind_rows(
    round_arc(x0 + rx, ymax - ry, rx, ry, pi, pi / 2),
    round_arc(x1 - rx, ymax - ry, rx, ry, pi / 2, 0),
    round_arc(x1 - rx, ymin + ry, rx, ry, 0, -pi / 2),
    round_arc(x0 + rx, ymin + ry, rx, ry, -pi / 2, -pi)
  ) %>%
    mutate(id = id, fill = fill)
}
# leader = genome 1–55; NP starts at 56. Tiny gaps absorbed elsewhere.
gene_bar <- tibble::tibble(
  name = names(COL_SEG),
  x0 = c(1, 56, 3032, 4390, 5900, 8288, 9741, 9885, 11501, 18283),
  x1 = c(55, 3031, 4389, 5899, 8287, 9740, 9884, 11500, 18282, 18959),
  fill = unname(COL_SEG)
) %>%
  mutate(
    mid = (x0 + x1) / 2,
    width_nt = x1 - x0 + 1,
    below = name %in% c("leader", "intergenic"),
    inside = name == "trailer" | (!below & label_fits(width_nt, name))
  )
gene_bar_poly <- bind_rows(lapply(seq_len(nrow(gene_bar)), function(i) {
  gap <- if (gene_bar$width_nt[i] > 80) 5 else 1.5
  round_rect_poly(
    gene_bar$x0[i] + gap,
    gene_bar$x1[i] - gap,
    BAR_Y0,
    BAR_Y1,
    id = gene_bar$name[i],
    fill = gene_bar$fill[i]
  )
}))
gene_lab_in <- filter(gene_bar, inside)
gene_lab_below <- filter(gene_bar, below) %>%
  mutate(
    lab_x = ifelse(name == "leader", x0, mid),
    lab_hjust = ifelse(name == "leader", 0, 0.5)
  )
junctions <- c(56, 3032, 4390, 5900, 8288, 9740, 9885, 11501, 18283)

# Plus: transcript-scale elements (mRNA, window 5000). Minus: Vero in vivo
# minus-genome elements, placed on the plus axis. Both already require
# >= 3 covariation pairs inside one element.
cov_el <- read_tsv(
  file.path(.ebov_data_here, "tables_rnaforester", "fig2_cov_elements_min3.tsv"),
  show_col_types = FALSE
) %>%
  mutate(
    strength = factor(.data$strength, levels = c("Weak", "Medium", "Strong")),
    cov_n = .data$display_n,
    mid = (.data$axis_start + .data$axis_end) / 2,
    half = pmax((.data$axis_end - .data$axis_start) / 2, 90),
    x0 = pmax(1, .data$mid - .data$half),
    x1 = pmin(GENOME_LEN, .data$mid + .data$half)
  )
cov_bands_plus <- filter(cov_el, .data$scale == "plus_transcript")
cov_bands_minus <- filter(cov_el, .data$scale == "minus_genome")

all4 <- read_tsv(file.path(cell_root, "tables/plus4_pattern_windows.tsv"), show_col_types = FALSE) %>%
  filter(.data$pattern_detail == "all4_same")

delta_win <- read_tsv(
  file.path(cell_root, "tables/deltashape_huh7_all.tsv"),
  show_col_types = FALSE
) %>%
  filter(is.finite(.data$smoothed_diff), .data$smoothed_diff != 0) %>%
  mutate(
    delta = .data$smoothed_diff,
    fill_side = case_when(
      .data$significant & .data$delta > 0 ~ "vivo higher",
      .data$significant & .data$delta < 0 ~ "vitro higher",
      TRUE ~ "n.s."
    )
  )

pipe_minus_vivo <- parse_icshape_out(
  file.path(pipe_dir, "vero_ebola_invivo_minus_w20.out"),
  reverse = TRUE
)
pipe_vero_plus_vivo <- parse_icshape_out(file.path(pipe_dir, "vero_ebola_invivo_plus_w20.out"))
pipe_plus_vivo <- parse_icshape_out(file.path(pipe_dir, "huh7_ebola_invivo_plus_w20.out"))
pipe_plus_vitro <- parse_icshape_out(file.path(pipe_dir, "huh7_ebola_invitro_plus_w20.out"))
minus_vivo_ic <- build_smooth_y(pipe_minus_vivo)
plus_vivo_ic <- build_smooth_y(pipe_plus_vivo)
plus_vitro_ic <- build_smooth_y(pipe_plus_vitro)
message(sprintf(
  "pipe track y: Vero vivo (-) max=%.2f p99=%.2f; Huh7 vivo (+) max=%.2f p99=%.2f; Huh7 vitro (+) max=%.2f p99=%.2f; Y_MAX=%.1f REF=%.2f",
  max(minus_vivo_ic$y, na.rm = TRUE),
  as.numeric(quantile(minus_vivo_ic$y, 0.99, na.rm = TRUE)),
  max(plus_vivo_ic$y, na.rm = TRUE),
  as.numeric(quantile(plus_vivo_ic$y, 0.99, na.rm = TRUE)),
  max(plus_vitro_ic$y, na.rm = TRUE),
  as.numeric(quantile(plus_vitro_ic$y, 0.99, na.rm = TRUE)),
  Y_MAX,
  REF_LEVEL
))

# Same bin + 50 nt smooth window as tracks 3/4; Pearson r of plus pipe (vivo vs vitro).
build_corr_track <- function(ya, yb) {
  bsize <- as.integer(ceiling(GENOME_LEN / TARGET_BINS))
  bin_id <- as.integer(ceiling(seq_len(GENOME_LEN) / bsize))
  bins <- tibble(Position = seq_len(GENOME_LEN), a = ya, b = yb, bin = bin_id) %>%
    group_by(.data$bin) %>%
    summarise(
      x0 = min(.data$Position) - 1L,
      x1 = max(.data$Position),
      mid = (min(.data$Position) + max(.data$Position)) / 2,
      a = if (any(is.finite(.data$a))) mean(.data$a[is.finite(.data$a)]) else NA_real_,
      b = if (any(is.finite(.data$b))) mean(.data$b[is.finite(.data$b)]) else NA_real_,
      .groups = "drop"
    )
  win_bins <- max(1L, as.integer(ceiling(SMOOTH_WINDOW_BP / max(bsize, 1L))))
  half <- win_bins %/% 2L
  r <- rep(NA_real_, nrow(bins))
  for (i in seq_len(nrow(bins))) {
    lo <- max(1L, i - half)
    hi <- min(nrow(bins), i + half)
    aa <- bins$a[lo:hi]
    bb <- bins$b[lo:hi]
    ok <- is.finite(aa) & is.finite(bb)
    if (sum(ok) >= 8L) {
      r[i] <- suppressWarnings(stats::cor(aa[ok], bb[ok], method = "pearson"))
    }
  }
  bins %>% mutate(r = r, mid = (.data$x0 + .data$x1) / 2)
}

corr_vivo_vitro <- build_corr_track(pipe_plus_vivo, pipe_plus_vitro)
corr_vero_pm <- build_corr_track(pipe_vero_plus_vivo, pipe_minus_vivo)
message(sprintf(
  "overlays: all4_same=%d  delta_sig=%d  corr_hv=%d  corr_pm=%d",
  nrow(all4),
  sum(delta_win$fill_side != "n.s.", na.rm = TRUE),
  sum(is.finite(corr_vivo_vitro$r)),
  sum(is.finite(corr_vero_pm$r))
))
COL_CORR <- c(
  "r (Huh7 + vivo vs vitro)" = "#222222",
  "r (Vero + vs -)" = "#1B6B4A"
)
CORR_LAB <- names(COL_CORR)

XLIM <- c(0, GENOME_LEN)
LEFT_MM <- 8
RIGHT_MM <- 2
shared_margin <- margin(0.8, RIGHT_MM, 0.8, LEFT_MM, unit = "mm")
x_scale <- scale_x_continuous(
  expand = c(0, 0),
  breaks = seq(0, 15000, 5000)
)
junc <- geom_vline(
  xintercept = junctions,
  colour = "#A6A6A6",
  linetype = "dashed",
  linewidth = 0.28
)
hide_x <- theme(
  axis.line.x = element_blank(),
  axis.ticks.x = element_blank(),
  axis.text.x = element_blank(),
  axis.title.x = element_blank()
)
strip_y <- theme(
  axis.line.y = element_blank(),
  axis.ticks.y = element_blank(),
  axis.text.y = element_blank(),
  axis.title.y = element_blank(),
  axis.ticks.length = unit(0, "mm")
)
left_ticks <- function(breaks) {
  tick_w <- 220
  lab_x <- -380
  tick_df <- data.frame(y = breaks, lab = format(breaks), stringsAsFactors = FALSE)
  list(
    geom_segment(
      data = tick_df,
      aes(x = 0, xend = -tick_w, y = y, yend = y),
      inherit.aes = FALSE,
      linewidth = 0.3,
      colour = "black"
    ),
    geom_text(
      data = tick_df,
      aes(x = lab_x, y = y, label = lab),
      inherit.aes = FALSE,
      hjust = 1,
      vjust = 0.5,
      size = 1.9,
      family = "Arial",
      colour = "black"
    )
  )
}
left_spine <- function(ymin, ymax) {
  annotate("segment", x = 0, xend = 0, y = ymin, yend = ymax, linewidth = 0.35, colour = "black")
}
track_lab <- function(txt, tag = NULL, rich = FALSE) {
  lab_layer <- if (isTRUE(rich)) {
    ggtext::geom_richtext(
      data = data.frame(x = 1, y = 0.5, label = txt),
      aes(x = x, y = y, label = label),
      hjust = 1,
      vjust = 0.5,
      size = 2.05,
      family = "Arial",
      fill = NA,
      label.colour = NA,
      label.padding = grid::unit(0, "pt"),
      label.margin = grid::unit(0, "pt")
    )
  } else {
    annotate(
      "text",
      x = 1,
      y = 0.50,
      label = txt,
      hjust = 1,
      vjust = 0.5,
      size = 2.15,
      family = "Arial"
    )
  }
  ggplot() +
    lab_layer +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    labs(tag = tag) +
    theme_void() +
    theme(
      plot.tag = element_text(size = 8, face = "bold", family = "Arial"),
      plot.margin = margin(0, 1.2, 0, 1)
    )
}
track_lab_pieces <- function(pieces, tag = NULL, size = 6.1) {
  gt <- grid::grob(pieces = pieces, size = size, cl = "fig2_tracklab")
  ggplot() +
    annotation_custom(gt) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    labs(tag = tag) +
    theme_void() +
    theme(
      plot.tag = element_text(size = 8, face = "bold", family = "Arial"),
      plot.margin = margin(0, 0.3, 0, 0.2)
    )
}
drawDetails.fig2_tracklab <- function(x, recording) {
  panel_w <- grid::convertWidth(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  widths <- vapply(x$pieces, function(p) {
    systemfonts::string_width(
      p[[1]],
      family = "Arial",
      italic = identical(p[[2]], "italic"),
      size = x$size
    ) * 25.4 / 72
  }, numeric(1))
  x_mm <- panel_w - sum(widths)
  for (i in seq_along(x$pieces)) {
    grid::grid.text(
      x$pieces[[i]][[1]],
      x = grid::unit(x_mm, "mm"),
      y = 0.5,
      hjust = 0,
      vjust = 0.5,
      gp = grid::gpar(
        fontfamily = "Arial",
        fontface = x$pieces[[i]][[2]],
        fontsize = x$size,
        col = "#222222"
      )
    )
    x_mm <- x_mm + widths[i]
  }
}
row_track <- function(lab_txt, p, tag = NULL, pieces = NULL) {
  lab <- if (is.null(pieces)) {
    track_lab(lab_txt, tag = tag)
  } else {
    track_lab_pieces(pieces, tag = tag)
  }
  lab + p + plot_layout(widths = c(0.28, 1), guides = "keep")
}

legend_from_values <- function(values, name, breaks = names(values)) {
  df <- data.frame(
    x = seq_along(breaks),
    y = 1,
    k = factor(breaks, levels = breaks)
  )
  p <- ggplot(df, aes(x = x, y = y, fill = k)) +
    geom_col() +
    scale_fill_manual(values = values[breaks], name = name, breaks = breaks, drop = FALSE) +
    theme_qc() +
    theme(
      legend.position = "right",
      legend.justification = c(0, 1),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.key.size = unit(1.7, "mm"),
      legend.spacing.y = unit(0.15, "mm"),
      legend.spacing.x = unit(0.4, "mm")
    )
  cowplot::get_legend(p)
}

ruler_minor <- data.frame(x = seq(0, 18900, by = 100))
ruler_mid <- data.frame(x = seq(500, 18500, by = 1000))
ruler_major <- data.frame(
  x = seq(0, 18000, by = 1000),
  lab = ifelse(seq(0, 18) == 0, "0", paste0(seq(0, 18), "K"))
)

plot_gene <- function() {
  # Snapshot y at call time. aes() is evaluated at draw time, and Figure S2
  # later overwrites BAR_* / RULER_BASE in this same environment.
  y_ruler <- RULER_BASE
  y_minor <- RULER_MINOR
  y_midtick <- RULER_MID
  y_major <- RULER_MAJOR
  lab_in <- mutate(gene_lab_in, y = BAR_YM)
  lab_below <- mutate(gene_lab_below, y = BAR_Y0 - 0.045)
  ggplot() +
    geom_segment(
      aes(x = 0, xend = GENOME_LEN, y = y_ruler, yend = y_ruler),
      colour = "#222222",
      linewidth = 0.28
    ) +
    geom_segment(
      data = ruler_minor,
      aes(x = x, xend = x, y = y_ruler, yend = y_ruler + y_minor),
      colour = "#222222",
      linewidth = 0.14
    ) +
    geom_segment(
      data = ruler_mid,
      aes(x = x, xend = x, y = y_ruler, yend = y_ruler + y_midtick),
      colour = "#222222",
      linewidth = 0.18
    ) +
    geom_segment(
      data = ruler_major,
      aes(x = x, xend = x, y = y_ruler, yend = y_ruler + y_major),
      colour = "#111111",
      linewidth = 0.28
    ) +
    geom_text(
      data = ruler_major,
      aes(x = x, y = y_ruler + y_major + 0.035, label = lab),
      size = 1.35,
      family = "Arial",
      colour = "#222222",
      vjust = 0
    ) +
    geom_polygon(
      data = gene_bar_poly,
      aes(x = x, y = y, group = id, fill = I(fill)),
      colour = NA
    ) +
    geom_text(
      data = lab_in,
      aes(x = mid, y = y, label = name),
      size = 1.35,
      family = "Arial",
      fontface = "bold",
      colour = "#FFFFFF",
      vjust = 0.5
    ) +
    geom_text(
      data = lab_below,
      aes(x = lab_x, y = y, label = name, hjust = lab_hjust, colour = I(fill)),
      size = 1.15,
      family = "Arial",
      fontface = "bold",
      vjust = 1
    ) +
    x_scale +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0), breaks = NULL) +
    coord_cartesian(xlim = XLIM, ylim = c(0, 1), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_qc() +
    hide_x +
    strip_y +
    theme(
      plot.margin = shared_margin,
      legend.position = "none"
    )
}

plot_stop <- function(track, ylab, show_legend = TRUE, label_covary = FALSE, show_covary = TRUE, cov_data = cov_bands_plus) {
  tp <- track %>%
    mutate(
      y_draw = pmin(pmax(.data$y, 0), Y_MAX),
      y0 = REF_LEVEL,
      y1 = ifelse(is.finite(.data$y_draw), .data$y_draw, NA_real_)
    )
  p <- ggplot(tp)
  if (isTRUE(show_covary)) {
    p <- p +
      geom_rect(
        data = cov_data,
        aes(xmin = x0, xmax = x1, ymin = 0, ymax = Y_MAX, fill = strength),
        colour = NA,
        alpha = 0.32,
        inherit.aes = FALSE
      )
  }
  p <- p +
    junc +
    geom_rect(
      data = filter(tp, below),
      aes(xmin = x0, xmax = x1, ymin = pmin(y0, y1), ymax = pmax(y0, y1)),
      fill = COL_BELOW,
      colour = NA,
      alpha = 0.82
    ) +
    geom_rect(
      data = filter(tp, above),
      aes(xmin = x0, xmax = x1, ymin = pmin(y0, y1), ymax = pmax(y0, y1)),
      fill = COL_ABOVE,
      colour = NA,
      alpha = 0.82
    ) +
    geom_hline(yintercept = REF_LEVEL, colour = COL_REF, linewidth = 0.28) +
    left_spine(0, Y_MAX) +
    left_ticks(c(0, 1, 2))
  if (isTRUE(show_covary)) {
    p <- p + scale_fill_manual(values = COL_COV, name = "Covariation", drop = FALSE)
  }
  p <- p +
    x_scale +
    scale_y_continuous(breaks = NULL, limits = c(0, Y_MAX), expand = c(0, 0)) +
    coord_cartesian(xlim = XLIM, ylim = c(0, Y_MAX), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_qc() +
    hide_x +
    strip_y +
    theme(
      plot.margin = shared_margin,
      legend.position = if (show_legend) "right" else "none"
    )
  if (isTRUE(label_covary)) {
    p <- p + geom_text(
      data = cov_data,
      aes(x = mid, y = Y_MAX * 0.90, label = cov_n),
      inherit.aes = FALSE,
      size = 2.05,
      family = "Arial",
      fontface = "bold",
      colour = "#1A1A1A",
      vjust = 0.5
    )
  }
  p
}

plot_corr <- function() {
  hv <- filter(corr_vivo_vitro, is.finite(.data$r)) %>%
    mutate(series = CORR_LAB[1])
  pm <- filter(corr_vero_pm, is.finite(.data$r)) %>%
    mutate(series = CORR_LAB[2])
  ggplot() +
    junc +
    geom_hline(yintercept = 0, colour = "#444444", linewidth = 0.28) +
    geom_line(
      data = bind_rows(hv, pm),
      aes(x = mid, y = r, colour = series, group = series),
      linewidth = 0.32,
      inherit.aes = FALSE
    ) +
    scale_colour_manual(values = COL_CORR, name = "reactivity correlation", guide = "none") +
    left_spine(-1, 1) +
    left_ticks(c(-1, 0, 1)) +
    x_scale +
    scale_y_continuous(breaks = NULL, limits = c(-1, 1), expand = c(0, 0)) +
    coord_cartesian(xlim = XLIM, ylim = c(-1, 1), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_qc() +
    hide_x +
    strip_y +
    theme(
      plot.margin = shared_margin,
      legend.position = "none"
    )
}

plot_delta <- function() {
  ggplot() +
    geom_rect(
      data = all4,
      aes(xmin = g_start, xmax = g_end, ymin = -1, ymax = 1, fill = "4 Conditions"),
      colour = NA,
      alpha = 0.38
    ) +
    scale_fill_manual(
      values = COL_PAT,
      name = "Consistent structures",
      breaks = PAT_LAB,
      guide = guide_legend(order = 1, keywidth = unit(2.4, "mm"), keyheight = unit(2.2, "mm"))
    ) +
    junc +
    geom_hline(yintercept = 0, colour = "#444444", linewidth = 0.28) +
    geom_segment(
      data = filter(delta_win, fill_side != "n.s."),
      aes(x = Nuc, xend = Nuc, y = 0, yend = delta, colour = fill_side),
      linewidth = 0.32,
      lineend = "butt"
    ) +
    left_spine(-1, 1) +
    left_ticks(c(-1, 0, 1)) +
    scale_colour_manual(
      values = COL_DELTA,
      breaks = c("vivo higher", "vitro higher"),
      name = "\u0394SHAPE",
      guide = "none"
    ) +
    x_scale +
    scale_y_continuous(breaks = NULL, limits = c(-1, 1), expand = c(0, 0)) +
    coord_cartesian(xlim = XLIM, ylim = c(-1, 1), expand = FALSE, clip = "off") +
    labs(x = "Genomic position (nt)", y = NULL) +
    theme_qc() +
    strip_y +
    theme(
      plot.margin = margin(0.8, RIGHT_MM, 3.6, LEFT_MM, unit = "mm"),
      legend.position = "right",
      legend.box = "vertical"
    )
}

p_gene <- plot_gene()
p_plus_vivo <- plot_stop(
  plus_vivo_ic,
  "Huh7 vivo (+)",
  show_legend = TRUE,
  label_covary = TRUE,
  cov_data = cov_bands_plus
)
p_plus_vitro <- plot_stop(
  plus_vitro_ic,
  "Huh7 vitro (+)",
  show_legend = FALSE,
  label_covary = FALSE,
  show_covary = FALSE
)
p_minus_vivo <- plot_stop(
  minus_vivo_ic,
  "Vero vivo (-)",
  show_legend = FALSE,
  label_covary = FALSE,
  show_covary = FALSE
)
p_corr <- plot_corr()
p_delta <- plot_delta()
hide_leg <- theme(legend.position = "none")

fig_tracks <- row_track("Genome organization", p_gene + hide_leg, tag = "a") /
  row_track(
    "",
    p_plus_vivo + hide_leg,
    pieces = list(c("Huh7.5.1 ", "plain"), c("in vivo", "italic"), c(" (+)", "plain"))
  ) /
  row_track(
    "",
    p_plus_vitro + hide_leg,
    pieces = list(c("Huh7.5.1 ", "plain"), c("in vitro", "italic"), c(" (+)", "plain"))
  ) /
  row_track(
    "",
    p_minus_vivo + hide_leg,
    pieces = list(c("Vero E6 ", "plain"), c("in vivo", "italic"), c(" (\u2212)", "plain"))
  ) /
  row_track("Correlation", p_corr + hide_leg) /
  row_track("\u0394SHAPE", p_delta + hide_leg) +
  plot_layout(heights = c(0.48, 0.33, 0.33, 0.33, 0.33, 0.33), guides = "keep")

leg_theme <- theme(
  legend.position = "right",
  legend.justification = c(0, 1),
  legend.margin = margin(0, 0, 0, 0),
  legend.box.margin = margin(0, 0, 0, 0),
  legend.key.size = unit(1.6, "mm"),
  legend.spacing.y = unit(0.05, "mm"),
  legend.title = element_text(size = 5.6, family = "Arial", colour = "black", margin = margin(0, 0, 0.2, 0)),
  legend.text = element_text(size = 5.0, family = "Arial", colour = "black")
)
leg_cov <- {
  breaks <- names(COL_COV)
  df <- data.frame(x = seq_along(breaks), y = 1, k = factor(breaks, levels = breaks))
  cowplot::get_legend(
    ggplot(df, aes(x = x, y = y, fill = k)) +
      geom_col() +
      scale_fill_manual(values = COL_COV, name = "Conserved structures", breaks = breaks, drop = FALSE) +
      theme_qc() +
      leg_theme
  )
}
leg_pat <- {
  cowplot::get_legend(
    ggplot(data.frame(x = 1, y = 1, k = factor(PAT_LAB, levels = PAT_LAB)), aes(x = x, y = y, fill = k)) +
      geom_col() +
      scale_fill_manual(values = COL_PAT, name = "Consistent structures", drop = FALSE) +
      theme_qc() +
      leg_theme
  )
}
leg_corr <- {
  item_size <- 4.6
  arial_mm <- function(label, italic) {
    systemfonts::string_width(
      label, family = "Arial", italic = italic, size = item_size
    ) * 25.4 / 72
  }
  line_key <- function(col, y_mm) {
    grid::segmentsGrob(
      x0 = grid::unit(0.15, "mm"),
      x1 = grid::unit(3.3, "mm"),
      y0 = grid::unit(y_mm, "mm"),
      y1 = grid::unit(y_mm, "mm"),
      gp = grid::gpar(col = col, lwd = 1.05, lineend = "butt")
    )
  }
  phrase <- function(bits, y_mm) {
    x <- 3.8
    grobs <- vector("list", length(bits))
    for (i in seq_along(bits)) {
      grobs[[i]] <- grid::textGrob(
        bits[[i]][[1]],
        x = grid::unit(x, "mm"),
        y = grid::unit(y_mm, "mm"),
        hjust = 0,
        vjust = 0.5,
        gp = grid::gpar(
          fontfamily = "Arial",
          fontface = bits[[i]][[2]],
          fontsize = item_size,
          col = "#222222"
        )
      )
      x <- x + arial_mm(bits[[i]][[1]], identical(bits[[i]][[2]], "italic"))
    }
    grobs
  }
  kids <- c(
    list(
      grid::textGrob(
        "Reactivity correlation",
        x = 0, y = 1, hjust = 0, vjust = 1,
        gp = grid::gpar(fontfamily = "Arial", fontface = "plain", fontsize = 5.6, col = "#222222")
      ),
      line_key("#222222", 3.5),
      line_key("#1B6B4A", 1.3)
    ),
    phrase(list(
      c("r (Huh7 + ", "plain"),
      c("in vivo", "italic"),
      c(" vs ", "plain"),
      c("in vitro", "italic"),
      c(")", "plain")
    ), 3.5),
    phrase(list(c("r (Vero + vs \u2212)", "plain")), 1.3)
  )
  grid::gTree(
    children = do.call(grid::gList, kids),
    vp = grid::viewport(
      x = 0, y = 1, just = c("left", "top"),
      width = grid::unit(34, "mm"),
      height = grid::unit(8.4, "mm")
    )
  )
}
# Squares stay the Fig2 delta keys. Title uses Greek delta; in vivo / in vitro are italic.
leg_dsh <- {
  arial_mm <- function(label, italic) {
    systemfonts::string_width(label, family = "Arial", italic = italic, size = 5.0) * 25.4 / 72
  }
  vivo_x <- 2.2 + arial_mm("in vivo", TRUE)
  vitro_x <- 2.2 + arial_mm("in vitro", TRUE)
  grid::gTree(
    children = grid::gList(
      grid::textGrob(
        "\u0394SHAPE",
        x = 0, y = 1, hjust = 0, vjust = 1,
        gp = grid::gpar(fontfamily = "Arial", fontface = "plain", fontsize = 5.6, col = "#222222")
      ),
      grid::rectGrob(
        x = grid::unit(0.1, "mm"), y = grid::unit(4.2, "mm"),
        width = grid::unit(1.6, "mm"), height = grid::unit(1.6, "mm"),
        hjust = 0, vjust = 0.5, gp = grid::gpar(fill = unname(COL_DELTA["vivo higher"]), col = NA)
      ),
      grid::rectGrob(
        x = grid::unit(0.1, "mm"), y = grid::unit(1.6, "mm"),
        width = grid::unit(1.6, "mm"), height = grid::unit(1.6, "mm"),
        hjust = 0, vjust = 0.5, gp = grid::gpar(fill = unname(COL_DELTA["vitro higher"]), col = NA)
      ),
      grid::textGrob(
        "in vivo", x = grid::unit(2.2, "mm"), y = grid::unit(4.2, "mm"),
        hjust = 0, vjust = 0.5,
        gp = grid::gpar(fontfamily = "Arial", fontface = "italic", fontsize = 5.0, col = "#222222")
      ),
      grid::textGrob(
        " higher", x = grid::unit(vivo_x, "mm"), y = grid::unit(4.2, "mm"),
        hjust = 0, vjust = 0.5,
        gp = grid::gpar(fontfamily = "Arial", fontface = "plain", fontsize = 5.0, col = "#222222")
      ),
      grid::textGrob(
        "in vitro", x = grid::unit(2.2, "mm"), y = grid::unit(1.6, "mm"),
        hjust = 0, vjust = 0.5,
        gp = grid::gpar(fontfamily = "Arial", fontface = "italic", fontsize = 5.0, col = "#222222")
      ),
      grid::textGrob(
        " higher", x = grid::unit(vitro_x, "mm"), y = grid::unit(1.6, "mm"),
        hjust = 0, vjust = 0.5,
        gp = grid::gpar(fontfamily = "Arial", fontface = "plain", fontsize = 5.0, col = "#222222")
      )
    ),
    vp = grid::viewport(
      x = 0, y = 1, just = c("left", "top"),
      width = grid::unit(24, "mm"), height = grid::unit(7.2, "mm")
    )
  )
}

# Centers are fractions from the top of the six-row stack
# (gene 0.48, then five tracks at 0.33). Data tracks only:
# 1 Huh7 vivo, 4 correlation, 5 delta. Pairing sits on the 4-5 boundary.
fig2a_leg_items <- list(
  list(grob = leg_cov, center = 0.303),
  list(grob = leg_corr, center = 0.728),
  list(grob = leg_pat, center = 0.845),
  list(grob = leg_dsh, center = 0.915)
)
fig2a_leg_grob <- grid::grob(items = fig2a_leg_items, cl = "fig2a_legs")
drawDetails.fig2a_legs <- function(x, recording) {
  panel_h <- grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  for (item in x$items) {
    g <- item$grob
    h_mm <- grid::convertHeight(grid::grobHeight(g), "mm", valueOnly = TRUE)
    w_mm <- grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE)
    if (!is.finite(h_mm) || h_mm < 1) {
      h_mm <- 8
    }
    if (!is.finite(w_mm) || w_mm < 1) {
      w_mm <- 24
    }
    y_mm <- panel_h * (1 - item$center) - h_mm / 2
    grid::pushViewport(grid::viewport(
      x = grid::unit(0, "npc"),
      y = grid::unit(y_mm, "mm"),
      width = grid::unit(w_mm, "mm"),
      height = grid::unit(h_mm, "mm"),
      just = c(0, 0)
    ))
    grid::grid.draw(g)
    grid::popViewport()
  }
}
fig2a_leg_side <- ggplot() +
  annotation_custom(fig2a_leg_grob) +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))

fig <- plot_grid(
  fig_tracks,
  fig2a_leg_side,
  nrow = 1,
  rel_widths = c(1, 0.20)
)

# Gene + 5 data tracks (two Huh7 plus, Vero minus, corr, delta).
if (!exists("COMPOSE_ONLY") || !isTRUE(COMPOSE_ONLY)) {
  save_pub(fig, "fig_ebov_huh7_vivo_panel_a_tracks", width_mm = 183, height_mm = 68)
  message("Wrote panel a tracks to ", figs_dir)
}
