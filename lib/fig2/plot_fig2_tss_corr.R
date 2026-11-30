#!/usr/bin/env Rscript
# Panel c: Vero vivo TSS/TTS metagene.
# Lines follow the high-r match: plus 5'->3' vs minus 3'->5' (v_2mut reversed
# onto plus-genome). Same-direction r stays in the per-panel arrow legend.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(grid)
})

if (!exists("cell_root") || !exists("theme_qc")) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_arg) == 0) {
    stop("Cannot resolve script path from --file")
  }
  cell_root <- .ebov_cell_root()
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
        plot.margin = margin(1.2, 2, 1.2, 2)
      )
  }
}

pipe_dir <- file.path(.ebov_data_here, "shape_out")
GENOME_LEN <- 18959L
WIN_META <- 100L
SMOOTH_W <- 21L
COL_PLUS <- "#2F6DB3"
COL_MINUS <- "#C23B32"

parse_icshape_out <- function(path) {
  line <- readLines(path, n = 1L, warn = FALSE)
  fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
  y <- suppressWarnings(as.numeric(fields[-(1:3)]))
  if (length(y) != GENOME_LEN) {
    stop("icSHAPE .out length ", length(y), " != ", GENOME_LEN, ": ", path)
  }
  y
}

rolling_mean_centered <- function(y, window) {
  n <- length(y)
  if (window <= 1L || n == 0L) {
    return(y)
  }
  half <- window %/% 2L
  out <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    w <- y[max(1L, i - half):min(n, i + half)]
    w <- w[is.finite(w)]
    if (length(w) > 0) {
      out[i] <- mean(w)
    }
  }
  out
}

spearman_ok <- function(a, b) {
  keep <- is.finite(a) & is.finite(b)
  if (sum(keep) < 10L) {
    return(NA_real_)
  }
  suppressWarnings(cor(a[keep], b[keep], method = "spearman"))
}

plus <- parse_icshape_out(file.path(pipe_dir, "vero_ebola_invivo_plus_w20.out"))
minus_same <- parse_icshape_out(file.path(pipe_dir, "vero_ebola_invivo_minus_w20.out"))
minus_comp <- rev(minus_same)

genes <- tibble::tibble(
  gene = c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L"),
  tss = c(56L, 3032L, 4390L, 5900L, 8288L, 9885L, 11501L),
  tts = c(3026L, 4407L, 5894L, 8305L, 9740L, 11518L, 18282L)
)

plus_s <- rolling_mean_centered(plus, SMOOTH_W)
minus_same_s <- rolling_mean_centered(minus_same, SMOOTH_W)
minus_comp_s <- rolling_mean_centered(minus_comp, SMOOTH_W)

meta_one <- function(vec, anchors, win = WIN_META) {
  off <- seq.int(-win, win)
  rows <- lapply(anchors, function(a) {
    tibble(offset = off, y = vec[pmin(pmax(a + off, 1L), GENOME_LEN)])
  })
  bind_rows(rows, .id = "gene_i") %>%
    group_by(.data$offset) %>%
    summarise(y = mean(.data$y, na.rm = TRUE), n = sum(is.finite(.data$y)), .groups = "drop")
}

tss_plus <- meta_one(plus_s, genes$tss)
tss_same <- meta_one(minus_same_s, genes$tss)
tss_comp <- meta_one(minus_comp_s, genes$tss)
tts_plus <- meta_one(plus_s, genes$tts)
tts_same <- meta_one(minus_same_s, genes$tts)
tts_comp <- meta_one(minus_comp_s, genes$tts)

r_tss_same <- spearman_ok(tss_plus$y, tss_same$y)
r_tss_comp <- spearman_ok(tss_plus$y, tss_comp$y)
r_tts_same <- spearman_ok(tts_plus$y, tts_same$y)
r_tts_comp <- spearman_ok(tts_plus$y, tts_comp$y)

meta_long <- bind_rows(
  tss_plus %>% mutate(landmark = "TSS", strand = "Plus"),
  tss_comp %>% mutate(landmark = "TSS", strand = "Minus"),
  tts_plus %>% mutate(landmark = "TTS", strand = "Plus"),
  tts_comp %>% mutate(landmark = "TTS", strand = "Minus")
) %>%
  mutate(
    landmark = factor(.data$landmark, levels = c("TSS", "TTS")),
    strand = factor(.data$strand, levels = c("Plus", "Minus"))
  )

line_r <- tibble::tibble(
  landmark = c("TSS", "TSS", "TTS", "TTS"),
  mode = c(
    "Plus 5'->3' vs minus 3'->5'",
    "Plus 5'->3' vs minus 5'->3'",
    "Plus 5'->3' vs minus 3'->5'",
    "Plus 5'->3' vs minus 5'->3'"
  ),
  r = c(r_tss_comp, r_tss_same, r_tts_comp, r_tts_same)
)

dir.create(file.path(cell_root, "tables"), showWarnings = FALSE, recursive = TRUE)
write_tsv(meta_long, file.path(cell_root, "tables/vero_vivo_tss_tts_metagene.tsv"))
write_tsv(line_r, file.path(cell_root, "tables/vero_vivo_tss_tts_line_r.tsv"))

y_lim <- range(meta_long$y[meta_long$landmark == "TSS"], na.rm = TRUE)
y_lim <- y_lim + c(-0.03, 0.04) * diff(y_lim)

plot_meta <- function(lm, strand_legend = FALSE) {
  dat <- filter(meta_long, .data$landmark == lm)
  p <- ggplot(dat, aes(x = .data$offset, y = .data$y, colour = .data$strand)) +
    geom_vline(xintercept = 0, colour = "#888888", linewidth = 0.28, linetype = "22") +
    geom_line(linewidth = 0.42) +
    scale_colour_manual(
      values = c(Plus = COL_PLUS, Minus = COL_MINUS),
      labels = c(Plus = "positive-sense", Minus = "negative-sense"),
      name = NULL,
      guide = if (isTRUE(strand_legend)) "legend" else "none"
    ) +
    scale_x_continuous(breaks = c(-100, 0, 100), expand = expansion(mult = c(0.02, 0.04))) +
    scale_y_continuous(limits = y_lim, breaks = c(0.2, 0.3, 0.4), expand = expansion(mult = 0.02)) +
    labs(x = "Offset (nt)", y = "Mean reactivity", title = if (isTRUE(strand_legend)) NULL else lm) +
    theme_qc(base_size = 5.8) +
    theme(
      plot.title = element_text(size = 6.2, face = "bold", family = "Arial", hjust = 0.5),
      legend.position = if (isTRUE(strand_legend)) "top" else "none",
      legend.direction = "vertical",
      legend.text = element_text(size = 5.2, family = "Arial", colour = "black"),
      legend.key.width = unit(3.4, "mm"),
      legend.key.height = unit(2.0, "mm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.spacing.y = unit(0.1, "mm"),
      legend.spacing.x = unit(0.3, "mm"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      axis.title.y = element_text(size = 5.6),
      plot.margin = margin(0.2, 0.6, 0.6, 0.6)
    )
  if (isTRUE(strand_legend)) {
    p <- p + guides(colour = guide_legend(ncol = 1, override.aes = list(linewidth = 0.9)))
  }
  p
}

add_leg <- function(p, r_comp, r_same) {
  p + annotation_custom(
    grob = ggplotGrob(panel_leg(r_comp, r_same)),
    xmin = 38,
    xmax = 108,
    ymin = y_lim[1] + 0.008,
    ymax = y_lim[1] + 0.105
  )
}

fmt_r <- function(x) sprintf("r = %.2f", x)

panel_leg <- function(r_comp, r_same) {
  arr <- arrow(length = unit(0.7, "mm"), type = "closed")
  show_comp <- is.finite(r_comp) && r_comp >= 0
  show_same <- is.finite(r_same) && r_same >= 0
  p <- ggplot()
  if (show_comp) {
    p <- p +
      annotate("segment", x = 0.06, xend = 0.34, y = 0.72, yend = 0.72, colour = COL_PLUS, linewidth = 0.38, arrow = arr) +
      annotate("segment", x = 0.34, xend = 0.06, y = 0.38, yend = 0.38, colour = COL_MINUS, linewidth = 0.38, arrow = arr) +
      annotate("text", x = 0.40, y = 0.55, label = fmt_r(r_comp), hjust = 0, vjust = 0.5, size = 1.90, family = "Arial")
  }
  if (show_same) {
    p <- p +
      annotate("segment", x = 0.06, xend = 0.34, y = 0.28, yend = 0.28, colour = COL_PLUS, linewidth = 0.38, arrow = arr) +
      annotate("segment", x = 0.06, xend = 0.34, y = 0.10, yend = 0.10, colour = COL_MINUS, linewidth = 0.38, arrow = arr) +
      annotate("text", x = 0.40, y = 0.19, label = fmt_r(r_same), hjust = 0, vjust = 0.5, size = 1.90, family = "Arial")
  }
  p +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_rect(fill = NA, colour = NA))
}

if (isTRUE(get0("FIG_META_COMPACT"))) {
  tss_top <- y_lim[2] + 0.14 * diff(y_lim)
  p_tss <- plot_meta("TSS", strand_legend = TRUE) +
    scale_y_continuous(
      limits = c(y_lim[1], tss_top),
      breaks = c(0.2, 0.3, 0.4),
      expand = expansion(mult = 0.02)
    ) +
    annotate(
      "text",
      x = 0,
      y = tss_top,
      label = "TSS",
      hjust = 0.5,
      vjust = 1.15,
      size = 2.15,
      fontface = "bold",
      family = "Arial"
    ) +
    annotate(
      "text",
      x = 42,
      y = y_lim[1] + 0.02,
      label = sprintf("r = %.2f", r_tss_comp),
      hjust = 0.5,
      vjust = 0,
      size = 1.85,
      family = "Arial"
    )
} else {
  p_tss <- add_leg(plot_meta("TSS"), r_tss_comp, r_tss_same)
}

# Keep the TSS subplot at the previous single-panel size (old d was 0.55
# of the row with two 0.384-wide plots). New e block is 0.35 of the row.
if (!exists("FIG_META_TAG")) {
  FIG_META_TAG <- "e"
}
if (!exists("FIG_META_PLOT_W")) {
  FIG_META_PLOT_W <- (0.55 * 0.48 * 0.80) / 0.35
}
if (!exists("FIG_META_PLOT_H")) {
  FIG_META_PLOT_H <- 0.92 * 0.90
}
plot_h <- FIG_META_PLOT_H
x0 <- (1 - FIG_META_PLOT_W) / 2
y0 <- (1 - plot_h) / 2

fig_c <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_label(FIG_META_TAG, x = 0.004, y = 0.995, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial") +
  draw_plot(p_tss, x = x0, y = y0, width = FIG_META_PLOT_W, height = plot_h)

message(sprintf(
  "panel e Vero TSS only (plus 5'-3' vs minus 3'-5'); TSS r_comp=%.3f r_same=%.3f (neg r hidden)",
  r_tss_comp, r_tss_same
))
