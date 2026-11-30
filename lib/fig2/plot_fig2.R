#!/usr/bin/env Rscript
# Figure 2 and Figure S2 composite.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(ggtext)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Cannot resolve script path from --file")
}
cell_root <- .ebov_cell_root()
figs_dir <- file.path(cell_root, "figs")
tabs_dir <- file.path(cell_root, "tables")

FIG2_COMPOSITE_CAPTURE <- TRUE
fig2_rnaforester <- file.path(.ebov_data_here, "tables_rnaforester")
Sys.setenv(
  FIG2_FORESTER_TSV = file.path(fig2_rnaforester, "vero_vivo_rnaforester_by_scale.tsv"),
  FIG2_FORESTER_WILCOX = file.path(fig2_rnaforester, "vero_vivo_rnaforester_pairwise_wilcox.tsv"),
  FIG2_SHAPE_VS_NOSHAPE = file.path(fig2_rnaforester, "vero_tss_tts_shape_vs_noshape.tsv"),
  FIG2_SHAPE_VS_NOSHAPE_WILCOX = file.path(fig2_rnaforester, "vero_tss_tts_shape_vs_noshape_wilcox.tsv"),
  FIG2_NOSHAPE_TSV = file.path(fig2_rnaforester, "vero_noshape_rnaforester_by_scale.tsv"),
  FIG2_AUC_DOTS = "folds",
  FIG2_AUC_TSV = file.path(fig2_rnaforester, "maxexpect_auc.tsv"),
  FIG2_S2_STEM = "fig_ebov_figS2"
)
source(.ebov_script("plot_fig2_strand_ss.R"), local = FALSE)

col_pos <- "#2F6DB3"
col_neg <- "#C23B32"
strand_cols <- c("positive-sense" = col_pos, "negative-sense" = col_neg)
# Panel c: Vero E6 only. Huh7.5.1 in vivo (−) is excluded from later structure
# work (early-infection NP), so its |ΔSHAPE| is not shown beside Vero here.
cell_levels <- c("Vero E6")
strand_levels <- c("positive-sense", "negative-sense")

abs_df <- read_tsv(file.path(tabs_dir, "deltaSHAPE_abs_long.tsv"), show_col_types = FALSE) %>%
  filter(.data$cell == "Vero E6") %>%
  mutate(
    cell = factor(.data$cell, levels = cell_levels),
    strand = factor(.data$strand, levels = strand_levels)
  )
abs_test <- abs_df %>%
  group_by(.data$cell) %>%
  rstatix::wilcox_test(abs_delta ~ strand, exact = FALSE) %>%
  mutate(
    star = dplyr::case_when(
      .data$p <= 1e-4 ~ "****",
      .data$p <= 1e-3 ~ "***",
      .data$p <= 1e-2 ~ "**",
      .data$p <= 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    cell = factor(.data$cell, levels = cell_levels)
  )
message(abs_test)
bracket_y <- 1.05
brackets <- abs_test %>%
  transmute(
    cell = .data$cell,
    xmin = 1,
    xmax = 2,
    y = bracket_y,
    star = .data$star
  )

fig_c_dist <- ggplot(abs_df, aes(x = .data$strand, y = .data$abs_delta, fill = .data$strand)) +
  geom_violin(linewidth = 0.15, colour = "black", scale = "width", width = 0.55) +
  geom_boxplot(
    width = 0.10,
    outlier.shape = NA,
    fill = "white",
    colour = "black",
    linewidth = 0.15
  ) +
  geom_segment(
    data = brackets,
    aes(x = .data$xmin, xend = .data$xmax, y = .data$y, yend = .data$y),
    inherit.aes = FALSE,
    linewidth = 0.25,
    colour = "black"
  ) +
  geom_segment(
    data = brackets,
    aes(x = .data$xmin, xend = .data$xmin, y = .data$y - 0.035, yend = .data$y),
    inherit.aes = FALSE,
    linewidth = 0.25,
    colour = "black"
  ) +
  geom_segment(
    data = brackets,
    aes(x = .data$xmax, xend = .data$xmax, y = .data$y - 0.035, yend = .data$y),
    inherit.aes = FALSE,
    linewidth = 0.25,
    colour = "black"
  ) +
  geom_text(
    data = brackets,
    aes(x = (.data$xmin + .data$xmax) / 2, y = .data$y + 0.012, label = .data$star),
    inherit.aes = FALSE,
    vjust = 0,
    size = 1.8,
    family = "Arial",
    colour = "black"
  ) +
  scale_fill_manual(values = strand_cols, guide = "none") +
  scale_x_discrete(labels = c("positive-sense" = "positive", "negative-sense" = "negative")) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(ylim = c(0, 1.18)) +
  labs(
    x = NULL,
    y = "|\u0394SHAPE|"
  ) +
  theme_qc(base_size = 5.6) +
  theme(
    axis.title.y = element_text(size = 5.2, family = "Arial", colour = "black"),
    axis.text.x = element_text(
      size = 4.0, family = "Arial", angle = 55, hjust = 1, vjust = 1
    ),
    plot.margin = margin(0.6, 0.4, 0.2, 0.2)
  )

fig_c_new <- ggdraw() +
  draw_plot(fig_c_dist, x = 0, y = 0.05, width = 1, height = 0.90) +
  draw_label("c", x = 0.01, y = 0.98, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial")

cov_df <- s2_env$track %>%
  filter(.data$condition == "in vivo") %>%
  mutate(
    cell = factor(
      .data$cell,
      levels = c("Huh7.5.1", "Vero"),
      labels = c("Huh7.5.1", "Vero E6")
    )
  )
fig_2b <- ggplot(cov_df, aes(x = .data$bin_mid, y = .data$N_BD_mean, colour = .data$strand)) +
  geom_line(linewidth = 0.28) +
  scale_y_log10(
    breaks = c(1e3, 1e4, 1e5),
    labels = scales::trans_format("log10", scales::math_format(10^.x))
  ) +
  scale_colour_manual(
    values = c(plus = col_pos, minus = col_neg),
    labels = c(plus = "positive-sense", minus = "negative-sense"),
    name = NULL
  ) +
  scale_x_continuous(
    breaks = c(0, 5000, 10000, 15000),
    expand = expansion(mult = 0.01)
  ) +
  facet_grid(cell ~ ., scales = "free_y") +
  labs(
    x = "Genomic position (nt)",
    y = "Mean depth / 50 nt"
  ) +
  theme_qc(base_size = 5.4) +
  theme(
    plot.title = element_blank(),
    strip.text.y = element_text(size = 4.4, face = "plain", family = "Arial", angle = -90, hjust = 0.5),
    strip.background = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.text = element_text(size = 4.8, family = "Arial"),
    legend.key.width = unit(4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    panel.spacing.y = unit(0.8, "mm"),
    axis.text = element_text(size = 4.6, family = "Arial"),
    plot.margin = margin(0.4, 0.6, 0.4, 0.4)
  )
fig_2b <- plot_grid(
  fig_2b,
  labels = "b",
  label_size = 8,
  label_fontfamily = "Arial",
  label_fontface = "bold"
)

# Same wording as Figure S2. Centered on the three icSHAPE tracks, not the gene bar.
drawDetails.fig2_react_ylab <- function(x, recording) {
  panel_h <- grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  width_mm <- systemfonts::string_width(x$label, family = "Arial", size = x$size) * 25.4 / 72
  grid::grid.text(
    x$label,
    x = 0.5,
    y = grid::unit((panel_h - width_mm) / 2, "mm"),
    hjust = 0,
    vjust = 0.5,
    rot = 90,
    gp = grid::gpar(fontfamily = "Arial", fontface = "plain", fontsize = x$size, col = "#222222")
  )
}
fig2_react_ylab <- ggplot() +
  annotation_custom(grid::grob(
    label = "icSHAPE reactivity score / median",
    size = 6.0,
    cl = "fig2_react_ylab"
  )) +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0))
fig_a_block <- plot_grid(
  plot_grid(
    plot_grid(
      plot_spacer(),
      fig2_react_ylab,
      plot_spacer(),
      ncol = 1,
      rel_heights = c(0.48, 0.99, 0.66)
    ),
    fig_tracks,
    nrow = 1,
    rel_widths = c(0.048, 1)
  ),
  fig2a_leg_side,
  nrow = 1,
  rel_widths = c(1, 0.20)
)

fig2 <- plot_grid(
  fig_a_block,
  plot_grid(
    fig_2b,
    fig_c_new,
    fig_e,
    fig_d_block,
    fig_f_block,
    plot_spacer(),
    nrow = 1,
    # c is Vero-only (two violins); leftover goes to the trailing spacer.
    rel_widths = c(0.216, 0.095, 0.16, 0.14, 0.14, 0.249)
  ),
  ncol = 1,
  rel_heights = c(88, 28.8)
)
# Do not overwrite Figure2_final (pre-cov3 export).
fig2_stem <- Sys.getenv("FIG2_OUT_STEM", unset = "Figure2_cov3")
save_pub(fig2, fig2_stem, width_mm = 183, height_mm = 116.8)
# extrafont pdf() drops Greek delta. cairo keeps Arial for Latin, italic, and delta.
fig2_pdf <- file.path(figs_dir, paste0(fig2_stem, ".pdf"))
grDevices::cairo_pdf(fig2_pdf, width = 183 / 25.4, height = 116.8 / 25.4, family = "Arial")
print(fig2)
dev.off()
fixer <- Find(
  file.exists,
  c(
    file.path(Sys.getenv("EBOV_LIB_DIR", ""), "fix_pdf_text_spacing.py"),
    file.path(cell_root, "scripts/fix_pdf_text_spacing.py")
  )
)
if (!is.null(fixer)) {
  system2("python3", c(fixer, fig2_pdf))
}
if (Sys.getenv("FIG2_SKIP_S2", unset = "0") == "1") {
  message("Skipped Figure S2. Figure 2 written to ", fig2_pdf)
  quit(save = "no", status = 0)
}

# Nucleotide deltaSHAPE, displayed as 2-nt histogram bars (same binning as Figure 2a).
# Y range is -1 to 1 so nucleotide values that reach +/-1 are not clipped.
bin_delta_track <- function(vivo_y, vitro_y) {
  delta <- vivo_y - vitro_y
  bsize <- as.integer(ceiling(GENOME_LEN / 12000))
  tibble::tibble(
    pos = seq_len(GENOME_LEN),
    delta = delta,
    bin = as.integer(ceiling(seq_len(GENOME_LEN) / bsize))
  ) %>%
    group_by(.data$bin) %>%
    summarise(
      x0 = min(.data$pos) - 1L,
      x1 = max(.data$pos),
      delta = if (any(is.finite(.data$delta))) mean(.data$delta[is.finite(.data$delta)]) else NA_real_,
      .groups = "drop"
    ) %>%
    filter(is.finite(.data$delta), .data$delta != 0) %>%
    mutate(side = ifelse(.data$delta > 0, "vivo higher", "vitro higher"))
}

pipe_root <- file.path(.ebov_data_here, "shape_out")
delta_specs <- list(
  list("Huh7.5.1<br>positive-sense", "huh7_ebola_invivo_plus_w20.out", "huh7_ebola_invitro_plus_w20.out", FALSE),
  list("Huh7.5.1<br>negative-sense", "huh7_ebola_invivo_minus_w20.out", "huh7_ebola_invitro_minus_w20.out", TRUE),
  list("Vero E6<br>positive-sense", "vero_ebola_invivo_plus_w20.out", "vero_ebola_invitro_plus_w20.out", FALSE),
  list("Vero E6<br>negative-sense", "vero_ebola_invivo_minus_w20.out", "vero_ebola_invitro_minus_w20.out", TRUE)
)
delta_bins <- lapply(delta_specs, function(spec) {
  bin_delta_track(
    parse_icshape_out(file.path(pipe_root, spec[[2]]), reverse = spec[[4]]),
    parse_icshape_out(file.path(pipe_root, spec[[3]]), reverse = spec[[4]])
  )
})

plot_delta_bars <- function(bins, show_x = FALSE) {
  p <- ggplot() +
    junc +
    geom_hline(yintercept = 0, colour = "#444444", linewidth = 0.28) +
    geom_rect(
      data = bins,
      aes(
        xmin = .data$x0,
        xmax = .data$x1,
        ymin = pmin(0, .data$delta),
        ymax = pmax(0, .data$delta),
        fill = .data$side
      ),
      colour = NA
    ) +
    scale_fill_manual(
      values = COL_DELTA,
      breaks = c("vivo higher", "vitro higher"),
      drop = FALSE,
      guide = "none"
    ) +
    left_spine(-1, 1) +
    left_ticks(c(-1, 0, 1)) +
    x_scale +
    scale_y_continuous(breaks = NULL, limits = c(-1, 1), expand = c(0, 0)) +
    coord_cartesian(xlim = XLIM, ylim = c(-1, 1), expand = FALSE, clip = "off") +
    labs(x = if (show_x) "Genomic position (nt)" else NULL, y = NULL) +
    theme_qc() +
    strip_y +
    theme(
      plot.margin = if (show_x) margin(0.8, RIGHT_MM, 3.6, LEFT_MM, unit = "mm") else shared_margin,
      legend.position = "none"
    )
  if (!show_x) {
    p <- p + hide_x
  }
  p
}

track_lab_s2 <- function(txt, tag = NULL) {
  ggplot() +
    ggtext::geom_richtext(
      data = data.frame(x = 1, y = 0.5, label = txt),
      aes(x = .data$x, y = .data$y, label = .data$label),
      hjust = 1,
      vjust = 0.5,
      size = 2.15,
      family = "Arial",
      fill = NA,
      label.colour = NA,
      label.padding = grid::unit(0, "pt"),
      label.margin = grid::unit(0, "pt")
    ) +
    coord_cartesian(xlim = c(-0.15, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    labs(tag = tag) +
    theme_void() +
    theme(
      plot.tag = element_text(size = 8, face = "bold", family = "Arial"),
      plot.margin = margin(0, 1.4, 0, 0.4)
    )
}
pct_lab <- function(txt) {
  ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0.5,
      label = txt,
      hjust = 0,
      vjust = 0.5,
      size = 2.15,
      family = "Arial",
      colour = "black"
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(0, 0.4, 0, 0.8))
}
pct_head <- function(txt) {
  ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0.08,
      label = txt,
      hjust = 0,
      vjust = 0,
      size = 2.05,
      family = "Arial",
      colour = "black",
      lineheight = 0.92
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 0.4, 0, 0.8))
}
row_delta <- function(lab_txt, p, right = NULL, tag = NULL) {
  if (is.null(right)) right <- plot_spacer()
  track_lab_s2(lab_txt, tag = tag) + p + right +
    plot_layout(widths = c(0.26, 1, 0.28))
}
# Arial only. ggtext and the extrafont pdf device both drop Greek delta
# or fall back to another font and tighten the Latin spacing.
arial_width_mm <- function(label, face, size) {
  systemfonts::string_width(
    label,
    family = "Arial",
    italic = identical(face, "italic"),
    size = size
  ) * 25.4 / 72
}
# Horizontal run. Widths come from Arial itself, not the PDF device.
arial_line <- function(pieces, size = 6.0) {
  widths <- vapply(pieces, function(p) arial_width_mm(p[[1]], p[[2]], size), numeric(1))
  grobs <- vector("list", length(pieces))
  x <- 0
  for (i in seq_along(pieces)) {
    grobs[[i]] <- grid::textGrob(
      pieces[[i]][[1]],
      x = grid::unit(x, "mm"), y = 0.5, hjust = 0, vjust = 0.5,
      gp = grid::gpar(
        fontfamily = "Arial", fontface = pieces[[i]][[2]],
        fontsize = size, col = "#222222"
      )
    )
    x <- x + widths[i]
  }
  grid::gTree(
    children = do.call(grid::gList, grobs),
    vp = grid::viewport(
      width = grid::unit(sum(widths), "mm"),
      height = grid::unit(size * 0.45, "mm")
    )
  )
}
delta_legend_grob <- function() {
  phrase <- function(word, y_mm) {
    gt <- arial_line(list(c(word, "italic"), c(" higher", "plain")), size = 5.6)
    gt$vp <- grid::viewport(
      x = grid::unit(2.5, "mm"),
      y = grid::unit(y_mm, "mm"),
      width = gt$vp$width,
      height = gt$vp$height,
      just = c(0, 0.5)
    )
    gt
  }
  key <- function(fill, y_mm) {
    grid::rectGrob(
      x = grid::unit(0.15, "mm"),
      y = grid::unit(y_mm, "mm"),
      width = grid::unit(1.7, "mm"),
      height = grid::unit(1.7, "mm"),
      hjust = 0,
      vjust = 0.5,
      gp = grid::gpar(fill = fill, col = NA)
    )
  }
  grid::gTree(
    children = grid::gList(
      grid::textGrob(
        "\u0394SHAPE",
        x = 0, y = 1, hjust = 0, vjust = 1,
        gp = grid::gpar(fontfamily = "Arial", fontface = "plain", fontsize = 6.0, col = "#222222")
      ),
      key(unname(COL_DELTA["vivo higher"]), 4.6),
      phrase("in vivo", 4.6),
      key(unname(COL_DELTA["vitro higher"]), 1.8),
      phrase("in vitro", 1.8)
    ),
    vp = grid::viewport(
      x = 0, y = 1, just = c("left", "top"),
      width = grid::unit(28, "mm"), height = grid::unit(9, "mm")
    )
  )
}
leg_s2c_cell <- wrap_elements(full = delta_legend_grob(), clip = FALSE)
fig_s2c_tracks <- row_delta(
  "Genome organization",
  plot_gene(),
  tag = "c"
) /
  row_delta(delta_specs[[1]][[1]], plot_delta_bars(delta_bins[[1]]), right = leg_s2c_cell) /
  row_delta(delta_specs[[2]][[1]], plot_delta_bars(delta_bins[[2]])) /
  row_delta(delta_specs[[3]][[1]], plot_delta_bars(delta_bins[[3]])) /
  row_delta(delta_specs[[4]][[1]], plot_delta_bars(delta_bins[[4]], show_x = TRUE)) +
  plot_layout(heights = c(0.70, 0.52, 0.52, 0.52, 0.66))

top5_path <- file.path(tabs_dir, "deltaSHAPE_remodeling_summary_top5.tsv")
if (file.exists(top5_path)) {
  top5 <- read_tsv(top5_path, show_col_types = FALSE)
}

shared_ylab <- function(pieces, size = 6.2) {
  if (is.character(pieces)) {
    pieces <- list(c(pieces, "plain"))
  }
  gt <- grid::grob(pieces = pieces, size = size, cl = "s2_ylab")
  ggplot() +
    annotation_custom(gt) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0))
}
drawDetails.s2_ylab <- function(x, recording) {
  panel_h <- grid::convertHeight(grid::unit(1, "npc"), "mm", valueOnly = TRUE)
  widths <- vapply(x$pieces, function(p) arial_width_mm(p[[1]], p[[2]], x$size), numeric(1))
  y <- (panel_h - sum(widths)) / 2
  for (i in seq_along(x$pieces)) {
    grid::grid.text(
      x$pieces[[i]][[1]],
      x = 0.5,
      y = grid::unit(y, "mm"),
      hjust = 0,
      vjust = 0.5,
      rot = 90,
      gp = grid::gpar(
        fontfamily = "Arial",
        fontface = x$pieces[[i]][[2]],
        fontsize = x$size,
        col = "#222222"
      )
    )
    y <- y + widths[i]
  }
}
# a: smoothed icSHAPE / track median (the line at 1). c: vivo minus vitro.
fig_a_s2 <- plot_grid(
  plot_grid(
    plot_spacer(),
    shared_ylab("icSHAPE reactivity score / median"),
    ncol = 1,
    rel_heights = c(0.70, 4.30)
  ),
  s2_env$fig_a,
  nrow = 1,
  rel_widths = c(0.055, 1)
)
fig_s2c <- plot_grid(
  plot_grid(
    plot_spacer(),
    shared_ylab(list(
      c("\u0394SHAPE (", "plain"),
      c("in vivo", "italic"),
      c(" \u2212 ", "plain"),
      c("in vitro", "italic"),
      c(")", "plain")
    )),
    ncol = 1,
    rel_heights = c(0.70, 2.22)
  ),
  fig_s2c_tracks,
  nrow = 1,
  rel_widths = c(0.055, 1)
)

stack_env <- new.env()
source(.ebov_script("plot_gap_leader_stack.R"), local = stack_env)
fig_s2b <- plot_grid(
  ggdraw() + draw_label(
    "b", x = 0.08, y = 0.98, hjust = 0, vjust = 1,
    size = 8, fontface = "bold", fontfamily = "Arial"
  ),
  stack_env$p,
  plot_spacer(),
  nrow = 1,
  rel_widths = c(7, 33.4, 183 - 40.4)
)

fig_s2 <- plot_grid(
  fig_a_s2,
  fig_s2b,
  fig_s2c,
  ncol = 1,
  rel_heights = c(121.7, 18, 71.1)
)
s2_stem <- Sys.getenv("FIG2_S2_STEM", unset = "fig_ebov_figS2")
save_pub(fig_s2, s2_stem, width_mm = 183, height_mm = 210.8)
# extrafont pdf() cannot encode Greek delta and substitutes another font.
# cairo writes the same Arial, including delta and italic, without that fallback.
s2_pdf <- file.path(figs_dir, paste0(s2_stem, ".pdf"))
grDevices::cairo_pdf(s2_pdf, width = 183 / 25.4, height = 210.8 / 25.4, family = "Arial")
print(fig_s2)
dev.off()
if (!is.null(fixer)) {
  system2("python3", c(fixer, s2_pdf))
}
message("Wrote ", fig2_stem, " and ", s2_stem, " to ", figs_dir)
