# Shared Fig.2 f-j grobs (genome heatmap, UTR pie, VP35 zoom, arcs, VARNA).
# Source after wrap_tag() and gene_bar exist. Leaves fig_f_block / fig_ghi_block.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
if (!exists("cell_root") || !nzchar(cell_root)) {
  stop("plot_fig2_modules.R needs the packaged data directory")
}
if (!exists("gene_bar")) {
  stop("plot_fig2_modules.R needs gene_bar")
}
if (!exists("wrap_tag", mode = "function")) {
  wrap_tag <- function(p, tag, plot_w = 0.70, plot_x = NULL) {
    if (is.null(plot_x)) {
      plot_x <- (1 - plot_w) / 2
    }
    ggdraw() +
      theme(plot.background = element_rect(fill = "white", colour = NA)) +
      draw_plot(p, x = plot_x, y = 0, width = plot_w, height = 1) +
      draw_label(tag, x = 0.002, y = 0.995, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial")
  }
}
if (!exists("tabs_dir")) {
  tabs_dir <- file.path(cell_root, "tables")
}
if (!exists("figs_dir")) {
  figs_dir <- file.path(cell_root, "figs")
}
if (!exists("GENOME_LEN")) GENOME_LEN <- 18959L
if (!exists("COL_PLUS")) COL_PLUS <- "#2F6DB3"
if (!exists("COL_MINUS")) COL_MINUS <- "#C23B32"
if (!exists("COL_CONS")) COL_CONS <- "#2E7D32"
if (!exists("VP35_START")) VP35_START <- 3032L
if (!exists("VP35_END")) VP35_END <- 4407L
if (!exists("GENES")) {
  GENES <- tibble::tibble(
    gene = c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L"),
    tss = c(56L, 3032L, 4390L, 5900L, 8288L, 9885L, 11501L),
    tts = c(3026L, 4407L, 5894L, 8305L, 9740L, 11518L, 18282L)
  )
}
# NC_002549.1 mRNA parts (same windows as result4 UTR isoform tables).
# Overlaps: 5'UTR overwrites 3'UTR, then CDS.
if (!exists("GENE_REGIONS")) {
  GENE_REGIONS <- tibble::tibble(
    gene = c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L"),
    tss = c(56L, 3032L, 4390L, 5900L, 8288L, 9885L, 11501L),
    cds_start = c(470L, 3129L, 4479L, 6039L, 8509L, 10345L, 11581L),
    cds_end = c(2689L, 4151L, 5459L, 8068L, 9375L, 11100L, 18219L),
    tts = c(3026L, 4407L, 5894L, 8305L, 9740L, 11518L, 18282L)
  )
}
if (!exists("theme_qc", mode = "function")) {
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
        plot.background = element_rect(fill = "white", colour = NA)
      )
  }
}

scan_path <- file.path(tabs_dir, "vero_vivo_stem_colinear_scan.tsv")
mod_path <- file.path(tabs_dir, "vero_vivo_genome_conserved_modules.tsv")
helix_path <- file.path(tabs_dir, "vero_vivo_vp35_plus_minus_helices.tsv")
arc_path <- file.path(tabs_dir, "vero_vivo_vp35_plus_minus_arcs.tsv")
ss_plus <- file.path(figs_dir, "fig_ebov_vp35_ss_5p_plus.png")
ss_minus <- file.path(figs_dir, "fig_ebov_vp35_ss_5p_minus.png")
for (p in c(scan_path, mod_path, helix_path, arc_path, ss_plus, ss_minus)) {
  if (!file.exists(p)) {
    stop("Missing Fig2 f-i input: ", p)
  }
}
win_levels <- as.character(2L * seq(10L, 150L, 10L) + 1L)
scan_long <- read_tsv(scan_path, show_col_types = FALSE) %>%
  tidyr::pivot_longer(
    cols = -"pos",
    names_to = "flank",
    values_to = "score"
  ) %>%
  mutate(
    flank = as.integer(sub("^flank_", "", .data$flank)),
    win = factor(as.character(2L * .data$flank + 1L), levels = win_levels)
  )
mods <- read_tsv(mod_path, show_col_types = FALSE) %>%
  mutate(mid = as.numeric(.data$mid))
region_mask <- rep("other", GENOME_LEN)
fill_mask <- function(mask, start, end, lab) {
  ok <- start <= end & start >= 1L & end <= length(mask)
  if (!isTRUE(ok)) {
    return(mask)
  }
  mask[start:end] <- lab
  mask
}
for (i in seq_len(nrow(GENE_REGIONS))) {
  region_mask <- fill_mask(
    region_mask,
    GENE_REGIONS$cds_start[i],
    GENE_REGIONS$cds_end[i],
    "CDS"
  )
}
for (i in seq_len(nrow(GENE_REGIONS))) {
  region_mask <- fill_mask(
    region_mask,
    GENE_REGIONS$cds_end[i] + 1L,
    GENE_REGIONS$tts[i],
    "3UTR"
  )
}
for (i in seq_len(nrow(GENE_REGIONS))) {
  region_mask <- fill_mask(
    region_mask,
    GENE_REGIONS$tss[i],
    GENE_REGIONS$cds_start[i] - 1L,
    "5UTR"
  )
}
mods <- mods %>%
  mutate(
    mid_nt = pmax(1L, pmin(GENOME_LEN, as.integer(round(.data$mid)))),
    region = region_mask[.data$mid_nt]
  )
len_region <- c(
  `5UTR` = sum(region_mask == "5UTR"),
  CDS = sum(region_mask == "CDS"),
  `3UTR` = sum(region_mask == "3UTR")
)
n_region <- c(
  `5UTR` = sum(mods$region == "5UTR"),
  CDS = sum(mods$region == "CDS"),
  `3UTR` = sum(mods$region == "3UTR")
)
per_kb <- 1000 * n_region / len_region
pie_prop <- per_kb / sum(per_kb)
pie_df <- tibble::tibble(
  region = factor(c("5' UTR", "CDS", "3' UTR"), levels = c("5' UTR", "CDS", "3' UTR")),
  key = c("5UTR", "CDS", "3UTR"),
  n = unname(n_region[c("5UTR", "CDS", "3UTR")]),
  length_nt = unname(len_region[c("5UTR", "CDS", "3UTR")]),
  per_kb = unname(per_kb[c("5UTR", "CDS", "3UTR")]),
  prop_raw = .data$n / sum(.data$n),
  prop = unname(pie_prop[c("5UTR", "CDS", "3UTR")])
)
readr::write_tsv(pie_df, file.path(tabs_dir, "fig_mod_utr_pie.tsv"))
col_region <- c("5' UTR" = COL_CONS, CDS = "#B0B0B0", "3' UTR" = "#6B9AC4")
fig_pie_gg <- ggplot(pie_df, aes(x = 1, y = .data$prop, fill = .data$region)) +
  geom_col(width = 1, colour = "white", linewidth = 0.28) +
  geom_text(
    aes(label = sprintf("%.0f%%", 100 * .data$prop)),
    position = position_stack(vjust = 0.5),
    colour = "white",
    size = 1.90,
    family = "Arial",
    fontface = "bold"
  ) +
  coord_polar(theta = "y", start = -pi / 2) +
  scale_fill_manual(values = col_region, guide = "none") +
  theme_void() +
  theme(plot.margin = margin(0, 0, 0, 0, unit = "mm"))
# Slice layout: 5'UTR bottom, CDS right, 3'UTR upper-left.
fig_pie_core <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_plot(fig_pie_gg, x = 0.16, y = 0.18, width = 0.68, height = 0.65) +
  draw_label("5' UTR", x = 0.50, y = 0.10, hjust = 0.5, vjust = 0.5, size = 5.2, fontfamily = "Arial", colour = "black") +
  draw_label("CDS", x = 0.88, y = 0.56, hjust = 0.5, vjust = 0.5, size = 5.2, fontfamily = "Arial", colour = "black") +
  draw_label("3' UTR", x = 0.12, y = 0.70, hjust = 0.5, vjust = 0.5, size = 5.2, fontfamily = "Arial", colour = "black")
vp35_mods <- dplyr::filter(mods, .data$left <= VP35_END, .data$right >= VP35_START)
g_x_breaks <- seq(0, 15000, 5000)
g_win_breaks <- c("21", "101", "201", "301")
g_gene_lab <- dplyr::filter(gene_bar, .data$name %in% GENES$gene)
if (!exists("ZOOM_BOXES")) {
  ZOOM_BOXES <- tibble::tibble(xmin = VP35_START, xmax = VP35_END, label = "VP35")
}
zoom_lab <- dplyr::filter(ZOOM_BOXES, !is.na(.data$label), nzchar(.data$label), .data$xmax - .data$xmin > 800)
blank_x <- theme(
  axis.text.x = element_blank(),
  axis.ticks.x = element_blank(),
  axis.line.x = element_blank()
)
fig_g_genes <- ggplot(gene_bar) +
  geom_rect(
    aes(xmin = .data$x0, xmax = .data$x1, ymin = 0.10, ymax = 0.90, fill = .data$fill),
    colour = "white",
    linewidth = 0.12
  ) +
  geom_text(
    data = g_gene_lab,
    aes(x = .data$mid, y = 0.50, label = .data$name),
    colour = "white",
    fontface = "bold",
    size = 1.85,
    family = "Arial"
  ) +
  {
    if (isTRUE(get0("ZOOM_ON_HEAT_ONLY", ifnotfound = FALSE))) {
      NULL
    } else {
      geom_rect(
        data = ZOOM_BOXES,
        aes(xmin = .data$xmin, xmax = .data$xmax),
        ymin = 0.02,
        ymax = 0.98,
        fill = NA,
        colour = COL_CONS,
        linewidth = 0.35,
        inherit.aes = FALSE
      )
    }
  } +
  scale_fill_identity() +
  scale_x_continuous(breaks = g_x_breaks, expand = c(0, 0)) +
  coord_cartesian(xlim = c(1, GENOME_LEN), ylim = c(0, 1), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_qc(base_size = 5.8) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    axis.title = element_blank(),
    legend.position = "none",
    plot.margin = margin(1.0, 1.6, 0.0, 1.6, unit = "mm"),
    plot.title = element_blank()
  )
fig_g_mods <- ggplot(mods) +
  geom_rect(
    aes(xmin = .data$left, xmax = .data$right, ymin = 0.15, ymax = 0.85),
    fill = COL_CONS,
    colour = NA
  ) +
  {
    if (isTRUE(get0("ZOOM_ON_HEAT_ONLY", ifnotfound = FALSE))) {
      NULL
    } else {
      geom_rect(
        data = ZOOM_BOXES,
        aes(xmin = .data$xmin, xmax = .data$xmax),
        ymin = 0.04,
        ymax = 0.96,
        fill = NA,
        colour = COL_CONS,
        linewidth = 0.35,
        inherit.aes = FALSE
      )
    }
  } +
  scale_x_continuous(breaks = g_x_breaks, expand = c(0, 0)) +
  coord_cartesian(xlim = c(1, GENOME_LEN), ylim = c(0, 1), expand = FALSE) +
  labs(x = NULL, y = "same locus") +
  theme_qc(base_size = 5.4) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title.y = element_text(
      size = 5.0,
      family = "Arial",
      colour = "black",
      angle = 0,
      hjust = 0.5,
      vjust = 0.5,
      margin = margin(r = 0.8, unit = "mm")
    ),
    legend.position = "none",
    plot.margin = margin(0.0, 1.6, 0.0, 1.6, unit = "mm"),
    plot.title = element_blank()
  ) +
  blank_x
n_win <- length(win_levels)
# The stroke is centered on the rectangle. Shift it outside the interval
# so a short window stays visible instead of being painted over by the frame.
zoom_lw <- if (exists("ZOOM_BOX_LW")) ZOOM_BOX_LW else 0.40
zoom_pad <- if (exists("ZOOM_BOX_PAD_NT")) ZOOM_BOX_PAD_NT else 0
zoom_draw <- dplyr::mutate(
  ZOOM_BOXES,
  xmin = pmax(1, .data$xmin - zoom_pad),
  xmax = pmin(GENOME_LEN, .data$xmax + zoom_pad)
)
fig_g_heat <- ggplot(scan_long, aes(x = .data$pos, y = .data$win, fill = .data$score)) +
  geom_raster() +
  geom_rect(
    data = zoom_draw,
    aes(xmin = .data$xmin, xmax = .data$xmax),
    ymin = 0.5,
    ymax = n_win + 0.5,
    fill = NA,
    colour = COL_CONS,
    linewidth = zoom_lw,
    inherit.aes = FALSE
  ) +
  geom_text(
    data = zoom_lab,
    aes(x = .data$xmin + 40, y = n_win - 0.15, label = .data$label),
    hjust = 0,
    vjust = 1,
    size = 1.7,
    family = "Arial",
    colour = COL_CONS,
    fontface = "bold",
    inherit.aes = FALSE
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#C23B32",
    na.value = "#D8D8D8",
    name = "Structure\nsimilarity",
    limits = c(0, 1),
    oob = scales::squish
  ) +
  scale_x_continuous(breaks = g_x_breaks, expand = c(0, 0)) +
  scale_y_discrete(breaks = g_win_breaks, expand = c(0, 0)) +
  coord_cartesian(xlim = c(1, GENOME_LEN), expand = FALSE) +
  labs(x = "Genomic position (nt)", y = "Window (nt)") +
  theme_qc(base_size = 5.8) +
  theme(
    legend.position = "right",
    legend.key.width = unit(2.0, "mm"),
    legend.key.height = unit(4.2, "mm"),
    axis.text.x = element_text(size = 5.2),
    axis.text.y = element_text(size = 5.0),
    plot.margin = margin(0.0, 1.6, 1.0, 1.6, unit = "mm"),
    plot.title = element_blank()
  )
fig_g_core <- fig_g_genes / fig_g_mods / fig_g_heat +
  plot_layout(heights = c(0.20, 0.22, 0.58), guides = "collect") &
  theme(legend.position = "right")

vp35_scan <- dplyr::filter(scan_long, .data$pos >= VP35_START, .data$pos <= VP35_END)
h_x_breaks <- c(3032, 3300, 3600, 3900, 4200, 4407)
fig_h_mods <- ggplot(vp35_mods) +
  geom_rect(
    aes(xmin = .data$left, xmax = .data$right, ymin = 0.22, ymax = 0.78),
    fill = COL_CONS,
    colour = NA
  ) +
  geom_vline(xintercept = vp35_mods$mid, colour = COL_CONS, linewidth = 0.18, alpha = 0.85) +
  scale_x_continuous(breaks = h_x_breaks, expand = c(0, 0)) +
  coord_cartesian(xlim = c(VP35_START, VP35_END), ylim = c(0, 1), expand = FALSE) +
  labs(x = NULL, y = "same locus") +
  theme_qc(base_size = 5.4) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title.y = element_text(size = 4.2, colour = "black"),
    legend.position = "none",
    plot.margin = margin(0.6, 1.2, 0.0, 1.2, unit = "mm"),
    plot.title = element_blank()
  ) +
  blank_x
fig_h_heat <- ggplot(vp35_scan, aes(x = .data$pos, y = .data$win, fill = .data$score)) +
  geom_raster() +
  geom_vline(xintercept = vp35_mods$mid, colour = COL_CONS, linewidth = 0.18, alpha = 0.70) +
  scale_fill_gradient(
    low = "white",
    high = "#C23B32",
    na.value = "#D8D8D8",
    limits = c(0, 1),
    oob = scales::squish,
    guide = "none"
  ) +
  scale_x_continuous(breaks = h_x_breaks, expand = c(0, 0)) +
  scale_y_discrete(breaks = g_win_breaks, expand = c(0, 0)) +
  coord_cartesian(xlim = c(VP35_START, VP35_END), expand = FALSE) +
  labs(x = NULL, y = "Window (nt)") +
  theme_qc(base_size = 5.8) +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 5.0),
    plot.margin = margin(0.0, 1.2, 0.2, 1.2, unit = "mm"),
    plot.title = element_blank()
  ) +
  blank_x
fig_h_core <- fig_h_mods / fig_h_heat +
  plot_layout(heights = c(0.18, 0.82)) &
  theme(legend.position = "none")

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
local_arcs <- dplyr::filter(arcs, !.data$status %in% c("long_matched", "long_unmatched"))
arc_lab <- dplyr::filter(helices, .data$strand == "plus", .data$module_rep == 1L, !is.na(.data$module)) %>%
  mutate(y = 0.52 * .data$span + 4)
col_status <- c(
  conserved_local = COL_CONS,
  weak_local = "#9AA0A6",
  local_unmatched = "#7A9CC6"
)
fig_i_core <- ggplot() +
  geom_vline(xintercept = vp35_mods$mid, colour = COL_CONS, linewidth = 0.18, alpha = 0.70) +
  geom_path(
    data = local_arcs,
    aes(x = .data$x, y = .data$y, group = .data$helix_id, colour = .data$status, linewidth = .data$lw),
    lineend = "round"
  ) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.25) +
  geom_text(
    data = arc_lab,
    aes(x = .data$mid, y = .data$y, label = .data$module),
    size = 1.6,
    family = "Arial",
    colour = COL_CONS,
    fontface = "bold"
  ) +
  annotate("text", x = VP35_START + 8, y = 42, label = "Plus", hjust = 0, size = 1.8, family = "Arial", colour = COL_PLUS) +
  annotate("text", x = VP35_START + 8, y = -42, label = "Minus RC", hjust = 0, size = 1.8, family = "Arial", colour = COL_MINUS) +
  scale_colour_manual(values = col_status, guide = "none") +
  scale_linewidth_identity() +
  scale_x_continuous(breaks = h_x_breaks, expand = c(0, 0)) +
  scale_y_continuous(breaks = c(-40, 0, 40), labels = c("301", "201", "21"), expand = c(0, 0)) +
  coord_cartesian(xlim = c(VP35_START, VP35_END), ylim = c(-48, 48), expand = FALSE) +
  labs(x = NULL, y = "Window (nt)") +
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

fig_j_core <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_image(ss_plus, x = 0.02, y = 0.54, width = 0.96, height = 0.40) +
  draw_image(ss_minus, x = 0.02, y = 0.10, width = 0.96, height = 0.40) +
  draw_label("Plus  3032-3280", x = 0.03, y = 0.97, hjust = 0, vjust = 1, size = 5.2, fontfamily = "Arial") +
  draw_label("Minus RC  3032-3280", x = 0.03, y = 0.53, hjust = 0, vjust = 1, size = 5.2, fontfamily = "Arial")

fig_f_inner <- wrap_tag(fig_g_core, "g", plot_w = 0.96)
fig_g_pie <- wrap_tag(fig_pie_core, "h", plot_w = 1)
fig_f_block <- plot_grid(
  fig_f_inner,
  fig_g_pie,
  nrow = 1,
  rel_widths = c(0.85, 0.15)
)
fig_gh_stack <- plot_grid(fig_h_core, fig_i_core, ncol = 1, rel_heights = c(1, 0.70), align = "v", axis = "lr")
fig_gh_block <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = COL_CONS, linewidth = 0.70)) +
  draw_plot(fig_gh_stack, x = 0.025, y = 0.035, width = 0.95, height = 0.93) +
  draw_label("i", x = 0.012, y = 0.975, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial") +
  draw_label("j", x = 0.012, y = 0.70 / 1.70 * 0.93 + 0.035, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial")
fig_i_ss <- wrap_tag(fig_j_core, "k", plot_w = 0.98)
fig_ghi_block <- plot_grid(fig_gh_block, fig_i_ss, nrow = 1, rel_widths = c(1, 1))

add_fi_zoom_lines <- function(fig_core, rel_h, f_row, ghi_row) {
  h_sum <- sum(rel_h)
  y_ghi1 <- sum(rel_h[ghi_row:length(rel_h)]) / h_sum
  y_f0 <- y_ghi1
  y_f1 <- y_f0 + rel_h[f_row] / h_sum
  y_box_bot <- y_f0 + 0.275 * (y_f1 - y_f0)
  y_gh_top <- y_ghi1 - 0.002
  ggdraw(fig_core) +
    draw_line(x = c(0.179, 0.008), y = c(y_box_bot, y_gh_top), color = COL_CONS, size = 0.40) +
    draw_line(x = c(0.228, 0.496), y = c(y_box_bot, y_gh_top), color = COL_CONS, size = 0.40)
}
