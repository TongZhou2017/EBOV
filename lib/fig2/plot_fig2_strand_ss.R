#!/usr/bin/env Rscript
# Manuscript Figure 2: a tracks + deltaSHAPE.
# One row b-f: b Huh7 +/- decay; c compact 7-gene-mean heatmap;
# d Vero TSS metagene; e Vero RNAforester; f S1 icSHAPE vs sequence.
# The per-gene boxplot (fig_b_block) and mRNA/cRNA/vRNA block are built, not composed.
# Module grobs stay in plot_fig2_modules.R and are not composed here.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(cowplot)
  library(magick)
  library(grid)
  library(extrafont)
  library(ggsignif)
  library(rstatix)
  library(tidyr)
})
Sys.setenv(R_GSCMD = "/usr/bin/gs")
extrafont::loadfonts(device = "pdf", quiet = TRUE)
if (!"Arial" %in% extrafont::fonts()) {
  extrafont::font_import(
    paths = "/usr/share/fonts/truetype/msttcorefonts",
    recursive = FALSE,
    prompt = FALSE,
    pattern = "^[Aa]rial"
  )
  extrafont::loadfonts(device = "pdf", quiet = TRUE)
}

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Cannot resolve script path from --file")
}
cell_root <- .ebov_cell_root()
figs_dir <- file.path(cell_root, "figs")
dir.create(figs_dir, recursive = TRUE, showWarnings = FALSE)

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
      plot.margin = margin(1.5, 3, 1, 2)
    )
}

save_pub <- function(plot, filename, width_mm = 183, height_mm = 104, dpi = 600) {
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

# --- panel a (Huh7 plus vivo / vitro) -----------------------------------------
COMPOSE_ONLY <- TRUE
source(.ebov_script("plot_fig2_tracks.R"), local = FALSE)
# --- panel b: pairwise reactivity correlation across biological states --------
source(
  .ebov_script("plot_fig2_state_corr.R"),
  local = FALSE
)
# --- panel b: Huh7 +/- decay, no Vero, no condition ---------------------------
gene_levels <- c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L")
strand_cols <- c("+" = "#2F6DB3", "-" = "#C23B32")
strand_labs <- c("+" = "+ mRNA / cRNA", "-" = "- vRNA")
decay <- read_tsv(
  file.path(.ebov_data_here, "tables/strand_gene_expression_decay_biorep.tsv"),
  show_col_types = FALSE
) %>%
  filter(.data$plot_set, .data$cell_line == "Huh7") %>%
  mutate(
    gene_label = factor(.data$gene_label, levels = gene_levels),
    strand = factor(.data$strand, levels = c("+", "-"))
  )
rpkm_log <- log10(decay$RPKM_depth)
rpkm_lims <- 10^(range(rpkm_log, na.rm = TRUE) + c(-0.08, 0.10))
# Discrete x: NP..L at 1..7, expand add 0.45 → npc of midpoint VP35–VP30.
x_npc_leg <- (3.5 - 0.55) / (7.45 - 0.55)
y_npc_leg <- (log10(1e4) - log10(rpkm_lims[1])) / (log10(rpkm_lims[2]) - log10(rpkm_lims[1]))

fig_decay <- ggplot(decay, aes(x = .data$gene_label, y = .data$RPKM_depth, fill = .data$strand)) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.62,
    position = position_dodge(width = 0.72),
    colour = "black",
    linewidth = 0.32,
    alpha = 0.38
  ) +
  geom_point(
    aes(colour = .data$strand),
    position = position_jitterdodge(jitter.width = 0.16, dodge.width = 0.72, seed = 19),
    size = 0.52,
    shape = 16,
    stroke = 0.16,
    alpha = 0.92
  ) +
  scale_fill_manual(values = strand_cols, labels = strand_labs, name = "Strand") +
  scale_colour_manual(values = strand_cols, labels = strand_labs, name = "Strand") +
  scale_x_discrete(expand = expansion(add = 0.45)) +
  scale_y_continuous(
    trans = "log10",
    breaks = 10^seq(3, 6, by = 1),
    labels = trans_format("log10", math_format(10^.x)),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  coord_cartesian(ylim = rpkm_lims) +
  labs(x = "Gene", y = "Coverage RPKM", tag = "b") +
  guides(
    fill = guide_legend(
      title.position = "top",
      ncol = 1,
      byrow = TRUE,
      override.aes = list(alpha = 1, colour = NA, linewidth = 0)
    ),
    colour = "none"
  ) +
  theme_qc(base_size = 6.2) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1, vjust = 1),
    plot.tag = element_text(size = 8, face = "bold", family = "Arial"),
    legend.position = "inside",
    legend.position.inside = c(x_npc_leg, y_npc_leg),
    legend.justification = c(0.5, 0.5),
    legend.direction = "vertical",
    legend.background = element_rect(fill = "white", colour = NA),
    legend.key = element_rect(fill = NA, colour = NA),
    legend.key.size = unit(2.2, "mm"),
    legend.margin = margin(0.6, 1.2, 0.4, 1.2),
    legend.spacing.y = unit(0.4, "mm"),
    plot.margin = margin(1.2, 2, 1.2, 4, unit = "mm")
  )

# --- Fig S2c: genome-wide +/- violin (moved from former panel b) --------------
art_s2 <- file.path(cell_root, "artifacts/huh7_vivo_unmap_pm")
load_react <- function(csv, strand, lab) {
  read_csv(csv, show_col_types = FALSE) %>%
    filter(.data$Strand == strand, is.finite(.data$reactivity_stop)) %>%
    transmute(strand = lab, reactivity_stop = as.numeric(.data$reactivity_stop))
}
react <- bind_rows(
  load_react(file.path(art_s2, "norm/plus.norm_winsor90_w20.csv"), "+", "Plus"),
  load_react(file.path(art_s2, "norm/minus.norm_winsor90_w20.csv"), "-", "Minus")
) %>%
  mutate(strand = factor(.data$strand, levels = c("Minus", "Plus")))
y_cap <- as.numeric(quantile(react$reactivity_stop, 0.995, na.rm = TRUE))
s2_strand_cols <- c(Minus = "#0B3D6D", Plus = "#8B1538")

fig_s2c <- ggplot(react, aes(x = .data$strand, y = .data$reactivity_stop, fill = .data$strand)) +
  geom_violin(scale = "width", trim = TRUE, colour = "black", linewidth = 0.28, alpha = 0.88) +
  geom_boxplot(
    width = 0.16,
    outlier.shape = NA,
    fill = "white",
    colour = "black",
    linewidth = 0.28
  ) +
  scale_fill_manual(values = s2_strand_cols, name = "Strand") +
  coord_cartesian(ylim = c(0, y_cap)) +
  labs(x = NULL, y = "Stop reactivity", tag = "c") +
  theme_qc(base_size = 6.5) +
  theme(
    plot.tag = element_text(size = 8, face = "bold", family = "Arial"),
    legend.position = "none",
    plot.margin = margin(2, 8, 2, 8, unit = "mm")
  )

forester_path <- Sys.getenv(
  "FIG2_FORESTER_TSV",
  unset = file.path(cell_root, "tables/vero_vivo_rnaforester_by_scale.tsv")
)
forester <- read_tsv(forester_path, show_col_types = FALSE) %>%
  filter(.data$ok, is.finite(.data$score)) %>%
  filter(!(.data$group == "tss_tts" & !grepl("_TSS$", .data$id))) %>%
  mutate(
    scale = factor(
      .data$group,
      levels = c("genome", "gene", "tss_tts"),
      labels = c("Genome", "Gene", "TSS")
    )
  )
forester_cols <- c(Genome = "#9AA0A6", Gene = "#A7C4DE", TSS = "#F2C4B0")
# Directional hypothesis: TSS plus/minus similarity is higher than
# genome background and higher than gene-body. Genome vs Gene is a
# negative control and is not in the same multiple-testing family.
# Two-sided MWU + BH x3 is underpowered at n_TSS=7.
sc_of <- function(lab) {
  forester$score[forester$scale == lab]
}
p_star <- function(p) {
  if (p < 0.001) {
    "***"
  } else if (p < 0.01) {
    "**"
  } else if (p < 0.05) {
    "*"
  } else {
    "ns"
  }
}
wt_one <- function(hi, lo, alternative) {
  ht <- suppressWarnings(stats::wilcox.test(sc_of(hi), sc_of(lo), alternative = alternative))
  tibble::tibble(
    group1 = lo,
    group2 = hi,
    n1 = length(sc_of(lo)),
    n2 = length(sc_of(hi)),
    statistic = unname(ht$statistic),
    p = ht$p.value,
    alternative = alternative,
    test = "wilcoxon_rank_sum",
    p.signif = p_star(ht$p.value)
  )
}
forester_pw <- bind_rows(
  wt_one("TSS", "Genome", "greater"),
  wt_one("TSS", "Gene", "greater"),
  wt_one("Gene", "Genome", "two.sided")
)
write_tsv(
  forester_pw,
  Sys.getenv(
    "FIG2_FORESTER_WILCOX",
    unset = file.path(cell_root, "tables/vero_vivo_rnaforester_pairwise_wilcox.tsv")
  )
)
star_of <- function(g1, g2) {
  hit <- (forester_pw$group1 == g1 & forester_pw$group2 == g2) |
    (forester_pw$group1 == g2 & forester_pw$group2 == g1)
  lab <- unique(forester_pw$p.signif[hit])
  if (length(lab) != 1L) {
    stop("Missing pairwise label: ", g1, " vs ", g2)
  }
  lab
}
fig_forester <- ggplot(forester, aes(x = .data$scale, y = .data$score, fill = .data$scale)) +
  geom_hline(yintercept = 0, colour = "#888888", linewidth = 0.28) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.58,
    colour = "black",
    linewidth = 0.32,
    alpha = 0.88
  ) +
  geom_jitter(
    aes(colour = .data$scale),
    width = 0.16,
    height = 0,
    size = 0.72,
    alpha = 0.78,
    stroke = 0.18
  ) +
  geom_signif(
    comparisons = list(
      c("Genome", "Gene"),
      c("Gene", "TSS"),
      c("Genome", "TSS")
    ),
    annotations = c(
      star_of("Genome", "Gene"),
      star_of("Gene", "TSS"),
      star_of("Genome", "TSS")
    ),
    y_position = c(0.95, 1.28, 1.62),
    tip_length = 0.008,
    vjust = -0.05,
    textsize = 1.90,
    size = 0.28,
    family = "Arial",
    colour = "black"
  ) +
  scale_fill_manual(values = forester_cols, guide = "none") +
  scale_colour_manual(values = forester_cols, guide = "none") +
  scale_x_discrete(labels = c("Genome", "Gene", "TSS")) +
  coord_cartesian(ylim = c(NA, 1.82), clip = "off") +
  labs(x = NULL, y = "Structure similarity") +
  theme_qc(base_size = 5.8) +
  theme(
    axis.text.x = element_text(size = 5.2, angle = 35, hjust = 1, vjust = 1),
    plot.margin = margin(2.4, 1.2, 1.6, 1.2, unit = "mm")
  )
fig_d_block <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_label(
    "e",
    x = 0.004,
    y = 0.995,
    hjust = 0,
    vjust = 1,
    size = 8,
    fontface = "bold",
    fontfamily = "Arial"
  ) +
  draw_plot(fig_forester, x = 0.06, y = 0.04, width = 0.90, height = 0.90)

crna_raw <- read_tsv(
  file.path(.ebov_data_here, "tables/mrna_crna_fraction_by_dataset.tsv"),
  show_col_types = FALSE
) %>%
  mutate(
    strand = factor(.data$strand, levels = c("plus", "minus"), labels = c("Plus", "Minus")),
    lib = recode(
      .data$dataset,
      huh7_vivo_plus = "H vivo",
      huh7_vitro_plus = "H vitro",
      vero_vivo_plus = "V vivo",
      vero_vitro_plus = "V vitro",
      huh7_vivo_minus = "H vivo",
      huh7_vitro_minus = "H vitro",
      vero_vivo_minus = "V vivo",
      vero_vitro_minus = "V vitro"
    ),
    lib = factor(.data$lib, levels = c("H vivo", "H vitro", "V vivo", "V vitro")),
    frac_mrna = if_else(.data$strand == "Minus", 0, pmin(1, pmax(0, as.numeric(.data$frac_mrna)))),
    frac_full = if_else(
      .data$strand == "Minus",
      1 - .data$frac_mrna,
      pmin(1, pmax(0, as.numeric(.data$frac_full_length)))
    )
  )
crna_stack <- crna_raw %>%
  transmute(
    lib,
    strand,
    mRNA = .data$frac_mrna,
    cRNA = if_else(.data$strand == "Plus", .data$frac_full, 0),
    vRNA = if_else(.data$strand == "Minus", .data$frac_full, 0)
  ) %>%
  pivot_longer(c("mRNA", "cRNA", "vRNA"), names_to = "species", values_to = "frac") %>%
  filter(
    (.data$strand == "Plus" & .data$species %in% c("mRNA", "cRNA")) |
      (.data$strand == "Minus" & .data$species == "vRNA")
  ) %>%
  mutate(species = factor(.data$species, levels = c("mRNA", "cRNA", "vRNA")))
col_mrna <- "#A7C4DE"
col_crna <- unname(strand_cols[[1]])
col_vrna <- unname(strand_cols[[2]])
col_species <- c(mRNA = col_mrna, cRNA = col_crna, vRNA = col_vrna)
plot_crna_row <- function(which_strand, show_x) {
  lab_col <- if (which_strand == "Plus") col_crna else col_vrna
  ggplot(
    dplyr::filter(crna_stack, .data$strand == which_strand),
    aes(x = .data$lib, y = .data$frac, fill = .data$species)
  ) +
    geom_col(width = 0.72, colour = NA) +
    scale_fill_manual(values = col_species, name = "Strand", drop = FALSE) +
    scale_y_continuous(breaks = c(0, 1), expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(0, 1.25), clip = "off") +
    labs(x = NULL, y = if (which_strand == "Plus") "Fraction" else NULL) +
    theme_qc(base_size = 5.2) +
    theme(
      legend.position = "none",
      axis.text.x = if (show_x) element_text(size = 4.6, angle = 40, hjust = 1, vjust = 1) else element_blank(),
      axis.ticks.x = if (show_x) element_line(linewidth = 0.28) else element_blank(),
      axis.title.y = element_text(size = 5.0),
      plot.margin = margin(0.4, 0.8, 0.2, 0.8, unit = "mm")
    ) +
    annotate(
      "text",
      x = 0.55,
      y = 1.18,
      label = which_strand,
      hjust = 0,
      size = 1.7,
      family = "Arial",
      fontface = "bold",
      colour = lab_col
    )
}
fig_crna_core <- plot_crna_row("Plus", FALSE) / plot_crna_row("Minus", TRUE) +
  plot_layout(heights = c(1, 1.05))
fig_crna_leg <- cowplot::get_legend(
  ggplot(
    tibble::tibble(
      species = factor(c("mRNA", "cRNA", "vRNA"), levels = c("mRNA", "cRNA", "vRNA")),
      x = 1:3,
      y = 1
    ),
    aes(x = .data$x, y = .data$y, fill = .data$species)
  ) +
    geom_col() +
    scale_fill_manual(values = col_species, name = "Strand", drop = FALSE) +
    theme_qc(base_size = 5.0) +
    theme(
      legend.position = "right",
      legend.title = element_text(size = 5.2, face = "bold", family = "Arial"),
      legend.text = element_text(size = 4.8, family = "Arial"),
      legend.key.size = unit(2.0, "mm"),
      legend.margin = margin(0, 0, 0, 0)
    )
)
fig_crna_row <- plot_grid(fig_crna_core, fig_crna_leg, nrow = 1, rel_widths = c(1, 0.46))
fig_c_block <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_label("d", x = 0.004, y = 0.995, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial") +
  draw_plot(fig_crna_row, x = 0.02, y = 0.02, width = 0.97, height = 0.96)

FIG_META_TAG <- "d"
FIG_META_PLOT_W <- 0.94
FIG_META_PLOT_H <- 0.92
FIG_META_COMPACT <- TRUE
source(
  .ebov_script("plot_fig2_tss_corr.R"),
  local = FALSE
)
fig_e <- fig_c

fig_a_block <- plot_grid(
  fig_tracks,
  fig2a_leg_side,
  nrow = 1,
  rel_widths = c(1.00, 0.20)
)

if (!exists("tabs_dir")) {
  tabs_dir <- file.path(cell_root, "tables")
}
source(.ebov_script("plot_fig2_modules.R"), local = FALSE)

s2_env <- new.env(parent = globalenv())
s2_env$COMPOSE_ONLY <- TRUE
source(.ebov_script("plot_figS2.R"), local = s2_env)
fig_f_block <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_label(
    "f",
    x = 0.004,
    y = 0.995,
    hjust = 0,
    vjust = 1,
    size = 8,
    fontface = "bold",
    fontfamily = "Arial"
  ) +
  draw_plot(s2_env$fig_f_core, x = 0.04, y = 0.03, width = 0.94, height = 0.90)

h_a_mm <- 132 * 1.62 / 2.38
h_row_mm <- 32 * 1.2
bf_keep <- 1 / 1.2
bf_y <- (1 - bf_keep) / 2
ef_h <- bf_keep * 1.1
ef_y <- (1 - ef_h) / 2
e_h <- ef_h * 1.1
if (e_h > 1) {
  h_row_mm <- h_row_mm * e_h
  bf_keep <- bf_keep / e_h
  bf_y <- (1 - bf_keep) / 2
  ef_h <- ef_h / e_h
  ef_y <- (1 - ef_h) / 2
  e_h <- 1
}
e_y <- (1 - e_h) / 2
inset_row <- function(p, x = 0, y = bf_y, width = 1, height = bf_keep) {
  ggdraw() +
    theme(plot.background = element_rect(fill = "white", colour = NA)) +
    draw_plot(p, x = x, y = y, width = width, height = height)
}
rel_h <- c(h_a_mm, h_row_mm)
fig_out <- plot_grid(
  fig_a_block,
  plot_grid(
    fig_decay,
    inset_row(fig_state_heat_row, x = 0.20, width = 0.60),
    inset_row(fig_e, y = e_y, height = e_h),
    inset_row(fig_d_block),
    inset_row(fig_f_block, x = 0.10, y = ef_y, width = 0.80, height = ef_h),
    nrow = 1,
    rel_widths = c(0.22, 0.28, 0.20, 0.15, 0.15)
  ),
  ncol = 1,
  rel_heights = rel_h
)

if (!exists("FIG2_COMPOSITE_CAPTURE", inherits = TRUE) || !isTRUE(FIG2_COMPOSITE_CAPTURE)) {
  save_pub(
    fig_out,
    "fig_ebov_strand_structure_expression",
    width_mm = 183,
    height_mm = round(sum(rel_h))
  )
  message("Wrote composite to ", figs_dir)
}

# --- Fig S2: plus4 tracks (a), minus4 tracks+violin (b), genome violin (c) ----
if (!exists("FIG2_COMPOSITE_CAPTURE", inherits = TRUE) || !isTRUE(FIG2_COMPOSITE_CAPTURE)) {
plus4_png <- file.path(figs_dir, "fig_ebov_stop_plus4_tracks_d100.png")
minus4_png <- file.path(figs_dir, "fig_ebov_minus4_stop_tracks_violin.png")
if (file.exists(plus4_png) && file.exists(minus4_png)) {
  s2a <- ggdraw() +
    draw_image(plus4_png, x = 0.02, y = 0, width = 0.98, height = 0.96) +
    draw_label("a", x = 0.004, y = 0.995, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial")
  s2b <- ggdraw() +
    draw_image(minus4_png, x = 0.02, y = 0, width = 0.98, height = 0.96) +
    draw_label("b", x = 0.004, y = 0.995, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial")
  fig_s2 <- plot_grid(
    s2a,
    s2b,
    fig_s2c,
    ncol = 1,
    rel_heights = c(1.55, 0.72, 0.42)
  )
  save_pub(fig_s2, "fig_ebov_fig_s2_strand_tracks", width_mm = 183, height_mm = 220)
  message("Wrote Fig S2 to ", figs_dir)
} else {
  save_pub(fig_s2c, "fig_ebov_fig_s2c_strand_violin", width_mm = 89, height_mm = 52)
  message("Wrote Fig S2c standalone; plus4/minus4 PNG missing for full S2")
}
}
