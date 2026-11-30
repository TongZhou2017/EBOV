#!/usr/bin/env Rscript
# Fig. 2 pairwise reactivity correlation across biological states.
# Same profile correlation as the TSS metagene (Fig. 2f / former Fig. 2e):
#   21-nt centered mean, then Spearman on a +/-100 nt window.
# Minus tracks are v_2mut, reversed onto plus coordinates, so plus-versus-minus
# windows compare complementary nucleotides.
# Points are the seven genes. TSS uses each TSS; CDS uses the CDS midpoint;
# TTS uses each transcription end (same window length). Open diamonds are the
# seven-gene mean profile. The TSS diamond on Vero in vivo is the Fig. 2f statistic.
#   1. same strand, different condition: Huh7 plus; Vero minus
#   2. different strand, same condition: Vero in vivo; Vero in vitro
#   3. different cell background: plus in vivo; plus in vitro

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(cowplot)
})

if (!exists("cell_root")) {
  script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(script_arg) == 0) {
    stop("Cannot resolve script path from --file")
  }
  cell_root <- .ebov_cell_root()
}

pipe_dir <- file.path(.ebov_data_here, "shape_out")
figs_dir <- file.path(cell_root, "figs")
tabs_dir <- file.path(cell_root, "tables")
dir.create(figs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabs_dir, recursive = TRUE, showWarnings = FALSE)

GENOME_LEN <- 18959L
SMOOTH_W <- 21L
HALF <- 100L

if (!exists("theme_qc", mode = "function")) {
  if (requireNamespace("extrafont", quietly = TRUE)) {
    extrafont::loadfonts(device = "pdf", quiet = TRUE)
  }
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
    if (length(w) > 0L) {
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
  suppressWarnings(stats::cor(a[keep], b[keep], method = "spearman"))
}

# Same clamping as the TSS metagene: offsets that fall off the genome repeat the end base.
profile_at <- function(vec, anchor, half = HALF) {
  off <- seq.int(-half, half)
  vec[pmin(pmax(anchor + off, 1L), length(vec))]
}

mean_profile <- function(vec, anchors, half = HALF) {
  off <- seq.int(-half, half)
  vapply(off, function(o) {
    vals <- vec[pmin(pmax(anchors + o, 1L), length(vec))]
    mean(vals, na.rm = TRUE)
  }, numeric(1))
}

tracks <- list(
  huh7_vivo_plus = parse_icshape_out(file.path(pipe_dir, "huh7_ebola_invivo_plus_w20.out")),
  huh7_vitro_plus = parse_icshape_out(file.path(pipe_dir, "huh7_ebola_invitro_plus_w20.out")),
  huh7_vivo_minus = parse_icshape_out(file.path(pipe_dir, "huh7_ebola_invivo_minus_w20.out"), reverse = TRUE),
  huh7_vitro_minus = parse_icshape_out(file.path(pipe_dir, "huh7_ebola_invitro_minus_w20.out"), reverse = TRUE),
  vero_vivo_plus = parse_icshape_out(file.path(pipe_dir, "vero_ebola_invivo_plus_w20.out")),
  vero_vitro_plus = parse_icshape_out(file.path(pipe_dir, "vero_ebola_invitro_plus_w20.out")),
  vero_vivo_minus = parse_icshape_out(file.path(pipe_dir, "vero_ebola_invivo_minus_w20.out"), reverse = TRUE),
  vero_vitro_minus = parse_icshape_out(file.path(pipe_dir, "vero_ebola_invitro_minus_w20.out"), reverse = TRUE)
)
tracks <- lapply(tracks, rolling_mean_centered, window = SMOOTH_W)

genes <- tibble::tibble(
  gene = c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L"),
  tss = c(56L, 3032L, 4390L, 5900L, 8288L, 9885L, 11501L),
  tts = c(3026L, 4407L, 5894L, 8305L, 9740L, 11518L, 18282L),
  cds_start = c(470L, 3129L, 4479L, 6039L, 8509L, 10345L, 11581L),
  cds_end = c(2689L, 4151L, 5459L, 8068L, 9375L, 11100L, 18219L)
) %>%
  mutate(cds_mid = as.integer(round((.data$cds_start + .data$cds_end) / 2)))

class_lv <- c(
  "Same strand,\ndifferent condition",
  "Different strand,\nsame condition",
  "Different cell\nbackground"
)
pair_spec <- tibble::tribble(
  ~class, ~x_lab, ~track_a, ~track_b,
  class_lv[1], "Huh7 +\nvivo vs vitro", "huh7_vivo_plus", "huh7_vitro_plus",
  class_lv[1], "Vero -\nvivo vs vitro", "vero_vivo_minus", "vero_vitro_minus",
  class_lv[2], "Vero vivo\n+ vs -", "vero_vivo_plus", "vero_vivo_minus",
  class_lv[2], "Vero vitro\n+ vs -", "vero_vitro_plus", "vero_vitro_minus",
  class_lv[3], "+ vivo\nHuh7 vs Vero", "huh7_vivo_plus", "vero_vivo_plus",
  class_lv[3], "+ vitro\nHuh7 vs Vero", "huh7_vitro_plus", "vero_vitro_plus"
) %>%
  mutate(
    class = factor(.data$class, levels = class_lv),
    x_lab = factor(.data$x_lab, levels = unique(.data$x_lab))
  )

region_lv <- c("TSS", "CDS", "TTS")
col_region <- c(TSS = "#C23B32", CDS = "#2C4A52", TTS = "#C47B2B")

gene_rows <- lapply(seq_len(nrow(pair_spec)), function(i) {
  sp <- pair_spec[i, ]
  ya <- tracks[[sp$track_a]]
  yb <- tracks[[sp$track_b]]
  bind_rows(
    genes %>% transmute(
      class = sp$class,
      x_lab = sp$x_lab,
      track_a = sp$track_a,
      track_b = sp$track_b,
      gene = .data$gene,
      anchor = .data$tss,
      region = "TSS",
      rho = mapply(function(anc) spearman_ok(profile_at(ya, anc), profile_at(yb, anc)), .data$tss)
    ),
    genes %>% transmute(
      class = sp$class,
      x_lab = sp$x_lab,
      track_a = sp$track_a,
      track_b = sp$track_b,
      gene = .data$gene,
      anchor = .data$cds_mid,
      region = "CDS",
      rho = mapply(function(anc) spearman_ok(profile_at(ya, anc), profile_at(yb, anc)), .data$cds_mid)
    ),
    genes %>% transmute(
      class = sp$class,
      x_lab = sp$x_lab,
      track_a = sp$track_a,
      track_b = sp$track_b,
      gene = .data$gene,
      anchor = .data$tts,
      region = "TTS",
      rho = mapply(function(anc) spearman_ok(profile_at(ya, anc), profile_at(yb, anc)), .data$tts)
    )
  )
})
gene_df <- bind_rows(gene_rows) %>%
  mutate(region = factor(.data$region, levels = region_lv))

meta_df <- bind_rows(lapply(seq_len(nrow(pair_spec)), function(i) {
  sp <- pair_spec[i, ]
  ya <- tracks[[sp$track_a]]
  yb <- tracks[[sp$track_b]]
  tibble::tibble(
    class = sp$class,
    x_lab = sp$x_lab,
    track_a = sp$track_a,
    track_b = sp$track_b,
    region = factor(region_lv, levels = region_lv),
    rho = c(
      spearman_ok(mean_profile(ya, genes$tss), mean_profile(yb, genes$tss)),
      spearman_ok(mean_profile(ya, genes$cds_mid), mean_profile(yb, genes$cds_mid)),
      spearman_ok(mean_profile(ya, genes$tts), mean_profile(yb, genes$tts))
    ),
    summary = "7-gene mean"
  )
}))

write_tsv(
  gene_df %>% mutate(class = gsub("\n", " ", .data$class), x_lab = gsub("\n", " ", .data$x_lab)),
  file.path(tabs_dir, "fig2_state_corr_gene_profiles.tsv")
)
write_tsv(
  meta_df %>% mutate(class = gsub("\n", " ", .data$class), x_lab = gsub("\n", " ", .data$x_lab)),
  file.path(tabs_dir, "fig2_state_corr_metagene.tsv")
)

dodge_w <- 0.82
box_w <- 0.24
fig_state_corr <- ggplot(gene_df, aes(x = .data$x_lab, y = .data$rho, fill = .data$region, colour = .data$region)) +
  geom_hline(yintercept = 0, colour = "#888888", linewidth = 0.28) +
  geom_boxplot(
    outlier.shape = NA,
    width = box_w,
    position = position_dodge(width = dodge_w),
    colour = "black",
    linewidth = 0.32,
    alpha = 0.38
  ) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.06, dodge.width = dodge_w, seed = 2),
    size = 1.15,
    shape = 16,
    alpha = 0.95,
    stroke = 0
  ) +
  geom_point(
    data = meta_df,
    aes(shape = .data$summary, group = .data$region),
    fill = "white",
    colour = "black",
    size = 2.15,
    stroke = 0.45,
    position = position_dodge(width = dodge_w)
  ) +
  facet_grid(cols = vars(.data$class), scales = "free_x", space = "free_x") +
  scale_fill_manual(values = col_region, name = NULL, drop = FALSE) +
  scale_colour_manual(values = col_region, name = NULL, drop = FALSE) +
  scale_shape_manual(values = c("7-gene mean" = 23), name = NULL) +
  guides(
    fill = "none",
    colour = guide_legend(order = 1, override.aes = list(size = 1.7, alpha = 1, shape = 16)),
    shape = guide_legend(order = 2, override.aes = list(size = 2.15, fill = "white", colour = "black"))
  ) +
  scale_y_continuous(breaks = c(-0.5, 0, 0.5, 1), expand = expansion(mult = c(0.05, 0.08))) +
  coord_cartesian(ylim = c(-0.55, 1.08)) +
  labs(x = NULL, y = "Spearman rho") +
  theme_qc(base_size = 6.2) +
  theme(
    axis.text.x = element_text(size = 5.1, colour = "black", lineheight = 0.88),
    axis.title.y = element_text(size = 6.2),
    strip.background = element_rect(fill = "#F3F3F3", colour = NA),
    strip.text = element_text(
      size = 5.6, face = "bold", family = "Arial", colour = "black",
      margin = margin(1.2, 1, 1.2, 1)
    ),
    panel.spacing.x = unit(2.2, "mm"),
    legend.position = "inside",
    legend.position.inside = c(0.995, 0.02),
    legend.justification = c(1, 0),
    legend.background = element_rect(fill = scales::alpha("white", 0.92), colour = NA),
    legend.text = element_text(size = 5.2, family = "Arial"),
    legend.key.size = unit(2.6, "mm"),
    legend.margin = margin(0.4, 0.8, 0.4, 0.6),
    legend.spacing.y = unit(0.4, "mm"),
    plot.margin = margin(1.2, 1.6, 1.0, 1.2)
  )

heat_df <- meta_df %>%
  mutate(
    pair = factor(
      gsub("\n", " ", as.character(.data$x_lab)),
      levels = gsub("\n", " ", as.character(unique(pair_spec$x_lab)))
    ),
    class_lab = factor(
      gsub("\n", " ", as.character(.data$class)),
      levels = gsub("\n", " ", class_lv)
    ),
    label = sprintf("%.2f", .data$rho),
    label_col = ifelse(.data$rho >= 0.72, "white", "black")
  )

fig_state_heat <- ggplot(heat_df, aes(x = .data$region, y = .data$pair, fill = .data$rho)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(
    aes(label = .data$label, colour = .data$label_col),
    size = 2.7,
    family = "Arial",
    show.legend = FALSE
  ) +
  facet_grid(rows = vars(.data$class_lab), scales = "free_y", space = "free_y", switch = "y") +
  scale_x_discrete(position = "top", expand = expansion(0)) +
  scale_y_discrete(limits = function(x) rev(x), expand = expansion(0)) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-0.2, 1),
    name = "7-gene mean\nSpearman rho"
  ) +
  scale_colour_identity() +
  labs(x = NULL, y = NULL) +
  theme_qc(base_size = 6.4) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 6.2, colour = "black"),
    axis.text.y = element_text(size = 6.0, colour = "black"),
    strip.placement = "outside",
    strip.background = element_rect(fill = "#F3F3F3", colour = NA),
    strip.text.y.left = element_text(
      angle = 0, hjust = 1, face = "bold", size = 5.8,
      family = "Arial", colour = "black",
      margin = margin(0, 1.5, 0, 1)
    ),
    panel.spacing.y = unit(1.4, "mm"),
    legend.title = element_text(size = 5.6, family = "Arial"),
    legend.text = element_text(size = 5.4, family = "Arial"),
    legend.key.height = unit(10, "mm"),
    legend.key.width = unit(2.6, "mm"),
    plot.margin = margin(2, 2, 2, 2)
  )

# Narrow heatmap for the Figure 2 b–f row. Standalone fig_state_heat stays full size.
heat_row <- heat_df %>%
  mutate(
    pair_i = as.integer(.data$pair),
    pair = factor(
      c(
        "Huh7 + vivo/vitro",
        "Vero - vivo/vitro",
        "Vero vivo +/-",
        "Vero vitro +/-",
        "+ vivo Huh7/Vero",
        "+ vitro Huh7/Vero"
      )[.data$pair_i],
      levels = c(
        "Huh7 + vivo/vitro",
        "Vero - vivo/vitro",
        "Vero vivo +/-",
        "Vero vitro +/-",
        "+ vivo Huh7/Vero",
        "+ vitro Huh7/Vero"
      )
    ),
    class_lab = factor(
      c("Same strand", "Same strand", "Strand", "Strand", "Cell line", "Cell line")[.data$pair_i],
      levels = c("Same strand", "Strand", "Cell line")
    )
  )

fig_state_heat_row <- ggplot(heat_row, aes(x = .data$region, y = .data$pair, fill = .data$rho)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(
    aes(label = .data$label, colour = .data$label_col),
    size = 1.55,
    family = "Arial",
    show.legend = FALSE
  ) +
  facet_grid(rows = vars(.data$class_lab), scales = "free_y", space = "free_y", switch = "y") +
  scale_x_discrete(position = "top", expand = expansion(0)) +
  scale_y_discrete(limits = function(x) rev(x), expand = expansion(0)) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-0.2, 1),
    breaks = c(0, 1),
    name = "rho"
  ) +
  guides(fill = guide_colorbar(
    barwidth = unit(8, "mm"),
    barheight = unit(1.5, "mm"),
    title.position = "left",
    title.hjust = 1,
    title.vjust = 0.5,
    frame.linewidth = 0
  )) +
  scale_colour_identity() +
  labs(x = NULL, y = NULL, tag = "c") +
  theme_qc(base_size = 5.2) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 5.0, colour = "black"),
    axis.text.y = element_text(size = 4.4, colour = "black"),
    strip.placement = "outside",
    strip.background = element_rect(fill = "#F3F3F3", colour = NA),
    strip.text.y.left = element_text(
      angle = 90, hjust = 0.5, vjust = 0.5, face = "bold", size = 4.4,
      family = "Arial", colour = "black",
      margin = margin(0, 0.4, 0, 0.2)
    ),
    panel.spacing.y = unit(0.5, "mm"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.title = element_text(size = 4.4, family = "Arial"),
    legend.text = element_text(size = 4.0, family = "Arial"),
    legend.key.height = unit(1.5, "mm"),
    legend.key.width = unit(8, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0),
    plot.tag = element_text(size = 8, face = "bold", family = "Arial"),
    plot.tag.position = "topleft",
    plot.margin = margin(1.0, 0.4, 0.2, 0.2)
  )

fig_b_block <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_label(
    "b",
    x = 0.004,
    y = 0.995,
    hjust = 0,
    vjust = 1,
    size = 8,
    fontface = "bold",
    fontfamily = "Arial"
  ) +
  draw_plot(fig_state_corr, x = 0.012, y = 0.02, width = 0.978, height = 0.94)

if (!exists("COMPOSE_ONLY") || !isTRUE(COMPOSE_ONLY)) {
  if (!exists("save_pub", mode = "function")) {
    save_pub <- function(plot, filename, width_mm = 183, height_mm = 52, dpi = 600) {
      w <- width_mm / 25.4
      h <- height_mm / 25.4
      stem <- file.path(figs_dir, filename)
      if (requireNamespace("svglite", quietly = TRUE)) {
        svglite::svglite(paste0(stem, ".svg"), width = w, height = h)
        print(plot)
        dev.off()
      }
      if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = dpi, background = "white")
        print(plot)
        dev.off()
        ragg::agg_tiff(paste0(stem, ".tiff"), width = w, height = h, units = "in", res = dpi, compression = "lzw")
        print(plot)
        dev.off()
      }
      pdf_path <- paste0(stem, ".pdf")
      grDevices::pdf(pdf_path, width = w, height = h, family = "Arial", useDingbats = FALSE, title = filename)
      print(plot)
      dev.off()
      if (requireNamespace("extrafont", quietly = TRUE)) {
        tmp_pdf <- paste0(pdf_path, ".embed.tmp")
        extrafont::embed_fonts(pdf_path, outfile = tmp_pdf)
        ok <- file.copy(tmp_pdf, pdf_path, overwrite = TRUE)
        unlink(tmp_pdf)
        if (!isTRUE(ok)) {
          stop("Failed to write embedded Arial PDF: ", pdf_path)
        }
      }
    }
  }
  save_pub(fig_b_block, "fig_ebov_fig2_state_corr", width_mm = 183, height_mm = 54)
  save_pub(fig_state_heat, "fig_ebov_fig2_state_corr_heatmap", width_mm = 128, height_mm = 78)
  message("Wrote ", file.path(figs_dir, "fig_ebov_fig2_state_corr.pdf"))
  message("Wrote ", file.path(figs_dir, "fig_ebov_fig2_state_corr_heatmap.pdf"))
  print(meta_df %>% mutate(x_lab = gsub("\n", " ", .data$x_lab)) %>% select(x_lab, region, rho), n = 20)
}
