#!/usr/bin/env Rscript
# Figure S2 tracks: a = 8 icSHAPE-pipe tracks; b = MaxExpect unpaired/paired violin+AUC
# (60% of the previous violin-block width);
# c = Huh7 N_BD;
# d = Vero vivo plus vs complementary-minus depth similarity at Fig2-c windows
# (N_BD). Direction matches RNAforester:
# plus[s:e] vs rev(minus_rc[L+1-e : L+1-s]). Gene = median of in-gene genome windows.
# icSHAPE vs sequence (fig_f_core) is Figure 2f, not composed here.
# Bottom row: b Huh7 N_BD; c plus vs minus reactivity violins; d depth similarity.
# Conserved-module panels are drawn by plot_fig2_modules.R.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(ggsignif)
  library(rstatix)
  library(grid)
  library(extrafont)
  library(scales)
})
caller_compose <- exists("COMPOSE_ONLY", inherits = FALSE) && isTRUE(COMPOSE_ONLY)
Sys.setenv(R_GSCMD = "/usr/bin/gs")
extrafont::loadfonts(device = "pdf", quiet = TRUE)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Cannot resolve script path from --file")
}
cell_root <- .ebov_cell_root()
crowns_tabs <- file.path(.ebov_data_here, "crowns_tables")
pipe_dir <- file.path(.ebov_data_here, "shape_out")
gtab_dir <- file.path(.ebov_data_here, "gtab")
figs_dir <- file.path(cell_root, "figs")
tabs_dir <- file.path(cell_root, "tables")
dir.create(figs_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabs_dir, recursive = TRUE, showWarnings = FALSE)

GENOME_LEN <- 18959L
FLANK <- 100L
GENOME_WIN <- 201L
GENOME_STEP <- 100L
MIN_WIN <- 150L
COL_PLUS <- "#2F6DB3"
COL_MINUS <- "#C23B32"
COL_CONS <- "#2E7D32"
VP35_START <- 3032L
VP35_END <- 4407L
VP35_SS_END <- 3280L
SCALE_COLS <- c(Genome = "#9AA0A6", Gene = "#A7C4DE", TSS = "#F2C4B0")
GENES <- tibble::tibble(
  gene = c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L"),
  tss = c(56L, 3032L, 4390L, 5900L, 8288L, 9885L, 11501L),
  tts = c(3026L, 4407L, 5894L, 8305L, 9740L, 11518L, 18282L)
)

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
      plot.title = element_text(size = base_size, face = "bold", family = "Arial", hjust = 0),
      panel.grid = element_blank(),
      plot.margin = margin(1.5, 3, 1, 2)
    )
}

save_pub <- function(plot, filename, width_mm = 183, height_mm = 190, dpi = 600) {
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

plus_to_minus <- function(pos) GENOME_LEN - as.integer(pos) + 1L

iter_genome_windows <- function() {
  start <- 1L
  out <- list()
  repeat {
    end <- min(GENOME_LEN, start + GENOME_WIN - 1L)
    if (end - start + 1L >= MIN_WIN) {
      out[[length(out) + 1L]] <- c(start, end)
    }
    if (end >= GENOME_LEN) {
      break
    }
    start <- start + GENOME_STEP
  }
  out
}

parse_gtab_nbd <- function(path) {
  raw <- readLines(path, warn = FALSE)
  body <- raw[!startsWith(raw, "@") & nzchar(raw)]
  y <- rep(NA_real_, GENOME_LEN)
  for (line in body) {
    f <- strsplit(line, "\t", fixed = TRUE)[[1]]
    pos <- suppressWarnings(as.integer(f[3]))
    nbd <- if (length(f) >= 12L && !nzchar(f[4])) {
      suppressWarnings(as.numeric(f[7]))
    } else {
      suppressWarnings(as.numeric(f[6]))
    }
    if (is.finite(pos) && pos >= 1L && pos <= GENOME_LEN) {
      y[pos] <- nbd
    }
  }
  y
}

parse_out <- function(path) {
  fields <- strsplit(readLines(path, n = 1L, warn = FALSE), "\t", fixed = TRUE)[[1]]
  y <- suppressWarnings(as.numeric(fields[-(1:3)]))
  if (length(y) != GENOME_LEN) {
    stop("icSHAPE .out length ", length(y), " != ", GENOME_LEN, ": ", path)
  }
  y
}

window_r <- function(plus, minus_rc, start, end) {
  minus_s <- plus_to_minus(end)
  minus_e <- plus_to_minus(start)
  a <- plus[start:end]
  b <- rev(minus_rc[minus_s:minus_e])
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 10L) {
    return(NA_real_)
  }
  suppressWarnings(cor(a[ok], b[ok], method = "spearman"))
}

window_in_gene <- function(start, end) {
  hit <- GENES$gene[start >= GENES$tss & end <= GENES$tts]
  if (length(hit) == 0L) {
    return(NA_character_)
  }
  hit[[1]]
}

scale_from_profiles <- function(plus, minus_rc, metric) {
  genome_wins <- iter_genome_windows()
  genome_rows <- lapply(genome_wins, function(w) {
    tibble::tibble(
      id = sprintf("genome_%d_%d", w[1], w[2]),
      group = "genome",
      gene = window_in_gene(w[1], w[2]),
      plus_start = w[1],
      plus_end = w[2],
      minus_start = plus_to_minus(w[2]),
      minus_end = plus_to_minus(w[1]),
      score = window_r(plus, minus_rc, w[1], w[2])
    )
  })
  tss_tts_rows <- lapply(seq_len(nrow(GENES)), function(i) {
    lapply(c("TSS", "TTS"), function(lm) {
      center <- if (lm == "TSS") GENES$tss[i] else GENES$tts[i]
      start <- max(1L, center - FLANK)
      end <- min(GENOME_LEN, center + FLANK)
      tibble::tibble(
        id = paste0(GENES$gene[i], "_", lm),
        group = "tss_tts",
        gene = GENES$gene[i],
        plus_start = start,
        plus_end = end,
        minus_start = plus_to_minus(end),
        minus_end = plus_to_minus(start),
        score = window_r(plus, minus_rc, start, end)
      )
    })
  })
  genome_df <- bind_rows(genome_rows)
  tss_df <- bind_rows(tss_tts_rows)
  gene_df <- genome_df %>%
    filter(!is.na(.data$gene), is.finite(.data$score)) %>%
    group_by(.data$gene) %>%
    summarise(
      id = paste0("gene_", .data$gene[1]),
      group = "gene",
      plus_start = NA_integer_,
      plus_end = NA_integer_,
      minus_start = NA_integer_,
      minus_end = NA_integer_,
      score = as.numeric(median(.data$score)),
      n_windows = n(),
      .groups = "drop"
    )
  bind_rows(
    genome_df %>% mutate(n_windows = NA_integer_),
    tss_df %>% mutate(n_windows = NA_integer_),
    gene_df
  ) %>%
    mutate(metric = metric, ok = is.finite(.data$score))
}

# --- a: eight tracks ----------------------------------------------------------
FIG2S1_COMPOSE <- TRUE
source(.ebov_script("plot_figS2_tracks.R"), local = TRUE)
fig_a <- fig_s1 +
  theme(plot.background = element_rect(fill = "white", colour = NA))

# --- b/c: evidence coverage tracks -------------------------------------------
track <- read_tsv(
  file.path(crowns_tabs, "plus_minus_depth_track_bin50_cells.tsv"),
  show_col_types = FALSE
) %>%
  mutate(
    cell = factor(toupper(.data$cell), levels = c("HUH7", "VERO"), labels = c("Huh7.5.1", "Vero")),
    condition = factor(
      .data$condition,
      levels = c("vivo", "vitro"),
      labels = c("in vivo", "in vitro")
    ),
    strand = factor(.data$strand, levels = c("plus", "minus"))
  )

make_cov <- function(which_cell, show_legend = FALSE, show_y = TRUE) {
  dat <- filter(track, .data$cell == which_cell)
  ggplot(dat, aes(x = .data$bin_mid / 1000, y = .data$N_BD_mean, colour = .data$strand)) +
    geom_line(linewidth = 0.28) +
    scale_y_log10(
      breaks = c(1e3, 1e4, 1e5),
      labels = scales::trans_format("log10", scales::math_format(10^.x))
    ) +
    scale_colour_manual(
      values = c(plus = COL_PLUS, minus = COL_MINUS),
      labels = c(plus = "positive-sense", minus = "negative-sense"),
      name = NULL
    ) +
    scale_x_continuous(expand = expansion(mult = 0.01)) +
    facet_grid(condition ~ ., scales = "free_y") +
    labs(
      x = "Genome (kb)",
      y = if (show_y) "Mean depth / 50 nt" else NULL,
      title = which_cell
    ) +
    theme_qc(base_size = 6.2) +
    theme(
      strip.text = element_text(size = 5.6, face = "italic", family = "Arial"),
      strip.background = element_blank(),
      legend.position = if (show_legend) "top" else "none",
      legend.direction = "horizontal",
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(2, 3, 2, 2)
    )
}

fig_b <- make_cov("Huh7.5.1", show_legend = TRUE, show_y = TRUE)
fig_c <- make_cov("Vero", show_legend = FALSE, show_y = FALSE)

# --- d/e: same windows / same direction as Fig2 c -----------------------------
depth_plus <- parse_gtab_nbd(file.path(gtab_dir, "vero_ebola_invivo_plus_w20.gTab"))
depth_minus <- parse_gtab_nbd(file.path(gtab_dir, "vero_ebola_invivo_minus_w20.gTab"))
react_plus <- parse_out(file.path(pipe_dir, "vero_ebola_invivo_plus_w20.out"))
react_minus <- parse_out(file.path(pipe_dir, "vero_ebola_invivo_minus_w20.out"))

sim_depth <- scale_from_profiles(depth_plus, depth_minus, "depth")
sim_react <- scale_from_profiles(react_plus, react_minus, "reactivity")
write_tsv(sim_depth, file.path(tabs_dir, "vero_vivo_depth_similarity_by_scale.tsv"))
write_tsv(sim_react, file.path(tabs_dir, "vero_vivo_reactivity_similarity_by_scale.tsv"))

plot_sim <- function(dat, ylab, pw_name) {
  plotted <- dat %>%
    filter(.data$ok, is.finite(.data$score)) %>%
    filter(!(.data$group == "tss_tts" & !grepl("_TSS$", .data$id))) %>%
    mutate(
      scale = factor(
        .data$group,
        levels = c("genome", "gene", "tss_tts"),
        labels = c("Genome", "Gene", "TSS")
      )
    )
  pw <- plotted %>%
    wilcox_test(score ~ scale, p.adjust.method = "BH") %>%
    add_significance("p.adj")
  write_tsv(pw, file.path(tabs_dir, pw_name))
  star_of <- function(g1, g2) {
    hit <- pw$group1 == g1 & pw$group2 == g2
    lab <- pw$p.adj.signif[hit]
    if (length(lab) != 1L) {
      stop("Missing pairwise label: ", g1, " vs ", g2)
    }
    lab
  }
  y_top <- max(plotted$score, na.rm = TRUE)
  y_bot <- min(plotted$score, na.rm = TRUE)
  pad <- max(0.18, 0.22 * diff(c(y_bot, y_top)))
  ggplot(plotted, aes(x = .data$scale, y = .data$score, fill = .data$scale)) +
    geom_hline(yintercept = 0, colour = "#888888", linewidth = 0.28) +
    geom_boxplot(outlier.shape = NA, width = 0.58, colour = "black", linewidth = 0.32, alpha = 0.88) +
    geom_jitter(aes(colour = .data$scale), width = 0.16, height = 0, size = 0.72, alpha = 0.78, stroke = 0.18) +
    geom_signif(
      comparisons = list(c("Genome", "Gene"), c("Gene", "TSS"), c("Genome", "TSS")),
      annotations = c(star_of("Genome", "Gene"), star_of("Gene", "TSS"), star_of("Genome", "TSS")),
      y_position = y_top + pad * c(0.15, 0.55, 0.95),
      tip_length = 0.008,
      vjust = -0.05,
      textsize = 1.90,
      size = 0.28,
      family = "Arial",
      colour = "black"
    ) +
    scale_fill_manual(values = SCALE_COLS, guide = "none") +
    scale_colour_manual(values = SCALE_COLS, guide = "none") +
    scale_x_discrete(labels = c(Genome = "All", Gene = "Gene", TSS = "TSS")) +
    coord_cartesian(ylim = c(y_bot - 0.04 * pad, y_top + pad * 1.25), clip = "off") +
    labs(x = NULL, y = ylab) +
    theme_qc(base_size = 5.8) +
    theme(
      axis.text.x = element_text(size = 5.2, angle = 35, hjust = 1, vjust = 1),
      plot.margin = margin(2.4, 1.2, 1.6, 1.2, unit = "mm"),
      plot.title = element_blank()
    )
}

fig_d_core <- plot_sim(sim_depth, "Depth similarity", "vero_vivo_depth_similarity_pairwise_wilcox.tsv")
fig_e_core <- plot_sim(sim_react, "Reactivity similarity", "vero_vivo_reactivity_similarity_pairwise_wilcox.tsv")

forester <- read_tsv(
  Sys.getenv(
    "FIG2_FORESTER_TSV",
    unset = file.path(tabs_dir, "vero_vivo_rnaforester_by_scale.tsv")
  ),
  show_col_types = FALSE
)
noshape <- read_tsv(
  Sys.getenv(
    "FIG2_NOSHAPE_TSV",
    unset = file.path(tabs_dir, "vero_noshape_rnaforester_by_scale.tsv")
  ),
  show_col_types = FALSE
) %>%
  mutate(
    ok = as.logical(.data$ok),
    score = as.numeric(.data$score)
  )
g_wide <- forester %>%
  filter(.data$group == "tss_tts", grepl("_TSS$", .data$id), is.finite(.data$score)) %>%
  transmute(id = .data$id, icSHAPE = as.numeric(.data$score)) %>%
  inner_join(
    noshape %>%
      filter(.data$group == "tss_tts", grepl("_TSS$", .data$id), .data$ok %in% TRUE, is.finite(.data$score)) %>%
      transmute(id = .data$id, Sequence = as.numeric(.data$score)),
    by = "id"
  )
write_tsv(
  g_wide,
  Sys.getenv(
    "FIG2_SHAPE_VS_NOSHAPE",
    unset = file.path(tabs_dir, "vero_tss_tts_shape_vs_noshape.tsv")
  )
)
f_df <- g_wide %>%
  tidyr::pivot_longer(
    cols = c("icSHAPE", "Sequence"),
    names_to = "method",
    values_to = "score"
  ) %>%
  mutate(method = factor(.data$method, levels = c("icSHAPE", "Sequence")))
f_pw <- f_df %>%
  wilcox_test(score ~ method, paired = TRUE) %>%
  add_significance("p")
write_tsv(
  f_pw,
  Sys.getenv(
    "FIG2_SHAPE_VS_NOSHAPE_WILCOX",
    unset = file.path(tabs_dir, "vero_tss_tts_shape_vs_noshape_wilcox.tsv")
  )
)
f_star <- if (nrow(f_pw) == 1L) f_pw$p.signif[[1]] else stop("f paired Wilcoxon missing")
f_cols <- c(icSHAPE = "#F2C4B0", Sequence = "#9AA0A6")
f_y_top <- max(f_df$score, na.rm = TRUE)
f_y_bot <- min(f_df$score, na.rm = TRUE)
f_pad <- max(0.18, 0.22 * diff(c(f_y_bot, f_y_top)))
fig_f_core <- ggplot(f_df, aes(x = .data$method, y = .data$score, fill = .data$method)) +
  geom_hline(yintercept = 0, colour = "#888888", linewidth = 0.28) +
  geom_boxplot(outlier.shape = NA, width = 0.58, colour = "black", linewidth = 0.32, alpha = 0.88) +
  geom_jitter(aes(colour = .data$method), width = 0.14, height = 0, size = 0.80, alpha = 0.82, stroke = 0.18) +
  geom_signif(
    comparisons = list(c("icSHAPE", "Sequence")),
    annotations = f_star,
    y_position = f_y_top + f_pad * 0.35,
    tip_length = 0.012,
    vjust = -0.05,
    textsize = 1.90,
    size = 0.28,
    family = "Arial",
    colour = "black"
  ) +
  scale_fill_manual(values = f_cols, guide = "none") +
  scale_colour_manual(values = f_cols, guide = "none") +
  coord_cartesian(ylim = c(f_y_bot - 0.04 * f_pad, f_y_top + f_pad * 0.85), clip = "off") +
  labs(x = NULL, y = "Structure similarity") +
  theme_qc(base_size = 5.8) +
  theme(
    axis.text.x = element_text(size = 5.2, angle = 35, hjust = 1, vjust = 1),
    plot.margin = margin(2.4, 1.2, 1.6, 1.2, unit = "mm"),
    plot.title = element_blank()
  )

wrap_tag <- function(p, tag, plot_w = 0.70, plot_x = NULL, plot_h = 1, plot_y = NULL) {
  if (is.null(plot_x)) {
    plot_x <- (1 - plot_w) / 2
  }
  if (is.null(plot_y)) {
    plot_y <- (1 - plot_h) / 2
  }
  ggdraw() +
    theme(plot.background = element_rect(fill = "white", colour = NA)) +
    draw_plot(p, x = plot_x, y = plot_y, width = plot_w, height = plot_h) +
    draw_label(tag, x = 0.002, y = 0.995, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial")
}

delta_spec <- tibble::tribble(
  ~cell, ~strand, ~vivo_file, ~vitro_file, ~vivo_sid, ~vitro_sid,
  "Huh7.5.1", "positive-sense", "huh7_ebola_invivo_plus_w20.out", "huh7_ebola_invitro_plus_w20.out", "huh7_vivo_plus", "huh7_vitro_plus",
  "Huh7.5.1", "negative-sense", "huh7_ebola_invivo_minus_w20.out", "huh7_ebola_invitro_minus_w20.out", "huh7_vivo_minus", "huh7_vitro_minus",
  "Vero E6", "positive-sense", "vero_ebola_invivo_plus_w20.out", "vero_ebola_invitro_plus_w20.out", "vero_vivo_plus", "vero_vitro_plus",
  "Vero E6", "negative-sense", "vero_ebola_invivo_minus_w20.out", "vero_ebola_invitro_minus_w20.out", "vero_vivo_minus", "vero_vitro_minus"
)
delta_site <- bind_rows(lapply(seq_len(nrow(delta_spec)), function(i) {
  vivo <- parse_out(file.path(pipe_dir, delta_spec$vivo_file[i]))
  vitro <- parse_out(file.path(pipe_dir, delta_spec$vitro_file[i]))
  vivo_paired <- parse_maxexpect_paired(
    fold_dot(sub("\\.out$", "", delta_spec$vivo_file[i]))
  )
  vitro_paired <- parse_maxexpect_paired(
    fold_dot(sub("\\.out$", "", delta_spec$vitro_file[i]))
  )
  ok <- is.finite(vivo) & is.finite(vitro)
  both <- dplyr::case_when(
    vivo_paired & vitro_paired ~ "Paired",
    !vivo_paired & !vitro_paired ~ "Unpaired",
    TRUE ~ NA_character_
  )
  tibble::tibble(
    cell = delta_spec$cell[i],
    strand = delta_spec$strand[i],
    pos = which(ok),
    delta = (vivo - vitro)[ok],
    class = both[ok]
  )
})) %>%
  mutate(
    cell = factor(.data$cell, levels = c("Huh7.5.1", "Vero E6")),
    strand = factor(.data$strand, levels = c("positive-sense", "negative-sense")),
    class = factor(.data$class, levels = c("Unpaired", "Paired"))
  )
delta_pw <- delta_site %>%
  group_by(.data$cell, .data$strand) %>%
  summarise(
    n = dplyr::n(),
    median = median(.data$delta),
    p = stats::wilcox.test(.data$delta, mu = 0, exact = FALSE)$p.value,
    .groups = "drop"
  )
write_tsv(delta_pw, file.path(tabs_dir, "fig2s1_deltashape_vivo_minus_vitro.tsv"))
delta_class <- delta_site %>%
  filter(!is.na(.data$class)) %>%
  group_by(.data$cell, .data$strand, .data$class) %>%
  summarise(
    n = dplyr::n(),
    median = median(.data$delta),
    p = stats::wilcox.test(.data$delta, mu = 0, exact = FALSE)$p.value,
    .groups = "drop"
  )
write_tsv(delta_class, file.path(tabs_dir, "fig2s1_deltashape_by_pairing.tsv"))
delta_vero <- delta_site %>% filter(.data$cell == "Vero E6")
delta_vero_pw <- delta_pw %>% filter(.data$cell == "Vero E6")
delta_vero_class <- delta_class %>% filter(.data$cell == "Vero E6")
delta_paired <- inner_join(
  delta_vero %>%
    filter(.data$strand == "positive-sense") %>%
    select(pos, delta_plus = delta),
  delta_vero %>%
    filter(.data$strand == "negative-sense") %>%
    transmute(pos = GENOME_LEN - .data$pos + 1L, delta_minus = .data$delta),
  by = "pos"
)
delta_wt <- stats::wilcox.test(
  delta_paired$delta_plus,
  delta_paired$delta_minus,
  paired = TRUE,
  exact = FALSE
)
delta_star <- dplyr::case_when(
  delta_wt$p.value <= 1e-4 ~ "****",
  delta_wt$p.value <= 1e-3 ~ "***",
  delta_wt$p.value <= 1e-2 ~ "**",
  delta_wt$p.value <= 5e-2 ~ "*",
  TRUE ~ "ns"
)
write_tsv(
  tibble::tibble(
    comparison = "positive-sense vs negative-sense",
    coordinate = "plus-strand",
    test = "paired Wilcoxon",
    n = nrow(delta_paired),
    statistic = unname(delta_wt$statistic),
    p = delta_wt$p.value,
    p_signif = delta_star,
    median_positive = median(delta_paired$delta_plus),
    median_negative = median(delta_paired$delta_minus),
    median_paired_diff = median(delta_paired$delta_plus - delta_paired$delta_minus)
  ),
  file.path(tabs_dir, "fig2s1_deltashape_vero_plus_vs_minus_wilcox.tsv")
)
delta_x <- c(
  "positive-sense" = sprintf(
    "positive\n%+.3f",
    delta_vero_pw$median[delta_vero_pw$strand == "positive-sense"]
  ),
  "negative-sense" = sprintf(
    "negative\n%+.3f",
    delta_vero_pw$median[delta_vero_pw$strand == "negative-sense"]
  )
)
delta_y <- "deltaSHAPE (<i>in vivo</i> - <i>in vitro</i>)"
delta_theme <- theme(
  axis.title.y = ggtext::element_markdown(size = 5.2, family = "Arial", colour = "black"),
  strip.text = element_text(size = 5.2, family = "Arial", colour = "black"),
  strip.background = element_blank(),
  plot.margin = margin(1.4, 1.0, 1.0, 1.0)
)
fig_pm_react <- ggplot(delta_vero, aes(x = .data$strand, y = .data$delta, fill = .data$strand)) +
  geom_hline(yintercept = 0, colour = "#888888", linewidth = 0.28) +
  geom_violin(
    data = dplyr::filter(delta_vero, .data$delta <= 0.74),
    linewidth = 0.15,
    colour = "black",
    scale = "width",
    width = 0.62
  ) +
  geom_boxplot(
    width = 0.08,
    outlier.shape = NA,
    fill = "white",
    colour = "black",
    linewidth = 0.15
  ) +
  geom_signif(
    comparisons = list(c("positive-sense", "negative-sense")),
    annotations = delta_star,
    y_position = 0.86,
    tip_length = 0.012,
    vjust = -0.15,
    textsize = 2.4,
    size = 0.28,
    family = "Arial",
    colour = "black"
  ) +
  scale_fill_manual(
    values = c("positive-sense" = COL_PLUS, "negative-sense" = COL_MINUS),
    guide = "none"
  ) +
  scale_x_discrete(labels = delta_x) +
  coord_cartesian(ylim = c(-0.85, 1.05)) +
  facet_grid(. ~ cell) +
  labs(x = NULL, y = delta_y) +
  theme_qc(base_size = 5.4) +
  delta_theme +
  theme(axis.text.x = element_text(size = 4.4, family = "Arial", colour = "black", lineheight = 0.9))
fig_pm_pair <- ggplot(
  delta_vero_class,
  aes(x = .data$class, y = .data$median, fill = .data$strand)
) +
  geom_hline(yintercept = 0, colour = "#888888", linewidth = 0.28) +
  geom_col(
    position = position_dodge(width = 0.72),
    width = 0.64,
    colour = "black",
    linewidth = 0.2
  ) +
  geom_text(
    aes(
      label = sprintf("%.2f", .data$median),
      group = .data$strand,
      vjust = ifelse(.data$median >= 0, -0.35, 1.25)
    ),
    position = position_dodge(width = 0.72),
    size = 1.6,
    family = "Arial",
    colour = "black"
  ) +
  scale_fill_manual(
    values = c("positive-sense" = COL_PLUS, "negative-sense" = COL_MINUS),
    labels = c("positive-sense" = "positive", "negative-sense" = "negative"),
    name = NULL
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.22))) +
  facet_grid(. ~ cell) +
  labs(x = NULL, y = delta_y) +
  theme_qc(base_size = 5.4) +
  delta_theme +
  theme(
    axis.text.x = element_text(size = 4.6, family = "Arial", colour = "black"),
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.direction = "vertical",
    legend.key.size = unit(1.8, "mm"),
    legend.text = element_text(size = 3.8, family = "Arial"),
    legend.background = element_blank(),
    legend.margin = margin(0, 0, 0, 0),
    legend.spacing.y = unit(0.2, "mm")
  )

fig_b_block <- wrap_tag(fig_b, "b", plot_w = 0.94)
fig_c_react <- wrap_tag(fig_pm_react, "c", plot_w = 0.96, plot_h = 0.96)
fig_d_pair <- wrap_tag(fig_pm_pair, "d", plot_w = 0.96, plot_h = 0.96)
fig_e_depth <- wrap_tag(fig_d_core, "e", plot_w = 0.86, plot_x = 0.12)
fig_e_block <- wrap_tag(fig_f_core, "e", plot_w = 0.84, plot_x = 0.14)

fig_out <- plot_grid(
  fig_a,
  plot_grid(
    fig_b_block,
    fig_c_react,
    fig_d_pair,
    fig_e_depth,
    NULL,
    nrow = 1,
    rel_widths = c(
      1.15 * 0.6,
      0.58 * 0.6,
      0.64 * 0.5,
      0.55,
      0.132 + 0.58 * 0.4 + 0.64 * 0.5
    )
  ),
  ncol = 1,
  rel_heights = c(1.89, 0.56)
)

if (!caller_compose) {
  save_pub(fig_out, "fig_ebov_fig2_s1", width_mm = 183, height_mm = 149)
  message("Wrote Figure S2 to ", figs_dir)
}
message(sprintf(
  "windows genome=%d tss=%d gene=%d; depth med G/gene/TSS=%.3f/%.3f/%.3f; react med=%.3f/%.3f/%.3f",
  sum(sim_depth$group == "genome" & sim_depth$ok),
  sum(sim_depth$group == "tss_tts" & grepl("_TSS$", sim_depth$id) & sim_depth$ok),
  sum(sim_depth$group == "gene" & sim_depth$ok),
  median(sim_depth$score[sim_depth$group == "genome"], na.rm = TRUE),
  median(sim_depth$score[sim_depth$group == "gene"], na.rm = TRUE),
  median(sim_depth$score[sim_depth$group == "tss_tts" & grepl("_TSS$", sim_depth$id)], na.rm = TRUE),
  median(sim_react$score[sim_react$group == "genome"], na.rm = TRUE),
  median(sim_react$score[sim_react$group == "gene"], na.rm = TRUE),
  median(sim_react$score[sim_react$group == "tss_tts" & grepl("_TSS$", sim_react$id)], na.rm = TRUE)
))
