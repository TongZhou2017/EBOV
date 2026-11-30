#!/usr/bin/env Rscript
# Figure S2 a: gene + 8 icSHAPE-pipe tracks, with a matching
# unpaired/paired violin (own MaxExpect, gTab N_BD >= 100) and AUC.
# Track display: minus = rev(v_2mut). Violin pairing stays native.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(dplyr)
  library(readr)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Cannot resolve script path from --file")
}
cell_root <- .ebov_cell_root()

COMPOSE_ONLY <- TRUE
source(.ebov_script("plot_fig2_tracks.R"), local = FALSE)

gtab_dir <- file.path(.ebov_data_here, "gtab")
fold_root <- file.path(.ebov_data_here, "crowns")
tabs_dir <- file.path(cell_root, "tables")
dir.create(tabs_dir, recursive = TRUE, showWarnings = FALSE)

MIN_DEPTH <- 100
COL_UNPAIRED <- "#6B9AC4"
COL_PAIRED <- "#7CB87A"

pipe_huh7_minus_vivo <- parse_icshape_out(
  file.path(pipe_dir, "huh7_ebola_invivo_minus_w20.out"),
  reverse = TRUE
)
pipe_huh7_minus_vitro <- parse_icshape_out(
  file.path(pipe_dir, "huh7_ebola_invitro_minus_w20.out"),
  reverse = TRUE
)
pipe_vero_plus_vitro <- parse_icshape_out(
  file.path(pipe_dir, "vero_ebola_invitro_plus_w20.out")
)
pipe_vero_minus_vitro <- parse_icshape_out(
  file.path(pipe_dir, "vero_ebola_invitro_minus_w20.out"),
  reverse = TRUE
)

track_spec <- list(
  list(
    lab = "Huh7.5.1 <i>in vivo</i> (+)",
    y = plus_vivo_ic,
    stem = "huh7_ebola_invivo_plus_w20",
    sid = "huh7_vivo_plus"
  ),
  list(
    lab = "Huh7.5.1 <i>in vitro</i> (+)",
    y = plus_vitro_ic,
    stem = "huh7_ebola_invitro_plus_w20",
    sid = "huh7_vitro_plus"
  ),
  list(
    lab = "Vero <i>in vivo</i> (+)",
    y = build_smooth_y(pipe_vero_plus_vivo),
    stem = "vero_ebola_invivo_plus_w20",
    sid = "vero_vivo_plus"
  ),
  list(
    lab = "Vero <i>in vitro</i> (+)",
    y = build_smooth_y(pipe_vero_plus_vitro),
    stem = "vero_ebola_invitro_plus_w20",
    sid = "vero_vitro_plus"
  ),
  list(
    lab = "Huh7.5.1 <i>in vivo</i> (\u2212)",
    y = build_smooth_y(pipe_huh7_minus_vivo),
    stem = "huh7_ebola_invivo_minus_w20",
    sid = "huh7_vivo_minus"
  ),
  list(
    lab = "Huh7.5.1 <i>in vitro</i> (\u2212)",
    y = build_smooth_y(pipe_huh7_minus_vitro),
    stem = "huh7_ebola_invitro_minus_w20",
    sid = "huh7_vitro_minus"
  ),
  list(
    lab = "Vero <i>in vivo</i> (\u2212)",
    y = minus_vivo_ic,
    stem = "vero_ebola_invivo_minus_w20",
    sid = "vero_vivo_minus"
  ),
  list(
    lab = "Vero <i>in vitro</i> (\u2212)",
    y = build_smooth_y(pipe_vero_minus_vitro),
    stem = "vero_ebola_invitro_minus_w20",
    sid = "vero_vitro_minus"
  )
)

parse_maxexpect_paired <- function(path) {
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines) & !startsWith(lines, ">")]
  is_dbn <- vapply(lines, function(s) {
    all(strsplit(s, "", fixed = TRUE)[[1]] %in% c(".", "(", ")", "[", "]", "{", "}", "<", ">"))
  }, logical(1))
  dbn <- if (any(is_dbn)) lines[which(is_dbn)[1]] else lines[length(lines)]
  if (nchar(dbn) != GENOME_LEN) {
    stop("MaxExpect length ", nchar(dbn), " != ", GENOME_LEN, ": ", path)
  }
  strsplit(dbn, "", fixed = TRUE)[[1]] %in% c("(", ")", "[", "]", "{", "}", "<", ">")
}

if (!exists("parse_gtab_nbd", mode = "function")) {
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
}

mw_auc <- function(pos, neg) {
  pos <- pos[is.finite(pos)]
  neg <- sort(neg[is.finite(neg)])
  if (!length(pos) || !length(neg)) {
    return(NA_real_)
  }
  n_lt <- findInterval(pos, neg, left.open = TRUE)
  n_le <- findInterval(pos, neg, left.open = FALSE)
  mean(n_lt + 0.5 * (n_le - n_lt)) / length(neg)
}

fold_dot <- function(stem) {
  root <- file.path(.ebov_data_here, "folds")
  key <- sub("_ebola_", "_", sub("_w20$", "", stem))
  if (grepl("_minus$", key)) {
    # .out is read unreversed, so pairing stays in minus-genome coordinates.
    file.path(
      root, "dots_maxexpect_rc", key,
      "genome_w5000_s4000_md400.dot"
    )
  } else {
    file.path(
      root, "dots_maxexpect", key,
      "genome_w5000_s4000_md400.dot"
    )
  }
}

load_fold_violin <- function(stem, sid) {
  y <- parse_icshape_out(file.path(pipe_dir, paste0(stem, ".out")), reverse = FALSE)
  depth <- parse_gtab_nbd(file.path(gtab_dir, paste0(stem, ".gTab")))
  dot_path <- if (Sys.getenv("FIG2_AUC_DOTS", unset = "") == "folds") {
    fold_dot(stem)
  } else {
    file.path(fold_root, sid, "sun_aligned/tables/genome_maxexpect.dot")
  }
  paired <- parse_maxexpect_paired(dot_path)
  ok <- is.finite(y) & is.finite(depth) & depth >= MIN_DEPTH
  df <- tibble(
    reactivity = y[ok],
    status = factor(
      ifelse(paired[ok], "paired", "unpaired"),
      levels = c("unpaired", "paired")
    )
  )
  pos <- df$reactivity[df$status == "unpaired"]
  neg <- df$reactivity[df$status == "paired"]
  wt <- suppressWarnings(stats::wilcox.test(pos, neg, alternative = "greater", exact = FALSE))
  attr(df, "n_unpaired") <- length(pos)
  attr(df, "n_paired") <- length(neg)
  attr(df, "auc") <- mw_auc(pos, neg)
  attr(df, "pval") <- unname(wt$p.value)
  attr(df, "median_unpaired") <- stats::median(pos)
  attr(df, "median_paired") <- stats::median(neg)
  attr(df, "n_pairs_structure") <- as.integer(sum(paired) %/% 2L)
  df
}

fmt_p <- function(p) {
  if (!is.finite(p)) {
    return("NA")
  }
  if (p < 1e-300) {
    return("<1e-300")
  }
  format(p, digits = 2, scientific = TRUE)
}

plot_violin_header <- function(tag = NULL) {
  ggplot() +
    annotate(
      "text",
      x = 0.5,
      y = 0.5,
      label = "vs MaxExpect",
      hjust = 0.5,
      vjust = 0.5,
      size = 1.70,
      family = "Arial"
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(tag = tag) +
    theme_void() +
    theme(
      plot.tag = element_text(size = 8, face = "bold", family = "Arial"),
      plot.margin = margin(0.4, 0.6, 0.4, 0.4, unit = "mm")
    )
}

plot_fold_violin <- function(df, show_x = FALSE) {
  ggplot(df, aes(x = .data$status, y = .data$reactivity, fill = .data$status)) +
    geom_violin(linewidth = 0.15, colour = "black") +
    geom_boxplot(
      width = 0.12,
      outlier.shape = NA,
      fill = "white",
      colour = "black",
      linewidth = 0.15
    ) +
    scale_fill_manual(
      values = c(unpaired = COL_UNPAIRED, paired = COL_PAIRED),
      guide = "none"
    ) +
    scale_x_discrete(labels = c(unpaired = "Unpaired", paired = "Paired")) +
    scale_y_continuous(breaks = c(0, 1)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = NULL) +
    theme_qc(base_size = 5.0) +
    theme(
      legend.position = "none",
      plot.title = element_blank(),
      axis.text.y = element_text(size = 3.4, family = "Arial", colour = "black"),
      axis.text.x = if (isTRUE(show_x)) {
        element_text(size = 4.0, angle = 35, hjust = 1, vjust = 1, family = "Arial", colour = "black")
      } else {
        element_blank()
      },
      axis.ticks.x = if (isTRUE(show_x)) {
        element_line(linewidth = 0.28, colour = "black")
      } else {
        element_blank()
      },
      axis.title = element_blank(),
      plot.margin = margin(0.4, 0.6, if (isTRUE(show_x)) 4.6 else 0.3, 0.4, unit = "mm")
    )
}

plot_auc <- function(df) {
  auc <- attr(df, "auc")
  ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0.50,
      label = sprintf("AUC\n%.3f", auc),
      hjust = 0,
      vjust = 0.5,
      size = 1.70,
      family = "Arial",
      lineheight = 0.92
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(0.3, 0.1, 0.3, 0.1, unit = "mm"))
}

show_x <- theme(
  axis.line.x = element_line(linewidth = 0.35, colour = "black"),
  axis.ticks.x = element_line(linewidth = 0.35, colour = "black"),
  axis.ticks.length = unit(1.0, "mm"),
  axis.text.x = element_text(size = 5.9, colour = "black"),
  axis.title.x = element_text(size = 6.5, family = "Arial"),
  plot.margin = margin(0.8, RIGHT_MM, 3.6, LEFT_MM, unit = "mm")
)

violins <- lapply(track_spec, function(item) {
  load_fold_violin(item$stem, item$sid)
})

qc <- bind_rows(lapply(seq_along(track_spec), function(i) {
  df <- violins[[i]]
  tibble(
    track = track_spec[[i]]$lab,
    sample = track_spec[[i]]$sid,
    depth_min = MIN_DEPTH,
    depth_source = "gTab N_BD",
    n_unpaired = attr(df, "n_unpaired"),
    n_paired = attr(df, "n_paired"),
    median_unpaired = attr(df, "median_unpaired"),
    median_paired = attr(df, "median_paired"),
    auc = attr(df, "auc"),
    mannwhitney_p_greater = attr(df, "pval"),
    n_pairs_structure = attr(df, "n_pairs_structure")
  )
}))
write_tsv(
  qc,
  Sys.getenv(
    "FIG2_AUC_TSV",
    unset = file.path(tabs_dir, "fig_ebov_fig2_s1_maxexpect_auc.tsv")
  )
)

compose_ab <- exists("FIG2S1_COMPOSE") && isTRUE(FIG2S1_COMPOSE)
if (compose_ab) {
  # plot_gene() closes over the panel-a environment, so the thicker bar
  # has to be written there. Figure 2a is already built and keeps the thin bar.
  BAR_H <- 0.26
  BAR_YM <- 0.44
  BAR_Y0 <- BAR_YM - BAR_H / 2
  BAR_Y1 <- BAR_YM + BAR_H / 2
  RULER_BASE <- 0.84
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
  penv <- environment(plot_gene)
  penv$BAR_Y0 <- BAR_Y0
  penv$BAR_H <- BAR_H
  penv$BAR_Y1 <- BAR_Y1
  penv$BAR_YM <- BAR_YM
  penv$RULER_BASE <- RULER_BASE
  penv$gene_bar_poly <- gene_bar_poly
  p_gene <- plot_gene()
  row_h <- c(0.70, rep(0.52, 7), 0.66)
  track_margin <- margin(0.35, RIGHT_MM, 0.35, LEFT_MM, unit = "mm")
} else {
  row_h <- c(0.48, rep(0.36, 7), 0.46)
  track_margin <- NULL
}
p_gene_use <- p_gene + hide_leg
if (!is.null(track_margin)) {
  p_gene_use <- p_gene_use + theme(plot.margin = track_margin)
}
cells <- list(
  track_lab(if (compose_ab) "Genome organization" else "Genes", tag = if (compose_ab) "a" else NULL),
  p_gene_use,
  plot_violin_header(tag = NULL),
  plot_spacer()
)
if (compose_ab) {
  cells <- c(cells, list(plot_spacer()))
}
for (i in seq_along(track_spec)) {
  last <- i == length(track_spec)
  p <- plot_stop(
    track_spec[[i]]$y,
    track_spec[[i]]$lab,
    show_legend = FALSE,
    label_covary = FALSE,
    show_covary = FALSE
  ) + hide_leg
  if (!is.null(track_margin) && !last) {
    p <- p + theme(plot.margin = track_margin)
  }
  if (last) {
    p <- p + labs(x = "Genomic position (nt)") + show_x
  }
  row <- list(
    track_lab(track_spec[[i]]$lab, rich = TRUE),
    p,
    plot_fold_violin(violins[[i]], show_x = last),
    plot_auc(violins[[i]])
  )
  if (compose_ab) {
    row <- c(row, list(plot_spacer()))
  }
  cells <- c(cells, row)
}

if (compose_ab) {
  fig_s1 <- wrap_plots(
    cells,
    ncol = 5,
    widths = c(0.26, 1.00, 0.26 * 0.60, 0.13 * 0.60, 0.39 * 0.40),
    heights = row_h
  )
} else {
  fig_s1 <- wrap_plots(
    cells,
    ncol = 4,
    widths = c(0.13, 1.00, 0.26, 0.13),
    heights = row_h
  )
}

fig_s1_eight <- fig_s1
if (!compose_ab) {
  save_pub(fig_s1_eight, "fig_ebov_fig2_s1_eight_tracks", width_mm = 183, height_mm = 136)
  message("Wrote Figure S2 tracks+violin to ", figs_dir)
}
print(qc)
