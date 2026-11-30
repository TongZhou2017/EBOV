#!/usr/bin/env Rscript
# Figure S3 composite.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(grid)
  library(extrafont)
  library(tidyr)
  library(ggtext)
  library(VennDiagram)
})
Sys.setenv(R_GSCMD = "/usr/bin/gs")
extrafont::loadfonts(device = "pdf", quiet = TRUE)
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagram")

out_root <- .ebov_data_here
tabs_dir <- file.path(out_root, "tables")
figs_dir <- file.path(Sys.getenv("EBOV_FIG_OUTPUT_DIR", unset = tempdir()), "figS3")
dir.create(figs_dir, recursive = TRUE, showWarnings = FALSE)

# Tracks/bars/lines/venn share these colors. Panel a drops Vero in vivo (already on main Fig 3).
COND_LEVELS <- c("Vero in vivo", "Vero in vitro", "Huh7 in vitro")
TRACK_LEVELS <- c("Vero in vitro", "Huh7 in vitro")
# Fig2 red/blue: minus #C23B32, plus #2F6DB3. Vero=red, Huh7=blue; vivo dark, vitro light.
COND_COLS <- c(
  "Vero in vivo" = "#C23B32",
  "Vero in vitro" = "#F5C4C0",
  "Huh7 in vitro" = "#7BA7D4"
)
FEAT_LEVELS <- c("5' UTR", "CDS", "3' UTR", "leader", "trailer", "intergenic")
LEN_NT <- c("5' UTR" = 1500, "CDS" = 14516, "3' UTR" = 2057)
DENS_LEVELS <- names(LEN_NT)
VENN_ORDER <- COND_LEVELS
FIG_W_MM <- 183
A_H_MM <- 30
BAND_GAP_MM <- 3.2
STAT_H_MM <- 50
ROW_SIDE_MM <- 1.2
STAT_GAP_MM <- 1.4
# b venn, c similarity, d counts, e per-kb lines. Huh7 in vivo dropped.
STAT_FRAC <- c(0.42, 0.19, 0.19, 0.20)
FIG_H_MM <- A_H_MM + BAND_GAP_MM + STAT_H_MM + 2

theme_qc <- function(base_size = 6.5) {
  theme_classic(base_size = base_size, base_family = "Arial") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks.length = unit(1.0, "mm"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, colour = "black"),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.margin = margin(1.2, 2.0, 0.8, 1.2),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size, face = "bold", family = "Arial")
    )
}
wrap_tag <- function(p, tag) {
  ggdraw() +
    theme(plot.background = element_rect(fill = "white", colour = NA)) +
    draw_plot(p, x = 0.012, y = 0.01, width = 0.976, height = 0.90) +
    draw_label(tag, x = 0.004, y = 0.995, hjust = 0, vjust = 1, size = 8, fontface = "bold", fontfamily = "Arial")
}
p_to_star <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
cond_html <- function(x) sub(" in (vivo|vitro)", "<br>*in \\1*", x)
cond_html_inline <- function(x) sub(" in (vivo|vitro)", " *in \\1*", x)

match_all <- read_tsv(file.path(tabs_dir, "fig_ebov_sx_four_match.tsv"), show_col_types = FALSE) %>%
  filter(.data$condition %in% COND_LEVELS) %>%
  mutate(
    condition = factor(.data$condition, levels = COND_LEVELS),
    feat = factor(.data$feat, levels = FEAT_LEVELS),
    mid = as.numeric(.data$mid),
    sim = as.numeric(.data$sim),
    span = as.integer(.data$span),
    left = as.integer(.data$left),
    right = as.integer(.data$right),
    cluster = as.integer(.data$cluster)
  )
if (anyNA(match_all$feat)) stop("Unassigned feature")
if (!all(match_all$span == match_all$right - match_all$left + 1L)) stop("span is not the interval length")
match_df <- match_all
match_tracks <- match_all %>%
  filter(.data$condition %in% TRACK_LEVELS) %>%
  mutate(condition = factor(as.character(.data$condition), levels = TRACK_LEVELS))

cluster_sets <- match_df %>%
  group_by(.data$cluster) %>%
  summarise(conds = list(as.character(.data$condition)), .groups = "drop")
contains <- function(names) vapply(cluster_sets$conds, function(x) all(names %in% x), logical(1))
venn_area <- vapply(VENN_ORDER, function(nm) sum(match_df$condition == nm), integer(1))
venn_n <- function(idx) sum(contains(VENN_ORDER[idx]))

cov <- read_tsv(
  file.path(out_root, "tables_strand", "genome_coverage.tsv"),
  show_col_types = FALSE
)
pct_of <- function(name) sprintf("%.1f%%", as.numeric(cov$coverage_percent[cov$condition == name]))

n_lane <- length(TRACK_LEVELS)
track_y <- setNames(n_lane:1, TRACK_LEVELS)
heat_df <- match_tracks %>% mutate(y = unname(track_y[as.character(.data$condition)]))
lane_df <- tibble::tibble(condition = TRACK_LEVELS, y = unname(track_y[TRACK_LEVELS]))
gene_bar <- tibble::tibble(
  name = c("leader", "NP", "VP35", "VP40", "GP", "VP30", "IG", "VP24", "L", "trailer"),
  x0 = c(1, 56, 3032, 4390, 5900, 8288, 9741, 9885, 11501, 18283),
  x1 = c(55, 3031, 4389, 5899, 8287, 9740, 9884, 11500, 18282, 18959),
  fill = c("#92B6CE", "#B7857C", "#6FA37F", "#DAD196", "#7B74A8", "#6B8EC4", "#E4E4E4", "#5A7DB7", "#34478C", "#1793D3")
) %>%
  mutate(mid = (.data$x0 + .data$x1) / 2, lab = ifelse(.data$x1 - .data$x0 >= 800, .data$name, ""))
fig_gene <- ggplot(gene_bar) +
  geom_rect(aes(xmin = .data$x0, xmax = .data$x1, ymin = 0, ymax = 1, fill = .data$name), colour = "white", linewidth = 0.15) +
  geom_text(aes(x = .data$mid, y = 0.5, label = .data$lab), size = 1.7, family = "Arial", colour = "white", fontface = "bold") +
  scale_fill_manual(values = setNames(gene_bar$fill, gene_bar$name), guide = "none") +
  scale_x_continuous(limits = c(1, 18959), expand = c(0, 0)) +
  scale_y_continuous(breaks = 0.5, labels = "Huh7 in vitro", expand = c(0, 0)) +
  theme_void(base_family = "Arial") +
  theme(axis.text.y = element_text(colour = "white", size = 5.4, family = "Arial"), plot.margin = margin(0, 8.0, 0, 1.2))
fig_heat <- ggplot() +
  geom_rect(data = lane_df, aes(xmin = 1, xmax = 18959, ymin = .data$y - 0.46, ymax = .data$y + 0.46), fill = "#F3F3F3", colour = NA) +
  geom_rect(
    data = heat_df,
    aes(xmin = .data$left, xmax = .data$right, ymin = .data$y - 0.38, ymax = .data$y + 0.38, fill = .data$sim),
    colour = NA
  ) +
  scale_fill_gradient(
    low = "#F8E0DE", high = "#C23B32", limits = c(0.65, 1),
    oob = scales::squish, name = "Structure\nsimilarity",
    breaks = c(0.65, 0.8, 1), labels = c("0.65", "0.80", "1.00")
  ) +
  scale_x_continuous(
    limits = c(1, 18959), expand = c(0, 0),
    breaks = c(1, 5000, 10000, 15000, 18959),
    labels = c("1", "5,000", "10,000", "15,000", "18,959")
  ) +
  scale_y_continuous(
    breaks = n_lane:1, labels = cond_html(TRACK_LEVELS),
    limits = c(0.45, n_lane + 0.55), expand = c(0, 0)
  ) +
  labs(x = "Genomic position (nt)", y = NULL) +
  theme_qc(6.0) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 5.2),
    legend.text = element_text(size = 4.8),
    legend.key.width = unit(2.0, "mm"),
    legend.key.height = unit(3.2, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1.0, "mm"),
    axis.text.y = ggtext::element_markdown(size = 5.2, family = "Arial", colour = "black"),
    plot.margin = margin(1.2, 0.4, 0.8, 1.2)
  )
panel_a <- wrap_tag(plot_grid(fig_gene, fig_heat, ncol = 1, rel_heights = c(0.18, 0.82), align = "v"), "a")

count_df <- match_df %>%
  filter(.data$feat %in% DENS_LEVELS) %>%
  count(.data$condition, .data$feat, name = "n") %>%
  complete(condition, feat = factor(DENS_LEVELS, levels = DENS_LEVELS), fill = list(n = 0)) %>%
  mutate(feat = factor(as.character(.data$feat), levels = DENS_LEVELS))
fig_b <- ggplot(count_df, aes(x = .data$feat, y = .data$n, fill = .data$condition)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.68, colour = NA) +
  scale_fill_manual(values = COND_COLS, labels = cond_html_inline(names(COND_COLS)), name = NULL, drop = FALSE) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_discrete(limits = DENS_LEVELS, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = NULL, y = "Number of same-locus structural elements") +
  theme_qc(6.0) +
  theme(
    axis.text = element_text(size = 5.2),
    axis.title.y = element_text(size = 5.6),
    legend.position = "top",
    legend.text = ggtext::element_markdown(size = 5.0, family = "Arial"),
    legend.key.size = unit(2.4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(0.6, 0.4, 0.3, 0.3, unit = "mm")
  )

dens_df <- count_df %>%
  mutate(per_kb = 1000 * .data$n / unname(LEN_NT[as.character(.data$feat)]))
region_wide <- dens_df %>%
  select("condition", "feat", "per_kb") %>%
  tidyr::pivot_wider(names_from = "feat", values_from = "per_kb")
fmt_p <- function(p) {
  sprintf("*P* = %s", formatC(signif(p, 2), format = "f", digits = 2))
}
wt_cds <- stats::wilcox.test(region_wide[["5' UTR"]], region_wide[["CDS"]], paired = TRUE, exact = TRUE)
wt_utr3 <- stats::wilcox.test(region_wide[["5' UTR"]], region_wide[["3' UTR"]], paired = TRUE, exact = TRUE)
wt_cds_utr3 <- stats::wilcox.test(region_wide[["CDS"]], region_wide[["3' UTR"]], paired = TRUE, exact = TRUE)
region_brackets <- data.frame(
  xmin = c(1, 1, 2),
  xmax = c(2, 3, 3),
  y = c(12.0, 13.6, 15.2),
  lab = c(fmt_p(wt_cds$p.value), fmt_p(wt_utr3$p.value), fmt_p(wt_cds_utr3$p.value))
)
cond_shift <- stats::setNames(c(-0.10, 0, 0.10), COND_LEVELS)
region_src <- dens_df %>%
  mutate(x = as.numeric(.data$feat) + unname(cond_shift[as.character(.data$condition)]))
fig_c <- ggplot(region_src, aes(x = .data$x, y = .data$per_kb, colour = .data$condition, group = .data$condition)) +
  geom_line(linewidth = 0.35) +
  geom_point(size = 1.8) +
  geom_segment(data = region_brackets, aes(x = .data$xmin, xend = .data$xmax, y = .data$y, yend = .data$y), inherit.aes = FALSE, linewidth = 0.35, colour = "black") +
  geom_segment(data = region_brackets, aes(x = .data$xmin, xend = .data$xmin, y = .data$y, yend = .data$y - 0.28), inherit.aes = FALSE, linewidth = 0.35, colour = "black") +
  geom_segment(data = region_brackets, aes(x = .data$xmax, xend = .data$xmax, y = .data$y, yend = .data$y - 0.28), inherit.aes = FALSE, linewidth = 0.35, colour = "black") +
  ggtext::geom_richtext(
    data = region_brackets,
    aes(x = (.data$xmin + .data$xmax) / 2, y = .data$y, label = .data$lab),
    inherit.aes = FALSE, vjust = -0.25, size = 2.2, family = "Arial",
    fill = NA, label.color = NA, label.padding = unit(c(0, 0, 0, 0), "pt")
  ) +
  scale_colour_manual(values = COND_COLS, labels = cond_html_inline(names(COND_COLS)), name = NULL, drop = FALSE) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
  scale_x_continuous(breaks = seq_along(DENS_LEVELS), labels = DENS_LEVELS, limits = c(0.55, length(DENS_LEVELS) + 0.45), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 17.2), expand = c(0, 0), breaks = seq(0, 12, by = 2)) +
  labs(x = NULL, y = "Same-locus structural elements per kb") +
  theme_qc(6.0) +
  theme(
    axis.text = element_text(size = 5.2),
    axis.title.y = element_text(size = 5.6),
    legend.position = "top",
    legend.text = ggtext::element_markdown(size = 5.0, family = "Arial"),
    legend.key.size = unit(2.4, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(0.2, 0.3, 0.2, 0.2, unit = "mm")
  )

# Similarity panel: Vero/Huh7 in vitro only (Vero in vivo stays on main Fig 3b).
e_levels <- COND_LEVELS[COND_LEVELS != "Vero in vivo"]
dice_raw <- read_tsv(file.path(tabs_dir, "supp_threedice_flank100.tsv"), show_col_types = FALSE) %>%
  filter(.data$nonoverlap == 1L, .data$condition %in% e_levels) %>%
  mutate(
    condition = factor(.data$condition, levels = e_levels),
    dice_ic_mean_exclusive = as.numeric(.data$dice_ic_mean_exclusive),
    dice_seq_mean_exclusive = as.numeric(.data$dice_seq_mean_exclusive)
  )
dice_tests <- bind_rows(lapply(e_levels, function(cond) {
  sub <- dice_raw %>% filter(as.character(.data$condition) == cond)
  tt <- tryCatch(
    stats::t.test(sub$dice_ic_mean_exclusive, sub$dice_seq_mean_exclusive, paired = TRUE, alternative = "greater"),
    error = function(e) list(statistic = NA_real_, parameter = NA_real_, p.value = 1)
  )
  tibble::tibble(
    condition = cond, n = nrow(sub),
    mean_icSHAPE = mean(sub$dice_ic_mean_exclusive),
    mean_Sequence = mean(sub$dice_seq_mean_exclusive),
    statistic = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value
  )
})) %>%
  mutate(p_bh = p.adjust(.data$p, method = "BH"), star = p_to_star(.data$p_bh))
readr::write_tsv(dice_tests, file.path(tabs_dir, "supp_threedice_flank100_ttest.tsv"))
sim_g <- dice_raw %>%
  tidyr::pivot_longer(c("dice_ic_mean_exclusive", "dice_seq_mean_exclusive"), names_to = "method", values_to = "score") %>%
  mutate(
    method = factor(ifelse(.data$method == "dice_seq_mean_exclusive", "Sequence", "icSHAPE"), levels = c("icSHAPE", "Sequence")),
    x = as.numeric(.data$condition) + ifelse(.data$method == "Sequence", 0.18, -0.18),
    box_group = paste(.data$condition, .data$method)
  )
e_brackets <- data.frame(
  x = seq_along(e_levels),
  xmin = seq_along(e_levels) - 0.18,
  xmax = seq_along(e_levels) + 0.18,
  lab = dice_tests$star[match(e_levels, dice_tests$condition)]
)
fig_d <- ggplot(sim_g, aes(x = .data$x, y = .data$score, group = .data$box_group, fill = .data$method)) +
  geom_boxplot(width = 0.28, outlier.shape = NA, linewidth = 0.25, colour = "black") +
  geom_point(position = position_jitter(width = 0.04, height = 0, seed = 1), size = 0.28, alpha = 0.35, colour = "#333333") +
  geom_segment(data = e_brackets, aes(x = .data$xmin, xend = .data$xmax, y = 1.06, yend = 1.06), inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = e_brackets, aes(x = .data$xmin, xend = .data$xmin, y = 1.06, yend = 1.025), inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = e_brackets, aes(x = .data$xmax, xend = .data$xmax, y = 1.06, yend = 1.025), inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = e_brackets, aes(x = .data$x, y = 1.06, label = .data$lab), inherit.aes = FALSE, vjust = -0.2, size = 3.0, fontface = "bold", family = "Arial") +
  scale_fill_manual(values = c(icSHAPE = "#F2C4B0", Sequence = "#9AA0A6"), name = NULL) +
  scale_x_continuous(breaks = seq_along(e_levels), labels = cond_html(e_levels), limits = c(0.55, length(e_levels) + 0.45), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1.24), expand = c(0, 0), breaks = c(0, 0.5, 1)) +
  labs(x = NULL, y = "Structure similarity") +
  theme_qc(6.0) +
  theme(
    axis.text.x = ggtext::element_markdown(size = 5.0, family = "Arial", lineheight = 0.82),
    axis.text.y = element_text(size = 5.2),
    axis.title.y = element_text(size = 5.6),
    legend.position = "top",
    legend.text = element_text(size = 5.0),
    legend.key.size = unit(2.4, "mm"),
    plot.margin = margin(0.2, 0.3, 0.2, 0.2, unit = "mm")
  )

# Panel b: Vero in vivo / Vero in vitro / Huh7 in vitro (drop Huh7 in vivo).
VENN_TRIPLE <- c("Vero in vivo", "Vero in vitro", "Huh7 in vitro")
triple_area <- vapply(VENN_TRIPLE, function(nm) sum(match_df$condition == nm), integer(1))
triple_shared_n <- sum(contains(VENN_TRIPLE))
triple_shared_rows <- match_df %>%
  group_by(.data$cluster) %>%
  filter(all(VENN_TRIPLE %in% as.character(.data$condition))) %>%
  ungroup() %>%
  filter(.data$condition == "Vero in vivo")
merge_nt <- function(left, right) {
  if (!length(left)) return(0L)
  ord <- order(left, right)
  left <- left[ord]
  right <- right[ord]
  cur_l <- left[[1]]
  cur_r <- right[[1]]
  total <- 0L
  if (length(left) >= 2L) {
    for (i in 2:length(left)) {
      if (left[[i]] <= cur_r + 1L) {
        cur_r <- max(cur_r, right[[i]])
      } else {
        total <- total + (cur_r - cur_l + 1L)
        cur_l <- left[[i]]
        cur_r <- right[[i]]
      }
    }
  }
  total + (cur_r - cur_l + 1L)
}
triple_shared_nt <- merge_nt(triple_shared_rows$left, triple_shared_rows$right)
triple_union_nt <- merge_nt(
  match_df$left[match_df$condition %in% VENN_TRIPLE],
  match_df$right[match_df$condition %in% VENN_TRIPLE]
)
triple_shared_pct <- sprintf("%.1f%%", 100 * triple_shared_nt / 18959)
triple_union_pct <- sprintf("%.1f%%", 100 * triple_union_nt / 18959)

# Panel b is wider than tall (~73×50 mm); keep a square viewport so circles stay round.
venn_cex <- 0.62
venn_h <- 0.78
venn_w <- venn_h * (STAT_H_MM / ((FIG_W_MM - ROW_SIDE_MM * 2 - 3 * STAT_GAP_MM) * STAT_FRAC[[1]]))
venn_w <- min(0.72, max(0.48, venn_w))
venn_x <- (1 - venn_w) / 2
venn_y <- 0.10
venn_small <- VennDiagram::draw.triple.venn(
  area1 = triple_area[[1]],
  area2 = triple_area[[2]],
  area3 = triple_area[[3]],
  n12 = sum(contains(VENN_TRIPLE[c(1, 2)])),
  n23 = sum(contains(VENN_TRIPLE[c(2, 3)])),
  n13 = sum(contains(VENN_TRIPLE[c(1, 3)])),
  n123 = triple_shared_n,
  category = rep("", 3),
  fill = unname(COND_COLS[VENN_TRIPLE]),
  alpha = rep(0.45, 3),
  lty = "blank",
  cex = venn_cex,
  fontfamily = rep("Arial", 7),
  cat.cex = 0.01,
  cat.fontfamily = rep("Arial", 3),
  cat.pos = c(0, 0, 0),
  cat.dist = c(0.02, 0.02, 0.02),
  margin = 0.03,
  ind = FALSE,
  euler.d = FALSE,
  scaled = FALSE
)
core_n <- as.character(triple_shared_n)
venn_lab <- function(cell, mode, x, y, hjust, colour) {
  anchor <- if (hjust <= 0) 0 else if (hjust >= 1) 1 else 0.5
  draw_grob(
    gridtext::richtext_grob(
      sprintf("**%s**<br>*in %s*", cell, mode),
      x = anchor, y = 0.5, hjust = hjust, vjust = 0.5, halign = anchor,
      gp = gpar(fontsize = 5.2, fontfamily = "Arial", col = colour)
    ),
    x = x, y = y, width = 0.18, height = 0.14, hjust = hjust, vjust = 0.5
  )
}
panel_e <- ggdraw() +
  theme(plot.background = element_rect(fill = "white", colour = NA)) +
  draw_grob(gTree(children = venn_small), x = venn_x, y = venn_y, width = venn_w, height = venn_h) +
  venn_lab("Vero", "vivo", venn_x - 0.01, 0.66, 1, unname(COND_COLS[["Vero in vivo"]])) +
  venn_lab("Vero", "vitro", venn_x + venn_w + 0.01, 0.66, 0, unname(COND_COLS[["Vero in vitro"]])) +
  venn_lab("Huh7", "vitro", 0.50, 0.04, 0.5, unname(COND_COLS[["Huh7 in vitro"]]))

panel_stack <- list(wrap_tag(panel_e, "b"), wrap_tag(fig_d, "c"), wrap_tag(fig_b, "d"), wrap_tag(fig_c, "e"))
stack_grobs <- lapply(panel_stack, cowplot::as_grob)
panel_a_grob <- cowplot::as_grob(panel_a)

draw_page <- function() {
  grid::grid.newpage()
  y <- FIG_H_MM - A_H_MM
  grid::pushViewport(grid::viewport(x = unit(0, "mm"), y = unit(y, "mm"), width = unit(FIG_W_MM, "mm"), height = unit(A_H_MM, "mm"), just = c("left", "bottom")))
  grid::grid.draw(panel_a_grob)
  grid::popViewport()
  y <- y - BAND_GAP_MM - STAT_H_MM
  free_mm <- FIG_W_MM - ROW_SIDE_MM * 2 - STAT_GAP_MM * (length(stack_grobs) - 1L)
  x <- ROW_SIDE_MM
  for (i in seq_along(stack_grobs)) {
    w <- free_mm * STAT_FRAC[[i]]
    grid::pushViewport(grid::viewport(x = unit(x, "mm"), y = unit(y, "mm"), width = unit(w, "mm"), height = unit(STAT_H_MM, "mm"), just = c("left", "bottom")))
    grid::grid.draw(stack_grobs[[i]])
    grid::popViewport()
    x <- x + w + STAT_GAP_MM
  }
}

stem <- file.path(figs_dir, "fig_ebov_figS3")
w <- FIG_W_MM / 25.4
h <- FIG_H_MM / 25.4
svglite::svglite(paste0(stem, ".svg"), width = w, height = h)
draw_page()
dev.off()
ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = 600, background = "white")
draw_page()
dev.off()
pdf_path <- paste0(stem, ".pdf")
grDevices::pdf(pdf_path, width = w, height = h, family = "Arial", useDingbats = FALSE, title = "fig_ebov_figS3")
draw_page()
dev.off()
tmp_pdf <- paste0(pdf_path, ".embed.tmp")
extrafont::embed_fonts(pdf_path, outfile = tmp_pdf)
ok <- file.copy(tmp_pdf, pdf_path, overwrite = TRUE)
unlink(tmp_pdf)
if (!isTRUE(ok)) stop("Failed to embed Arial")
message("triple shared clusters ", core_n, " (", triple_shared_pct, "); union ", triple_union_pct)
print(dice_tests)
message(
  "5' vs CDS P=", signif(wt_cds$p.value, 3),
  " 5' vs 3' P=", signif(wt_utr3$p.value, 3),
  " CDS vs 3' P=", signif(wt_cds_utr3$p.value, 3)
)
message("Wrote ", pdf_path)
