#!/usr/bin/env Rscript
# Supplementary figure: same-locus structural elements across four
# probing conditions. Panel e is default RNAforester (--score -r) on each
# condition's own elements versus sequence-only. Element calling is unchanged.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(grid)
  library(extrafont)
  library(tidyr)
  library(ggsignif)
  library(VennDiagram)
})
Sys.setenv(R_GSCMD = "/usr/bin/gs")
extrafont::loadfonts(device = "pdf", quiet = TRUE)
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagram")
options(warn = 1)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 0) {
  stop("Cannot resolve script path from --file")
}
cell_root <- .ebov_cell_root()
figs_dir <- file.path(cell_root, "figs")
tabs_dir <- file.path(cell_root, "tables")

COND_LEVELS <- c("Vero in vivo", "Huh7 in vivo", "Vero in vitro", "Huh7 in vitro")
COND_COLS <- c(
  "Vero in vivo" = "#2F6DB3",
  "Huh7 in vivo" = "#6B4C9A",
  "Vero in vitro" = "#E09F3E",
  "Huh7 in vitro" = "#3C8D78"
)
SOURCE_LEVELS <- c(COND_LEVELS, "Sequence-only")
SOURCE_COLS <- c(COND_COLS, "Sequence-only" = "#9AA0A6")
COL_SHARED <- "#2E7D32"
COL_PLUS <- "#2F6DB3"
COL_MINUS <- "#C23B32"
COL_INK <- "#1A1A1A"
FEAT_LEVELS <- c("5' UTR", "CDS", "3' UTR", "leader", "trailer", "intergenic")
FEAT_COLS <- c(
  "5' UTR" = "#2E7D32", "CDS" = "#B0B0B0", "3' UTR" = "#6B9AC4",
  leader = "#92B6CE", trailer = "#1793D3", intergenic = "#7CB87A"
)
# 5' UTR overwrites overlapping 3' UTR. Intergenic is the three true gaps (154 nt).
LEN_ALL <- c(
  "5' UTR" = 1500, "CDS" = 14516, "3' UTR" = 2057,
  leader = 55, trailer = 677, intergenic = 154
)
LEN_NT <- LEN_ALL[c("5' UTR", "CDS", "3' UTR")]
DENS_LEVELS <- names(LEN_NT)
LOCUS_LEVELS <- c("L TSS", "VP30 CDS", "Covariation 6")
# Quad-Venn ellipse order: left, right, upper-left, upper-right.
VENN_ORDER <- c("Vero in vivo", "Huh7 in vivo", "Vero in vitro", "Huh7 in vitro")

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
    draw_label(
      tag, x = 0.004, y = 0.995, hjust = 0, vjust = 1,
      size = 8, fontface = "bold", fontfamily = "Arial"
    )
}

star_of <- function(p) {
  ifelse(is.na(p), "NA",
    ifelse(p < 0.001, "***",
      ifelse(p < 0.01, "**",
        ifelse(p < 0.05, "*", "ns"))))
}

write_table <- function(df, name) {
  path <- file.path(tabs_dir, name)
  readr::write_tsv(df, path)
  message("wrote ", path, " n=", nrow(df))
  invisible(path)
}

match_df <- read_tsv(file.path(tabs_dir, "fig_ebov_sx_four_match.tsv"), show_col_types = FALSE) %>%
  mutate(
    condition = factor(.data$condition, levels = COND_LEVELS),
    feat = factor(.data$feat, levels = FEAT_LEVELS),
    mid = as.numeric(.data$mid),
    sim = as.numeric(.data$sim),
    span = as.integer(.data$span),
    left = as.integer(.data$left),
    right = as.integer(.data$right),
    cluster = as.integer(.data$cluster),
    n_cond = as.integer(.data$n_cond),
    span_nt = .data$right - .data$left + 1L
  )
if (anyNA(match_df$feat)) {
  stop("Unassigned feature in the four-condition match table")
}
if (!all(match_df$span == match_df$span_nt)) {
  stop("span column does not equal right - left + 1")
}

presence <- match_df %>%
  distinct(.data$cluster, .data$condition) %>%
  mutate(flag = 1L) %>%
  tidyr::pivot_wider(
    id_cols = "cluster", names_from = "condition", values_from = "flag", values_fill = 0
  )
if (!all(COND_LEVELS %in% names(presence))) {
  stop("Missing condition column in the overlap table")
}

cluster_sets <- match_df %>%
  group_by(.data$cluster) %>%
  summarise(conds = list(as.character(.data$condition)), .groups = "drop")
contains <- function(names) {
  vapply(cluster_sets$conds, function(x) all(names %in% x), logical(1))
}

# ---- tables: overlap, jaccard, coordinates, shift --------------------------
set_n <- vapply(COND_LEVELS, function(nm) sum(match_df$condition == nm), integer(1))
overlap_df <- presence %>%
  group_by(across(all_of(COND_LEVELS))) %>%
  summarise(n_elements = dplyr::n(), .groups = "drop") %>%
  mutate(
    n_conditions = .data[["Vero in vivo"]] + .data[["Huh7 in vivo"]] +
      .data[["Vero in vitro"]] + .data[["Huh7 in vitro"]],
    class = dplyr::case_when(
      .data$n_conditions == 4L ~ "four_shared",
      .data[["Vero in vivo"]] == 1L & .data[["Huh7 in vivo"]] == 1L &
        .data[["Vero in vitro"]] == 0L & .data[["Huh7 in vitro"]] == 0L ~ "in_vivo_shared",
      .data[["Vero in vivo"]] == 0L & .data[["Huh7 in vivo"]] == 0L &
        .data[["Vero in vitro"]] == 1L & .data[["Huh7 in vitro"]] == 1L ~ "in_vitro_shared",
      .data$n_conditions == 1L ~ "private",
      TRUE ~ "other"
    ),
    combination = apply(
      cbind(
        ifelse(.data[["Vero in vivo"]] == 1L, "Vero in vivo", NA_character_),
        ifelse(.data[["Huh7 in vivo"]] == 1L, "Huh7 in vivo", NA_character_),
        ifelse(.data[["Vero in vitro"]] == 1L, "Vero in vitro", NA_character_),
        ifelse(.data[["Huh7 in vitro"]] == 1L, "Huh7 in vitro", NA_character_)
      ),
      1,
      function(x) paste(na.omit(x), collapse = " + ")
    )
  ) %>%
  arrange(dplyr::desc(.data$n_elements)) %>%
  select(
    "combination", "class", "n_conditions", "n_elements",
    all_of(COND_LEVELS)
  )
set_size_df <- tibble::tibble(
  combination = COND_LEVELS,
  class = "set_size",
  n_conditions = NA_integer_,
  n_elements = unname(set_n),
  `Vero in vivo` = as.integer(COND_LEVELS == "Vero in vivo"),
  `Huh7 in vivo` = as.integer(COND_LEVELS == "Huh7 in vivo"),
  `Vero in vitro` = as.integer(COND_LEVELS == "Vero in vitro"),
  `Huh7 in vitro` = as.integer(COND_LEVELS == "Huh7 in vitro")
)
write_table(bind_rows(set_size_df, overlap_df), "supp_same_locus_overlap_counts.tsv")

jacc <- tidyr::crossing(condition_a = COND_LEVELS, condition_b = COND_LEVELS) %>%
  rowwise() %>%
  mutate(
    n_a = unname(set_n[.data$condition_a]),
    n_b = unname(set_n[.data$condition_b]),
    n_shared = sum(contains(unique(c(.data$condition_a, .data$condition_b)))),
    jaccard = .data$n_shared / (.data$n_a + .data$n_b - .data$n_shared)
  ) %>%
  ungroup()
write_table(
  jacc %>% mutate(jaccard = round(.data$jaccard, 6)),
  "supp_pairwise_jaccard.tsv"
)

write_table(
  match_df %>%
    transmute(
      condition = as.character(.data$condition),
      cluster = .data$cluster,
      module = .data$module,
      left = .data$left,
      right = .data$right,
      mid = .data$mid,
      span_nt = .data$span_nt,
      similarity = .data$sim,
      region = as.character(.data$feat),
      n_conditions = .data$n_cond
    ) %>%
    arrange(.data$condition, .data$left),
  "supp_element_coordinates.tsv"
)

ref_mid <- match_df %>%
  filter(.data$condition == "Vero in vivo") %>%
  select(cluster, mid_vero_in_vivo = "mid")
write_table(
  match_df %>%
    inner_join(ref_mid, by = "cluster") %>%
    filter(.data$condition != "Vero in vivo") %>%
    transmute(
      cluster = .data$cluster,
      condition = as.character(.data$condition),
      mid = .data$mid,
      mid_vero_in_vivo = .data$mid_vero_in_vivo,
      midpoint_shift_nt = .data$mid - .data$mid_vero_in_vivo,
      abs_midpoint_shift_nt = abs(.data$mid - .data$mid_vero_in_vivo)
    ) %>%
    arrange(.data$condition, .data$cluster),
  "supp_midpoint_shift.tsv"
)

# ---- a. four-set Venn ------------------------------------------------------
venn_area <- vapply(VENN_ORDER, function(nm) sum(match_df$condition == nm), integer(1))
venn_n <- function(idx) sum(contains(VENN_ORDER[idx]))
venn_grob <- VennDiagram::draw.quad.venn(
  area1 = venn_area[[1]],
  area2 = venn_area[[2]],
  area3 = venn_area[[3]],
  area4 = venn_area[[4]],
  n12 = venn_n(c(1, 2)),
  n13 = venn_n(c(1, 3)),
  n14 = venn_n(c(1, 4)),
  n23 = venn_n(c(2, 3)),
  n24 = venn_n(c(2, 4)),
  n34 = venn_n(c(3, 4)),
  n123 = venn_n(c(1, 2, 3)),
  n124 = venn_n(c(1, 2, 4)),
  n134 = venn_n(c(1, 3, 4)),
  n234 = venn_n(c(2, 3, 4)),
  n1234 = venn_n(c(1, 2, 3, 4)),
  category = VENN_ORDER,
  fill = unname(COND_COLS[VENN_ORDER]),
  alpha = rep(0.45, 4),
  lty = "blank",
  cex = 0.62,
  fontfamily = rep("Arial", 15),
  cat.cex = 0.62,
  cat.fontfamily = rep("Arial", 4),
  cat.fontface = "bold",
  cat.col = unname(COND_COLS[VENN_ORDER]),
  cat.dist = c(0.08, 0.08, 0.06, 0.06),
  cat.pos = c(-20, 20, 0, 0),
  margin = 0.06,
  ind = FALSE
)
fig_a <- wrap_tag(
  ggdraw() +
    theme(plot.background = element_rect(fill = "white", colour = NA)) +
    draw_grob(gTree(children = venn_grob), x = 0.02, y = 0.00, width = 0.96, height = 0.96),
  "a"
)

# ---- b. Jaccard heatmap ----------------------------------------------------
jacc_plot <- jacc %>%
  mutate(
    condition_a = factor(.data$condition_a, levels = rev(COND_LEVELS)),
    condition_b = factor(.data$condition_b, levels = COND_LEVELS),
    lab = sprintf("%.2f", .data$jaccard)
  )
fig_b_core <- ggplot(jacc_plot, aes(x = .data$condition_b, y = .data$condition_a, fill = .data$jaccard)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = .data$lab), size = 2.3, family = "Arial") +
  scale_fill_gradient(low = "#F7F7F7", high = "#1B4F72", limits = c(0, 1), name = "Jaccard") +
  scale_x_discrete(labels = function(x) sub(" ", "\n", x)) +
  scale_y_discrete(labels = function(x) sub(" ", "\n", x)) +
  labs(x = NULL, y = NULL) +
  theme_qc(6.0) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(size = 5.2),
    legend.position = "right",
    legend.title = element_text(size = 5.4),
    legend.text = element_text(size = 5.0),
    legend.key.width = unit(2.2, "mm"),
    legend.key.height = unit(8, "mm")
  )
fig_b <- wrap_tag(fig_b_core, "b")

# ---- c. genome tracks ------------------------------------------------------
track_y <- setNames(4:1, COND_LEVELS)
heat_df <- match_df %>% mutate(y = unname(track_y[as.character(.data$condition)]))
lane_df <- tibble::tibble(condition = COND_LEVELS, y = unname(track_y[COND_LEVELS]))
gene_bar <- tibble::tibble(
  name = c("leader", "NP", "VP35", "VP40", "GP", "VP30", "IG", "VP24", "L", "trailer"),
  x0 = c(1, 56, 3032, 4390, 5900, 8288, 9741, 9885, 11501, 18283),
  x1 = c(55, 3031, 4389, 5899, 8287, 9740, 9884, 11500, 18282, 18959),
  fill = c("#92B6CE", "#B7857C", "#6FA37F", "#DAD196", "#7B74A8", "#6B8EC4", "#E4E4E4", "#5A7DB7", "#34478C", "#1793D3")
) %>%
  mutate(
    mid = (.data$x0 + .data$x1) / 2,
    lab = ifelse(.data$x1 - .data$x0 >= 800, .data$name, "")
  )
fig_c_gene <- ggplot(gene_bar) +
  geom_rect(
    aes(xmin = .data$x0, xmax = .data$x1, ymin = 0, ymax = 1, fill = .data$name),
    colour = "white", linewidth = 0.15
  ) +
  geom_text(
    aes(x = .data$mid, y = 0.5, label = .data$lab),
    size = 1.7, family = "Arial", colour = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = setNames(gene_bar$fill, gene_bar$name), guide = "none") +
  scale_x_continuous(limits = c(1, 18959), expand = c(0, 0)) +
  scale_y_continuous(breaks = 0.5, labels = "Huh7 in vitro", expand = c(0, 0)) +
  theme_void(base_family = "Arial") +
  theme(
    axis.text.y = element_text(colour = "white", size = 5.4, family = "Arial"),
    plot.margin = margin(0, 18.2, 0, 1.2)
  )
fig_c_heat <- ggplot() +
  geom_rect(
    data = lane_df,
    aes(xmin = 1, xmax = 18959, ymin = .data$y - 0.46, ymax = .data$y + 0.46),
    fill = "#F3F3F3", colour = NA
  ) +
  geom_rect(
    data = heat_df,
    aes(
      xmin = .data$left, xmax = .data$right,
      ymin = .data$y - 0.38, ymax = .data$y + 0.38, fill = .data$sim
    ),
    colour = NA
  ) +
  scale_fill_gradient(
    low = "#F8E0DE", high = "#C23B32", limits = c(0.65, 1),
    oob = scales::squish, name = "Similarity", breaks = c(0.65, 0.8, 1)
  ) +
  scale_x_continuous(
    limits = c(1, 18959), expand = c(0, 0),
    breaks = c(1, 5000, 10000, 15000, 18959),
    labels = c("1", "5,000", "10,000", "15,000", "18,959")
  ) +
  scale_y_continuous(breaks = 4:1, labels = COND_LEVELS, limits = c(0.45, 4.55), expand = c(0, 0)) +
  labs(x = "Genomic position (nt)", y = NULL) +
  theme_qc(6.0) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 5.4),
    legend.text = element_text(size = 5.0),
    legend.key.width = unit(2.2, "mm"),
    legend.key.height = unit(6.0, "mm"),
    legend.box.spacing = unit(3.2, "mm"),
    axis.text.y = element_text(size = 5.2),
    plot.margin = margin(1.2, 1.0, 0.8, 1.2)
  )
fig_c <- wrap_tag(
  plot_grid(fig_c_gene, fig_c_heat, ncol = 1, rel_heights = c(0.16, 0.84), align = "v"),
  "c"
)

# ---- d. counts and density -------------------------------------------------
count_df <- match_df %>%
  count(.data$condition, .data$feat, name = "n") %>%
  complete(condition, feat = FEAT_LEVELS, fill = list(n = 0)) %>%
  mutate(feat = factor(.data$feat, levels = FEAT_LEVELS))
region_tbl <- count_df %>%
  mutate(
    condition = as.character(.data$condition),
    region = as.character(.data$feat),
    region_length_nt = unname(LEN_ALL[.data$region]),
    elements_per_kb = 1000 * .data$n / .data$region_length_nt
  ) %>%
  transmute(
    condition = .data$condition,
    region = .data$region,
    n_elements = .data$n,
    region_length_nt = .data$region_length_nt,
    elements_per_kb = round(.data$elements_per_kb, 4),
    shown_in_density_panel = .data$region %in% DENS_LEVELS
  )
write_table(region_tbl, "supp_region_counts_density.tsv")

dens_df <- region_tbl %>%
  filter(.data$shown_in_density_panel) %>%
  mutate(
    condition = factor(.data$condition, levels = COND_LEVELS),
    feat = factor(.data$region, levels = DENS_LEVELS),
    per_kb = .data$elements_per_kb,
    n = .data$n_elements
  )
count_lab <- count_df %>% filter(.data$n > 0)
fig_d_n <- ggplot(count_df, aes(x = .data$feat, y = .data$n, fill = .data$condition, group = .data$condition)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  geom_text(
    data = count_lab,
    aes(label = .data$n),
    position = position_dodge(width = 0.78),
    vjust = -0.25, size = 1.25, family = "Arial", colour = COL_INK
  ) +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  scale_x_discrete(limits = FEAT_LEVELS, drop = FALSE) +
  labs(x = NULL, y = "Elements", title = "Count") +
  theme_qc(5.8) +
  theme(
    axis.text.x = element_text(size = 4.8, angle = 30, hjust = 1),
    plot.title = element_text(size = 6.2, face = "bold", family = "Arial")
  )
fig_d_kb <- ggplot(dens_df, aes(x = .data$feat, y = .data$per_kb, fill = .data$condition, group = .data$condition)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  geom_text(
    aes(label = sprintf("%.1f", .data$per_kb)),
    position = position_dodge(width = 0.78),
    vjust = -0.25, size = 1.35, family = "Arial", colour = COL_INK
  ) +
  scale_fill_manual(values = COND_COLS, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  scale_x_discrete(limits = DENS_LEVELS, drop = FALSE) +
  labs(x = NULL, y = "Elements per kb", title = "Length-normalized") +
  theme_qc(5.8) +
  theme(
    axis.text.x = element_text(size = 5.2),
    plot.title = element_text(size = 6.2, face = "bold", family = "Arial"),
    legend.position = "top",
    legend.text = element_text(size = 5.2),
    legend.key.size = unit(2.8, "mm")
  )
fig_d <- wrap_tag(plot_grid(fig_d_n, fig_d_kb, nrow = 1, rel_widths = c(1.25, 1)), "d")

# ---- e. each condition versus its own sequence-only control ---------------
# Default RNAforester (--score -r), sequence terms on. Loci are the elements
# called in that condition, not the 142 Vero in-vivo reference windows.
sim_path <- file.path(tabs_dir, "supp_similarity_condition_vs_sequence_only.tsv")
if (!file.exists(sim_path)) {
  stop("Missing similarity table: ", sim_path)
}
sim_raw <- read_tsv(sim_path, show_col_types = FALSE)
sim_df <- sim_raw %>%
  mutate(
    condition = factor(.data$condition, levels = COND_LEVELS),
    element_id = as.integer(.data$element_id),
    score = as.numeric(.data$score),
    source = factor(.data$source, levels = c("Experiment", "Sequence-only")),
    fill_col = ifelse(
      .data$source == "Sequence-only",
      "#9AA0A6",
      unname(COND_COLS[as.character(.data$condition)])
    )
  )
if (anyNA(sim_df$score) || anyNA(sim_df$condition) || anyNA(sim_df$source)) {
  stop("Missing relative-similarity scores")
}
# y = 1 - 2 * erf((1 - score) * sqrt(pi) / 4)
# Maps (-Inf, 1] onto (-1, 1].
sim_df <- sim_df %>%
  mutate(score_y = 3 - 4 * stats::pnorm((1 - .data$score) * sqrt(2 * pi) / 4))
got_n <- sim_df %>%
  filter(.data$source == "Experiment") %>%
  count(.data$condition)
if (nrow(got_n) < 1L) {
  stop("No Experiment scores in the similarity table")
}

sim_stats <- bind_rows(lapply(COND_LEVELS, function(src) {
  sub <- sim_df %>% filter(.data$condition == src)
  wide <- sub %>%
    select("element_id", "source", "score") %>%
    pivot_wider(names_from = "source", values_from = "score")
  wt <- stats::wilcox.test(wide$Experiment, wide[["Sequence-only"]], paired = TRUE, exact = FALSE)
  tibble::tibble(
    locus_set = src,
    test = "wilcoxon_signed_rank_vs_sequence_only",
    contrast = paste(src, "vs Sequence-only"),
    group_a = src,
    n = nrow(wide),
    statistic = unname(wt$statistic),
    p_raw = wt$p.value,
    median_a = stats::median(wide$Experiment),
    median_sequence_only = stats::median(wide[["Sequence-only"]]),
    n_a_greater = sum(wide$Experiment > wide[["Sequence-only"]]),
    n_tie = sum(wide$Experiment == wide[["Sequence-only"]])
  )
})) %>%
  mutate(p_bh = p.adjust(.data$p_raw, method = "BH"))

dodge_w <- 0.72
bracket_df <- tibble::tibble(
  x = seq_along(COND_LEVELS),
  xmin = seq_along(COND_LEVELS) - dodge_w / 4,
  xmax = seq_along(COND_LEVELS) + dodge_w / 4,
  lab = star_of(sim_stats$p_bh[match(COND_LEVELS, sim_stats$group_a)])
)
y_top <- max(sim_df$score_y)
y_line <- y_top + 0.12
y_hi <- y_line + 0.22
y_lo <- -1.08
tick <- 0.05
sim_plot <- sim_df %>%
  mutate(
    x = as.numeric(.data$condition) + ifelse(.data$source == "Sequence-only", 0.18, -0.18),
    box_group = interaction(.data$condition, .data$source, drop = TRUE)
  )

fig_e_core <- ggplot(sim_plot, aes(x = .data$x, y = .data$score_y, group = .data$box_group)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "#666666") +
  geom_boxplot(
    data = dplyr::filter(sim_plot, .data$source == "Experiment"),
    aes(fill = .data$condition),
    width = 0.28, outlier.shape = NA, linewidth = 0.25, colour = "black"
  ) +
  geom_boxplot(
    data = dplyr::filter(sim_plot, .data$source == "Sequence-only"),
    width = 0.28, outlier.shape = NA, linewidth = 0.25, colour = "black", fill = "#9AA0A6"
  ) +
  geom_point(
    position = position_jitter(width = 0.045, height = 0),
    size = 0.22, alpha = 0.28, colour = "#333333"
  ) +
  geom_segment(
    data = bracket_df,
    aes(x = .data$xmin, xend = .data$xmax, y = y_line, yend = y_line),
    inherit.aes = FALSE, linewidth = 0.25, colour = "black"
  ) +
  geom_segment(
    data = bracket_df,
    aes(x = .data$xmin, xend = .data$xmin, y = y_line, yend = y_line - tick),
    inherit.aes = FALSE, linewidth = 0.25, colour = "black"
  ) +
  geom_segment(
    data = bracket_df,
    aes(x = .data$xmax, xend = .data$xmax, y = y_line, yend = y_line - tick),
    inherit.aes = FALSE, linewidth = 0.25, colour = "black"
  ) +
  geom_text(
    data = bracket_df,
    aes(x = .data$x, y = y_line, label = .data$lab),
    inherit.aes = FALSE, vjust = -0.25, size = 2.0, family = "Arial", colour = "black"
  ) +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  scale_x_continuous(
    breaks = seq_along(COND_LEVELS),
    labels = sub(" ", "\n", COND_LEVELS),
    limits = c(0.55, length(COND_LEVELS) + 0.45),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(y_lo, y_hi), expand = c(0, 0),
    breaks = c(-1, 0, 1)
  ) +
  labs(x = NULL, y = "Transformed similarity", caption = "Grey, sequence-only.") +
  theme_qc(5.0) +
  theme(
    axis.text.x = element_text(size = 4.2),
    axis.title.y = element_text(size = 5.0),
    plot.caption = element_text(size = 4.6, hjust = 0, family = "Arial", colour = COL_INK, margin = margin(0, 0, 0, 0))
  )
fig_e <- wrap_tag(fig_e_core, "e")

# ---- f. genomic span -------------------------------------------------------
span_df <- match_df %>% mutate(condition = factor(.data$condition, levels = COND_LEVELS))
kw <- stats::kruskal.test(span_nt ~ condition, data = span_df)
pair_idx <- utils::combn(COND_LEVELS, 2)
span_pairs <- lapply(seq_len(ncol(pair_idx)), function(i) {
  a <- pair_idx[1, i]
  b <- pair_idx[2, i]
  wt <- stats::wilcox.test(
    span_df$span_nt[span_df$condition == a],
    span_df$span_nt[span_df$condition == b],
    exact = FALSE
  )
  tibble::tibble(
    test = "wilcoxon_rank_sum",
    contrast = paste(a, "vs", b),
    group_a = a,
    group_b = b,
    n_a = sum(span_df$condition == a),
    n_b = sum(span_df$condition == b),
    statistic = unname(wt$statistic),
    p_raw = wt$p.value,
    median_a = stats::median(span_df$span_nt[span_df$condition == a]),
    median_b = stats::median(span_df$span_nt[span_df$condition == b])
  )
})
span_stats <- bind_rows(span_pairs) %>%
  mutate(p_bh = p.adjust(.data$p_raw, method = "BH"))
span_overall <- tibble::tibble(
  test = "kruskal_wallis",
  contrast = "four conditions",
  group_a = NA_character_,
  group_b = NA_character_,
  n_a = nrow(span_df),
  n_b = NA_integer_,
  statistic = unname(kw$statistic),
  p_raw = kw$p.value,
  median_a = NA_real_,
  median_b = NA_real_,
  p_bh = NA_real_
)
focus_contrasts <- c(
  "Vero in vivo vs Vero in vitro",
  "Huh7 in vivo vs Huh7 in vitro"
)
focus <- span_stats %>% filter(.data$contrast %in% focus_contrasts)
span_y <- max(span_df$span_nt) + c(8, 18)
span_hi <- max(span_y) + 8

write_table(
  span_df %>%
    transmute(
      condition = as.character(.data$condition),
      cluster = .data$cluster,
      left = .data$left,
      right = .data$right,
      mid = .data$mid,
      span_nt = .data$span_nt,
      span_definition = "element genomic span (right - left + 1)",
      region = as.character(.data$feat),
      n_conditions = .data$n_cond
    ) %>%
    arrange(.data$condition, .data$left),
  "supp_element_length_distribution.tsv"
)

fig_f_core <- ggplot(span_df, aes(x = .data$condition, y = .data$span_nt, fill = .data$condition)) +
  geom_violin(width = 0.78, colour = NA, alpha = 0.9, linewidth = 0) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.25, colour = "black") +
  geom_signif(
    comparisons = lapply(focus_contrasts, function(x) strsplit(x, " vs ")[[1]]),
    annotations = star_of(focus$p_bh[match(focus_contrasts, focus$contrast)]),
    y_position = span_y,
    tip_length = 0.004,
    textsize = 2.2,
    vjust = -0.1,
    colour = "black"
  ) +
  scale_fill_manual(values = COND_COLS, guide = "none") +
  scale_x_discrete(labels = function(x) sub(" ", "\n", x)) +
  scale_y_continuous(limits = c(0, span_hi), expand = c(0, 0)) +
  labs(
    x = NULL, y = "Element genomic span (nt)",
    caption = sprintf("Kruskal-Wallis P = %.2f", kw$p.value)
  ) +
  theme_qc(5.6) +
  theme(
    axis.text.x = element_text(size = 4.8),
    plot.caption = element_text(size = 5.0, hjust = 0, family = "Arial", colour = COL_INK, margin = margin(1, 0, 0, 0))
  )
fig_f <- wrap_tag(fig_f_core, "f")

# ---- g. private composition ------------------------------------------------
only_df <- match_df %>%
  filter(.data$n_cond == 1L) %>%
  count(.data$condition, .data$feat, name = "n") %>%
  complete(condition, feat = FEAT_LEVELS, fill = list(n = 0)) %>%
  group_by(.data$condition) %>%
  mutate(fraction = .data$n / sum(.data$n)) %>%
  ungroup()
write_table(
  only_df %>%
    transmute(
      condition = as.character(.data$condition),
      region = as.character(.data$feat),
      n_private = .data$n,
      fraction_of_private = round(.data$fraction, 4)
    ),
  "supp_private_element_region_composition.tsv"
)
only_plot <- only_df %>% filter(.data$n > 0)
fig_g_core <- ggplot(only_plot, aes(x = .data$condition, y = .data$n, fill = .data$feat)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.15) +
  geom_text(
    aes(label = ifelse(.data$n >= 3, .data$n, "")),
    position = position_stack(vjust = 0.5),
    size = 1.7, family = "Arial", colour = COL_INK
  ) +
  scale_fill_manual(values = FEAT_COLS, breaks = FEAT_LEVELS, name = NULL, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  scale_x_discrete(labels = function(x) sub(" ", "\n", x)) +
  labs(x = NULL, y = "Private elements") +
  theme_qc(5.6) +
  theme(
    legend.position = "right",
    legend.text = element_text(size = 5.0),
    legend.key.size = unit(2.6, "mm"),
    axis.text.x = element_text(size = 4.8)
  )
fig_g <- wrap_tag(fig_g_core, "g")

# ---- h. representative loci ------------------------------------------------
arc_df <- read_tsv(file.path(tabs_dir, "fig_supp_representative_loci_arcs.tsv"), show_col_types = FALSE) %>%
  mutate(
    x = as.numeric(.data$x),
    y = as.numeric(.data$y),
    lo = as.integer(.data$lo),
    hi = as.integer(.data$hi),
    locus = factor(.data$locus, levels = LOCUS_LEVELS),
    condition = factor(.data$condition, levels = COND_LEVELS),
    status = factor(.data$status, levels = c("conserved_local", "weak_local", "local_unmatched")),
    arc_group = paste(.data$strand, .data$helix_id, sep = ":")
  )
status_cols <- c(conserved_local = COL_SHARED, weak_local = "#9AA0A6", local_unmatched = "#7A9CC6")
arc_panel <- function(dat, locus_name, cond, show_x, show_y, show_strand) {
  d <- dplyr::filter(dat, .data$locus == locus_name, .data$condition == cond)
  lo <- d$lo[[1]]
  hi <- d$hi[[1]]
  peak <- max(abs(d$y), na.rm = TRUE)
  half <- peak + 8
  labs <- tibble::tibble(
    x = lo + 0.02 * (hi - lo),
    y = c(peak + 4.2, -(peak + 4.2)),
    lab = c("positive-sense", "negative-sense")
  )
  ggplot(d, aes(x = .data$x, y = .data$y, group = .data$arc_group, colour = .data$status)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "black") +
    geom_path(linewidth = 0.30, lineend = "round") +
    geom_text(
      data = if (show_strand) labs %>% dplyr::filter(.data$lab == "positive-sense") else labs[0, ],
      aes(x = .data$x, y = .data$y, label = .data$lab),
      inherit.aes = FALSE, hjust = 0, size = 1.35, family = "Arial", colour = COL_PLUS
    ) +
    geom_text(
      data = if (show_strand) labs %>% dplyr::filter(.data$lab == "negative-sense") else labs[0, ],
      aes(x = .data$x, y = .data$y, label = .data$lab),
      inherit.aes = FALSE, hjust = 0, size = 1.35, family = "Arial", colour = COL_MINUS
    ) +
    scale_colour_manual(
      values = status_cols,
      labels = c("conserved", "weak", "unmatched"),
      name = NULL, drop = FALSE
    ) +
    scale_x_continuous(limits = c(lo, hi), expand = expansion(mult = 0.02)) +
    scale_y_continuous(limits = c(-half, half), expand = c(0, 0)) +
    labs(
      x = if (show_x && locus_name == "VP30 CDS") "Genomic position (nt)" else if (show_x) " " else NULL,
      y = if (show_y) cond else NULL,
      title = if (cond == COND_LEVELS[[1]]) locus_name else NULL
    ) +
    theme_qc(5.2) +
    theme(
      legend.position = "none",
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.text.x = element_text(size = 4.3),
      axis.title.y = element_text(size = 4.8, colour = "black"),
      plot.title = element_text(size = 6.0, face = "bold", family = "Arial", hjust = 0.5),
      plot.margin = margin(0.8, 6.5, 0.5, 3.8, unit = "mm")
    )
}
panels_h <- lapply(seq_along(COND_LEVELS), function(r) {
  lapply(seq_along(LOCUS_LEVELS), function(i) {
    arc_panel(
      arc_df, LOCUS_LEVELS[[i]], COND_LEVELS[[r]],
      show_x = r == length(COND_LEVELS),
      show_y = i == 1L,
      show_strand = i == 1L
    )
  })
})
legend_src <- arc_panel(arc_df, LOCUS_LEVELS[[1]], COND_LEVELS[[1]], FALSE, FALSE, FALSE) +
  theme(legend.position = "top", legend.text = element_text(size = 5.2), legend.key.width = unit(5, "mm"))
fig_h_core <- plot_grid(
  get_legend(legend_src),
  plot_grid(plotlist = panels_h[[1]], nrow = 1),
  plot_grid(plotlist = panels_h[[2]], nrow = 1),
  plot_grid(plotlist = panels_h[[3]], nrow = 1),
  plot_grid(plotlist = panels_h[[4]], nrow = 1),
  ncol = 1,
  rel_heights = c(0.10, 1, 1, 1, 1)
)
fig_h <- wrap_tag(fig_h_core, "h")

meta_note <- c(
  "L TSS" = "Shared TSS-proximal element present in all four conditions.",
  "VP30 CDS" = "Shared CDS block of all-four elements.",
  "Covariation 6" = "Outer element overlapping a covariation cluster, with nested all-four elements in the same window."
)
meta_pattern <- c(
  "L TSS" = "shared TSS-proximal element",
  "VP30 CDS" = "shared long CDS block",
  "Covariation 6" = "covariation-overlapping element"
)
meta_role <- function(locus, cluster) {
  if (locus == "Covariation 6" && cluster == 236L) {
    return("covariation_overlap")
  }
  if (locus == "Covariation 6") {
    return("nested_in_display_window")
  }
  if (locus == "VP30 CDS") {
    return("cds_block_member")
  }
  "representative"
}
rep_elements <- bind_rows(
  match_df %>% filter(.data$cluster == 188L) %>% mutate(locus = "L TSS"),
  match_df %>% filter(.data$cluster %in% c(153L, 156L, 157L, 158L, 159L)) %>% mutate(locus = "VP30 CDS"),
  match_df %>% filter(.data$cluster %in% c(235L, 236L, 237L)) %>% mutate(locus = "Covariation 6")
)
write_table(
  rep_elements %>%
    group_by(.data$locus) %>%
    mutate(
      display_start = min(.data$left),
      display_end = max(.data$right)
    ) %>%
    ungroup() %>%
    transmute(
      locus = .data$locus,
      pattern = unname(meta_pattern[.data$locus]),
      role = mapply(meta_role, .data$locus, .data$cluster),
      condition = as.character(.data$condition),
      cluster = .data$cluster,
      left = .data$left,
      right = .data$right,
      mid = .data$mid,
      span_nt = .data$span_nt,
      similarity = .data$sim,
      region = as.character(.data$feat),
      note = unname(meta_note[.data$locus])
    ) %>%
    arrange(.data$locus, .data$cluster, .data$condition),
  "supp_representative_loci_metadata.tsv"
)

# ---- statistics ------------------------------------------------------------
sim_out <- sim_stats %>%
  transmute(
    analysis = "relative_similarity",
    locus_set = .data$locus_set,
    test = .data$test,
    contrast = .data$contrast,
    n = .data$n,
    statistic = .data$statistic,
    p_raw = .data$p_raw,
    p_bh = .data$p_bh,
    median_a = .data$median_a,
    median_b = .data$median_sequence_only,
    n_a_greater = .data$n_a_greater,
    note = "Tests use the raw default RNAforester relative score (--score -r). Panel e plots y = 1 - 2*erf((1 - score)*sqrt(pi)/4), which maps (-Inf, 1] onto (-1, 1]. Each test uses that condition's own elements, paired with sequence-only on the same midpoint +/- 100 nt window. BH is across the four tests. Windows within a condition can overlap."
  )
span_out <- bind_rows(span_overall, span_stats) %>%
  transmute(
    analysis = "element_genomic_span",
    locus_set = "called_elements",
    test = .data$test,
    contrast = .data$contrast,
    n = .data$n_a,
    statistic = .data$statistic,
    p_raw = .data$p_raw,
    p_bh = .data$p_bh,
    median_a = .data$median_a,
    median_b = .data$median_b,
    n_a_greater = NA_integer_,
    note = "BH correction is across the six pairwise Wilcoxon rank-sum tests. Span is right - left + 1 of the merged element."
  )
write_table(bind_rows(sim_out, span_out), "supp_statistics.tsv")

fig_out <- plot_grid(
  plot_grid(fig_a, fig_b, nrow = 1, rel_widths = c(1.05, 1)),
  fig_c,
  fig_d,
  plot_grid(fig_e, fig_f, fig_g, nrow = 1, rel_widths = c(1.28, 0.92, 1.00)),
  fig_h,
  ncol = 1,
  rel_heights = c(58, 42, 48, 52, 100)
)

save_pub <- function(plot, filename, width_mm, height_mm, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  stem <- file.path(figs_dir, filename)
  ragg::agg_png(paste0(stem, ".png"), width = w, height = h, units = "in", res = dpi, background = "white")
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
    stop("Failed to embed fonts: ", pdf_path)
  }
}
save_pub(fig_out, "fig_supp_strand_correspondence_across_conditions", width_mm = 183, height_mm = 300)

message("set sizes ", paste(set_n, collapse = ","))
message("four shared ", overlap_df$n_elements[overlap_df$class == "four_shared"])
message("jaccard")
print(jacc %>% select("condition_a", "condition_b", "jaccard"), n = 16)
message("similarity")
print(sim_stats, n = 20)
message("span")
print(bind_rows(span_overall, span_stats), n = 10)
message("private")
print(only_df %>% filter(.data$n > 0), n = 30)
