#!/usr/bin/env Rscript
# Figure S5: covariation elements vs BDBV.
# English only; Arial; dpi 600; vector first.
# Layout: a|b|c  /  d e f.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
categorical <- c("#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666")
categorical_extended <- c(
  "#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666",
  "#4393C3", "#D6604D", "#5AAE61", "#B35806", "#9970AB", "#999999"
)
diverging  <- c("#2166AC", "#F7F7F7", "#B2182B")
sequential <- c("#F7FBFF", "#6BAED6", "#08306B")
accent_red <- "#B2182B"
grey       <- "#999999"
black      <- "#222222"

suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggtree)
  library(cowplot)
  library(grid)
  library(extrafont)
  library(svglite)
  library(rsvg)
})

try({
  extrafont::loadfonts(device = "pdf", quiet = TRUE)
}, silent = TRUE)
base_family <- if ("Arial" %in% tryCatch(extrafont::fonts(), error = function(e) character())) {
  "Arial"
} else {
  "sans"
}

DATA <- .ebov_data_here

TAB <- .ebov_data_here
ART <- .ebov_data_here
FIGS <- file.path(Sys.getenv("EBOV_FIG_OUTPUT_DIR", unset = tempdir()))
dir.create(FIGS, showWarnings = FALSE, recursive = TRUE)

# Fig. 2 genome-structure and covariation annotation colors (verbatim).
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

col_ds <- "#7CB87A"
col_cov <- "#3AA3D1"
col_cov06 <- "#2166AC"
col_lost <- "#9AA0A6"
col_ctrl <- "#8A8A8A"
col_ctrl_fill <- "#D4D4D4"
col_ebov <- "#2F6F8E"
col_bdbv <- "#C45C2A"
col_bdbv_hist <- "#8D6E63"

sz_txt <- 2.1
theme_fig <- function(base_size = 6) {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      plot.title = element_blank(),
      axis.text = element_text(color = black, size = base_size),
      axis.title = element_text(color = black, size = base_size, lineheight = 0.92),
      axis.ticks = element_line(color = black, linewidth = 0.3),
      axis.ticks.length = unit(1.2, "mm"),
      axis.line = element_line(color = black, linewidth = 0.4),
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size),
      legend.key.size = unit(2.6, "mm"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      plot.margin = margin(0.6, 1.2, 0.6, 0.6)
    )
}

x_lim <- c(1, 18959)
x_br <- c(1, 5000, 10000, 15000, 18959)
x_lab <- c("1", "5 kb", "10 kb", "15 kb", "19 kb")

# ---------------------------------------------------------------------------
# a. Phylogeny — mark this study (Mayinga + 2 SNPs)
# ---------------------------------------------------------------------------
tip_lab <- c(
  NC_002549.1 = "EBOV Mayinga 1976 (this study)",
  OZ538111.1 = "EBOV Kasai DRC 2025",
  NC_014373.1 = "BDBV Uganda 2007",
  KC545393.1 = "BDBV Isiro 2012",
  OZ538083.1 = "BDBV Bunia 2026",
  OZ491530.1 = "BDBV Uganda 2026",
  OZ532046.1 = "BDBV Katwa 2026"
)

tr_raw <- ape::read.tree(file.path(ART, "FigS5_tree.treefile"))
tr <- tr_raw
tr$tip.label <- unname(tip_lab[tr$tip.label])
tr <- phangorn::midpoint(tr)
tr$edge.length[tr$edge.length > 0.04] <- 0.025

p_tree <- ggtree(tr, linewidth = 0.42, color = black) +
  geom_tiplab(
    aes(color = grepl("^EBOV", label)),
    size = sz_txt, family = base_family, offset = 0.0005
  ) +
  scale_color_manual(values = c("TRUE" = col_ebov, "FALSE" = col_bdbv), guide = "none") +
  geom_treescale(
    x = 0.001, y = 0.42, width = 0.01, fontsize = sz_txt,
    family = base_family, linesize = 0.3
  ) +
  hexpand(0.88, direction = 1) +
  theme_fig() +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    plot.margin = margin(2, 1, 2, 1)
  )

# ---------------------------------------------------------------------------
# b. Genome structure (Fig. 2 colors) + identity + 11 cov marks
# ---------------------------------------------------------------------------
id <- read_tsv(file.path(ART, "FigS5_window_identity.tsv"), show_col_types = FALSE)
id$query_label <- factor(id$query_label, levels = c("Kasai 2025", "hist BDBV", "BDBV 2026"))
cl <- read_tsv(file.path(TAB, "FigS5_cluster_lift.tsv"), show_col_types = FALSE)
pairs <- read_tsv(file.path(TAB, "FigS5_pair_lift.tsv"), show_col_types = FALSE)

gene_bar <- tibble::tibble(
  name = names(COL_SEG),
  x0 = c(1, 56, 3032, 4390, 5900, 8288, 9741, 9885, 11501, 18283),
  x1 = c(55, 3031, 4389, 5899, 8287, 9740, 9884, 11500, 18282, 18959),
  fill = unname(COL_SEG)
) %>%
  mutate(
    mid = (x0 + x1) / 2,
    lab = ifelse(name %in% c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L"), name, "")
  )

cov_ann <- cl %>%
  filter(query_label == "Kasai 2025") %>%
  transmute(cluster_id, display_n, start = mayinga_start, end = mayinga_end) %>%
  left_join(
    pairs %>% group_by(cluster_id) %>% summarise(max_score = max(score), .groups = "drop"),
    by = "cluster_id"
  ) %>%
  mutate(
    strength = case_when(
      max_score >= 0.60 ~ "Strong",
      max_score >= 0.40 ~ "Medium",
      TRUE ~ "Weak"
    ),
    strength = factor(strength, levels = c("Weak", "Medium", "Strong")),
    fill = unname(COL_COV[as.character(strength)]),
    n = display_n,
    mid = (start + end) / 2,
    half = pmax((end - start) / 2, 90),
    x0 = pmax(1, mid - half),
    x1 = pmin(18959, mid + half)
  )

p_gene <- ggplot() +
  geom_rect(
    data = gene_bar,
    aes(xmin = x0, xmax = x1, ymin = 0.42, ymax = 1.00, fill = I(fill)),
    colour = "white", linewidth = 0.12
  ) +
  geom_text(
    data = dplyr::filter(gene_bar, lab != ""),
    aes(x = mid, y = 0.71, label = lab),
    size = 1.45, family = base_family, fontface = "bold", colour = "white"
  ) +
  geom_segment(
    data = cov_ann,
    aes(x = mid, xend = mid, y = 0.00, yend = 0.38, colour = I(fill)),
    linewidth = 0.55
  ) +
  scale_x_continuous(limits = x_lim, expand = c(0.004, 0), breaks = NULL) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0), breaks = NULL) +
  labs(x = NULL, y = NULL) +
  theme_void(base_family = base_family) +
  theme(plot.margin = margin(2, 7, 0, 5))

p_id <- ggplot(id, aes(mayinga_mid, identity, color = query_label, linetype = query_label)) +
  geom_rect(
    data = cov_ann,
    aes(xmin = x0, xmax = x1, ymin = 0.38, ymax = 1.02),
    inherit.aes = FALSE, fill = cov_ann$fill, alpha = 0.16, colour = NA
  ) +
  geom_hline(yintercept = 0.685, color = col_bdbv, linewidth = 0.25, linetype = "dotted", alpha = 0.55) +
  geom_line(data = dplyr::filter(id, query_label == "Kasai 2025"), linewidth = 0.45) +
  geom_line(data = dplyr::filter(id, query_label == "BDBV 2026"), linewidth = 0.45, alpha = 0.9) +
  geom_line(data = dplyr::filter(id, query_label == "hist BDBV"), linewidth = 0.45) +
  geom_text(
    data = cov_ann,
    aes(x = mid, y = 1.045, label = n),
    inherit.aes = FALSE, size = sz_txt, family = base_family,
    fontface = "bold", colour = cov_ann$fill
  ) +
  scale_color_manual(
    values = c(`Kasai 2025` = col_ebov, `hist BDBV` = col_bdbv_hist, `BDBV 2026` = col_bdbv),
    labels = c("EBOV Kasai DRC 2025", "BDBV Uganda 2007", "BDBV Bunia 2026"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c(`Kasai 2025` = "solid", `hist BDBV` = "22", `BDBV 2026` = "solid"),
    labels = c("EBOV Kasai DRC 2025", "BDBV Uganda 2007", "BDBV Bunia 2026"),
    name = NULL
  ) +
  scale_x_continuous(limits = x_lim, breaks = x_br, labels = x_lab, expand = c(0.004, 0)) +
  scale_y_continuous(
    limits = c(0.38, 1.08),
    breaks = c(0.4, 0.6, 0.8, 1.0),
    labels = function(x) sprintf("%.0f%%", 100 * x)
  ) +
  labs(x = "Mayinga genome position", y = "Sequence identity\nvs Mayinga") +
  guides(
    colour = guide_legend(
      nrow = 1,
      override.aes = list(linewidth = 0.7, linetype = c("solid", "22", "solid"))
    ),
    linetype = "none"
  ) +
  theme_fig() +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "left",
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-2, 0, 0, 0),
    legend.key.width = unit(3.0, "mm"),
    legend.key.height = unit(2.0, "mm"),
    legend.spacing.x = unit(0.35, "mm"),
    plot.margin = margin(0, 7, 0.4, 5)
  )

leg_b <- cowplot::get_legend(p_id)
p_id <- p_id + theme(legend.position = "none", plot.margin = margin(0, 7, 1.2, 5))
p_b_top <- plot_grid(p_gene, p_id, ncol = 1, align = "v", axis = "lr", rel_heights = c(0.18, 0.82))
p_b <- plot_grid(
  p_b_top,
  plot_grid(NULL, leg_b, nrow = 1, rel_widths = c(0.08, 0.92)),
  ncol = 1, rel_heights = c(0.88, 0.12)
)

# ---------------------------------------------------------------------------
# c. Element-level pair-retention matrix
# ---------------------------------------------------------------------------
cl$query_label <- factor(cl$query_label, levels = c("Kasai 2025", "hist BDBV", "BDBV 2026"))
cl_ids <- rev(sort(unique(as.character(cl$cluster_id))))
cl$cluster_id <- factor(cl$cluster_id, levels = cl_ids)
cl$cell <- sprintf("%d/%d", cl$n_complementary, cl$n_mapped)

y_lab <- cl %>%
  filter(query_label == "Kasai 2025") %>%
  transmute(cluster_id, lab = paste0("cov", display_n))
y_map <- setNames(y_lab$lab, as.character(y_lab$cluster_id))

p_heat <- ggplot(cl, aes(query_label, cluster_id, fill = frac_complementary)) +
  geom_tile(color = "white", linewidth = 0.45, width = 0.92, height = 0.92) +
  geom_text(aes(label = cell), size = sz_txt, family = base_family, color = black) +
  annotate(
    "rect", xmin = 0.5, xmax = 3.5, ymin = 2.5, ymax = 3.5,
    colour = accent_red, fill = NA, linewidth = 0.55
  ) +  # cov9 is third from bottom when levels run cov11..cov01
  scale_fill_gradient(
    low = "#EEF2D8", high = col_ds,
    limits = c(0, 1), breaks = c(0, 1),
    name = NULL
  ) +
  scale_x_discrete(
    labels = c("EBOV\nKasai\n2025", "BDBV\nUganda\n2007", "BDBV\nBunia\n2026"),
    expand = c(0, 0.06)
  ) +
  scale_y_discrete(
    labels = function(x) unname(y_map[x]),
    expand = expansion(add = 0.08)
  ) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = "Covariant structures", title = "Covariation sites") +
  theme_fig() +
  theme(
    plot.title = element_text(
      color = black, size = 6, hjust = 0.62, vjust = 0,
      margin = margin(b = 1.4)
    ),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(size = 6, lineheight = 0.88),
    axis.text.y = element_text(size = 6),
    axis.title.y = element_text(size = 6, margin = margin(r = 3.5)),
    legend.position = "none",
    plot.margin = margin(2.2, 1.8, 2.2, 3.2)
  )

# ---------------------------------------------------------------------------
# d (was e). Pair retention vs matched controls + MW brackets
# ---------------------------------------------------------------------------
box <- read_tsv(file.path(TAB, "FigS5_retention_boxplot.tsv"), show_col_types = FALSE)
tests <- read_tsv(file.path(TAB, "FigS5_retention_enrichment_tests.tsv"), show_col_types = FALSE)
p_rand <- tests$p_mannwhitney_greater[tests$comparison == "cov_infernal_gt_matched_random"][1]
p_low <- tests$p_mannwhitney_greater[tests$comparison == "cov_infernal_gt_lowSS_noncov"][1]
fmt_p <- function(p) {
  pv <- as.numeric(p)
  if (!is.finite(pv)) return("NA")
  if (pv < 0.001) return(sprintf("%.1e", pv))
  sprintf("%.3f", pv)
}
lab_rand <- paste0("'MW '*italic(P)~'= ", fmt_p(p_rand), "'")
lab_low <- paste0("'MW '*italic(P)~'= ", fmt_p(p_low), "'")
box$retention <- as.numeric(box$retention)
box <- box %>% filter(is.finite(retention))
grp_lev <- c("Covariation", "Matched random", "lowSS non-covariation")
box$group <- factor(box$group, levels = grp_lev)
ctrl <- box %>% filter(group != "Covariation")
ctrl$group <- factor(as.character(ctrl$group), levels = grp_lev)
covp <- box %>% filter(group == "Covariation")
covp$group <- factor(as.character(covp$group), levels = grp_lev)

set.seed(21)
p_enr <- ggplot() +
  geom_jitter(
    data = ctrl, aes(group, retention),
    width = 0.16, height = 0, size = 0.18, alpha = 0.18, color = col_ctrl
  ) +
  geom_boxplot(
    data = ctrl, aes(group, retention),
    width = 0.26, outlier.shape = NA, fill = col_ctrl_fill,
    color = "#555555", linewidth = 0.30, alpha = 0.55
  ) +
  geom_jitter(
    data = covp, aes(group, retention),
    width = 0.06, height = 0, size = 0.78, color = col_cov
  ) +
  annotate("segment", x = 1, xend = 2, y = 1.10, yend = 1.10, linewidth = 0.28, colour = black) +
  annotate("segment", x = 1, xend = 1, y = 1.06, yend = 1.10, linewidth = 0.28, colour = black) +
  annotate("segment", x = 2, xend = 2, y = 1.06, yend = 1.10, linewidth = 0.28, colour = black) +
  annotate(
    "text", x = 1.5, y = 1.155, label = lab_rand, parse = TRUE,
    size = sz_txt, family = base_family, colour = black
  ) +
  annotate("segment", x = 1, xend = 3, y = 1.24, yend = 1.24, linewidth = 0.28, colour = black) +
  annotate("segment", x = 1, xend = 1, y = 1.20, yend = 1.24, linewidth = 0.28, colour = black) +
  annotate("segment", x = 3, xend = 3, y = 1.20, yend = 1.24, linewidth = 0.28, colour = black) +
  annotate(
    "text", x = 2.0, y = 1.295, label = lab_low, parse = TRUE,
    size = sz_txt, family = base_family, colour = black
  ) +
  scale_x_discrete(
    limits = grp_lev,
    labels = NULL,
    drop = FALSE
  ) +
  scale_y_continuous(breaks = c(0, 0.5, 1.0)) +
  coord_cartesian(ylim = c(0, 1.34), clip = "off") +
  annotate(
    "text", x = 1:3, y = -0.06,
    label = c("Covariant structures", "Matched windows", "lowSS"),
    angle = -45, hjust = 0, vjust = 1,
    size = sz_txt, family = base_family, colour = black
  ) +
  labs(x = NULL, y = "Pair-retention score") +
  theme_fig() +
  theme(
    axis.text.x = element_blank(),
    plot.margin = margin(3.5, 2, 1, 1)
  )

# ---------------------------------------------------------------------------
# e (was f). Identity vs pair retention
# ---------------------------------------------------------------------------
elem <- read_tsv(file.path(TAB, "FigS5_element_identity_retention.tsv"), show_col_types = FALSE)
rand_bg <- box %>% filter(group == "Matched random")

lab <- elem %>%
  filter(cluster_id %in% c("cov06", "cov09", "cov10", "cov11")) %>%
  transmute(
    cluster_id,
    label = paste0("cov", display_n),
    identity_hist,
    retention = retention_infernal_hist,
    nudge_x = case_when(
      cluster_id == "cov06" ~ 0.000,
      cluster_id == "cov09" ~ 0.010,
      cluster_id == "cov10" ~ 0.020,
      TRUE ~ -0.050
    ),
    nudge_y = case_when(
      cluster_id == "cov06" ~ -0.075,
      cluster_id == "cov09" ~ 0.060,
      cluster_id == "cov10" ~ 0.070,
      TRUE ~ 0.060
    )
  )

p_sc <- ggplot() +
  geom_point(
    data = rand_bg, aes(identity, retention),
    color = col_lost, size = 0.25, alpha = 0.24
  ) +
  geom_point(
    data = elem, aes(identity_hist, retention_infernal_hist),
    color = col_cov, size = 0.82
  ) +
  geom_text(
    data = lab,
    aes(identity_hist + nudge_x, retention + nudge_y, label = label),
    size = sz_txt, family = base_family, color = black
  ) +
  scale_x_continuous(
    limits = c(0.36, 0.95),
    labels = function(x) sprintf("%.0f%%", 100 * x)
  ) +
  scale_y_continuous(limits = c(0.22, 1.14), breaks = c(0.4, 0.7, 1.0)) +
  labs(x = "Sequence identity\nEBOV vs BDBV", y = "Pair-retention score") +
  theme_fig() +
  theme(plot.margin = margin(3.5, 2, 1, 1))

# ---------------------------------------------------------------------------
# f (was g). cov06 element: arcs + dot-bracket + 4-taxon alignment
# Pair ticks drop from each arc foot onto the matching `(`/`)`.
# PDF fixer must keep NimbusMono TJ or the DBN packs left of the arcs.
# ---------------------------------------------------------------------------
aln_g <- read_tsv(file.path(ART, "FigS5_element_aln.tsv"), show_col_types = FALSE)
arcs_g <- read_tsv(file.path(ART, "FigS5_element_arcs.tsv"), show_col_types = FALSE)
aln_g$taxon <- factor(aln_g$taxon, levels = c("Mayinga", "Kasai", "hist.", "2026"))
arcs_g$class <- factor(arcs_g$class, levels = c("non", "cov"))

make_arc <- function(ci, cj, klass, n = 48) {
  mid <- (ci + cj) / 2
  half <- (cj - ci) / 2
  h <- half * 0.11
  t <- seq(0, pi, length.out = n)
  tibble::tibble(
    x = mid + half * cos(pi - t),
    y = h * sin(t),
    class = klass,
    id = paste(ci, cj, sep = "-")
  )
}
arc_path <- dplyr::bind_rows(lapply(seq_len(nrow(arcs_g)), function(k) {
  make_arc(arcs_g$col_i[k], arcs_g$col_j[k], as.character(arcs_g$class[k]))
}))
arc_path$class <- factor(arc_path$class, levels = c("non", "cov"))
pair_tick <- dplyr::bind_rows(
  dplyr::transmute(arcs_g, col = col_i, class),
  dplyr::transmute(arcs_g, col = col_j, class)
)
pair_tick$class <- factor(pair_tick$class, levels = c("non", "cov"))

ss <- aln_g %>%
  filter(taxon == "Mayinga") %>%
  transmute(col, dbn, pair_class)
ss$y <- -0.32
tax_y <- c(Mayinga = -1.00, Kasai = -1.68, `hist.` = -2.36, `2026` = -3.04)
aln_g$y <- unname(tax_y[as.character(aln_g$taxon)])
aln_g$lab_col <- ifelse(aln_g$mismatch == 1, col_bdbv, black)
ss$lab_col <- ifelse(ss$pair_class == "cov", "#2F6B3A", black)

cov_cols <- ss %>% filter(pair_class == "cov")
may_aln <- dplyr::filter(aln_g, taxon == "Mayinga")
tick_pos <- unique(c(
  min(may_aln$mayinga_pos, na.rm = TRUE),
  pretty(range(may_aln$mayinga_pos, na.rm = TRUE), n = 4),
  max(may_aln$mayinga_pos, na.rm = TRUE)
))
tick <- tibble::tibble(
  pos = tick_pos,
  col = stats::approx(may_aln$mayinga_pos, may_aln$col, xout = tick_pos, ties = "ordered")$y
)
row_lab <- tibble::tibble(
  x = -1.8,
  y = c(-0.32, unname(tax_y)),
  lab = c(
    "Structure",
    "EBOV Mayinga 1976",
    "EBOV Kasai DRC 2025",
    "BDBV Uganda 2007",
    "BDBV Bunia 2026"
  )
)
leg <- tibble::tibble(
  x = -36.4,
  xend = -32.4,
  y = c(2.95, 2.22),
  lab = c("Covariation", "Other pair"),
  class = factor(c("cov", "non"), levels = c("non", "cov"))
)

p_g <- ggplot() +
  geom_rect(
    data = cov_cols,
    aes(xmin = col - 0.46, xmax = col + 0.46, ymin = -3.35, ymax = 0.12),
    fill = col_ds, alpha = 0.10, colour = NA
  ) +
  geom_path(
    data = arc_path,
    aes(x, y, group = id, colour = class, linewidth = class),
    lineend = "butt"
  ) +
  geom_segment(
    data = pair_tick,
    aes(x = col, xend = col, y = 0.00, yend = -0.48, colour = class, linewidth = class),
    lineend = "butt"
  ) +
  geom_text(
    data = ss, aes(col, y, label = dbn),
    size = 1.55, family = "mono", colour = ss$lab_col
  ) +
  geom_text(
    data = dplyr::filter(aln_g, mismatch != 1),
    aes(col, y, label = base),
    size = 1.55, family = "mono", colour = black
  ) +
  geom_text(
    data = dplyr::filter(aln_g, mismatch == 1),
    aes(col, y, label = base),
    size = 1.55, family = "mono", fontface = "bold", colour = col_bdbv
  ) +
  geom_text(
    data = row_lab, aes(x, y, label = lab),
    size = sz_txt, family = base_family, hjust = 1, colour = black
  ) +
  geom_text(
    data = tick, aes(col, y = -3.52, label = pos),
    size = sz_txt, family = base_family, colour = black
  ) +
  annotate(
    "text", x = -36.4, y = 3.68, label = {
      title_path <- file.path(TAB, "FigS5_element_title.txt")
      if (file.exists(title_path)) readLines(title_path, n = 1L, warn = FALSE) else "Structure"
    },
    hjust = 0, vjust = 0.5, size = sz_txt, family = base_family,
    fontface = "bold", colour = black
  ) +
  geom_segment(
    data = leg, aes(x = x, xend = xend, y = y, yend = y, colour = class, linewidth = class),
    lineend = "round"
  ) +
  geom_text(
    data = leg, aes(x = xend + 0.55, y = y, label = lab),
    size = sz_txt, family = base_family, hjust = 0, colour = black
  ) +
  scale_colour_manual(values = c(cov = col_ds, non = "#B4B4B4"), guide = "none") +
  scale_linewidth_manual(values = c(cov = 0.55, non = 0.28), guide = "none") +
  coord_cartesian(xlim = c(-39.5, 87.8), ylim = c(-3.80, 4.55), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_void(base_family = base_family) +
  theme(plot.margin = margin(3.5, 1.6, 1, 1))

# ---------------------------------------------------------------------------
# Compose: a | b | c   then   d e f
# ---------------------------------------------------------------------------
row1 <- plot_grid(
  p_tree, p_b, p_heat, ncol = 3, rel_widths = c(0.72, 1.14, 0.64),
  labels = c("a", "b", "c"), label_fontfamily = base_family,
  label_size = 7, label_fontface = "bold",
  label_x = 0.01, label_y = 0.99
)
aligned_de <- cowplot::align_plots(p_enr, p_sc, align = "hv", axis = "tblr")
row2 <- plot_grid(
  aligned_de[[1]], aligned_de[[2]], p_g, ncol = 3, rel_widths = c(0.62, 0.62, 2.06),
  labels = c("d", "e", "f"), label_fontfamily = base_family,
  label_size = 7, label_fontface = "bold",
  label_x = c(0.01, 0.01, 0.00), label_y = 1.02
)
page <- plot_grid(
  row1, NULL, row2, NULL, ncol = 1,
  rel_heights = c(1.18, 0.10, 1.20, 0.22)
)

w_mm <- 183
h_mm <- 89
w_in <- w_mm / 25.4
h_in <- h_mm / 25.4
out <- file.path(FIGS, "figs5_main")

# SVG without textLength. PDF via rsvg, then drop TJ letter-spacing noise
# (same fixer as Figure 2). PNG/TIFF from the fixed PDF so preview matches.
svg_path <- paste0(out, ".svg")
pdf_path <- paste0(out, ".pdf")
svglite::svglite(svg_path, width = w_in, height = h_in, fix_text_size = FALSE)
print(page)
dev.off()
rsvg::rsvg_pdf(svg_path, pdf_path)
fixer <- Find(
  file.exists,
  c(
    file.path(Sys.getenv("EBOV_LIB_DIR", ""), "fix_pdf_text_spacing.py"),
    file.path(DATA, "scripts/fix_pdf_text_spacing.py")
  )
)
if (!is.null(fixer)) {
  st <- system2("python3", c(fixer, pdf_path))
  if (!identical(st, 0L)) {
    warning("PDF spacing fixer returned ", st, " for ", pdf_path)
  }
}
system2("pdftocairo", c("-png", "-r", "600", "-singlefile", pdf_path, out))
system2(
  "convert",
  c(paste0(out, ".png"), "-compress", "lzw", paste0(out, ".tiff"))
)

message("Wrote ", out, ".{pdf,svg,png,tiff} as a|b|c / d e f (", w_mm, "x", h_mm, " mm)")
