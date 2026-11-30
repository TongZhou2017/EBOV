#!/usr/bin/env Rscript
# Rectangular phylogram, two mapping columns only.
#   Year = outbreak-year sequential gradient; family/outgroup = grey.
#   Covariation column = n genomes in that tip/clade that are in the 551 seqDB.
# English labels only.

# Shared categorical / sequential colours.
source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
categorical <- c("#2166AC", "#B2182B", "#1B7837", "#F1A340", "#762A83", "#666666")
sequential <- c("#F7FBFF", "#6BAED6", "#08306B")
accent_red <- "#B2182B"
grey       <- "#999999"
black      <- "#222222"

# Keep 1976–2014 gold/orange; reserve deep red for 2025 so the
# experimental 1976 + Kasai sister clade reads as the recent focus.
year_breaks <- c(1976, 2007, 2014, 2022, 2025)
year_ramp <- c("#FEE391", "#FEC44F", "#F1A340", "#D6604D", "#B2182B")
year_ramp_pos <- (year_breaks - 1976) / (2025 - 1976)
# 0 stays cream; any n>=1 jumps to a readable orange so coverage looks present.
covar_ramp <- c("#FFF7EC", "#FDAE6B", "#F16913", "#D94801")
covar_lo  <- covar_ramp[[1]]
covar_hi  <- covar_ramp[[length(covar_ramp)]]
year_na   <- "#D9D9D9"

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(ggtree)
  library(ggnewscale)
  library(cowplot)
  library(extrafont)
})
try({
  extrafont::loadfonts(device = "pdf", quiet = TRUE)
  if (!"Arial" %in% extrafont::fonts()) {
    extrafont::font_import(
      paths = "/usr/share/fonts/truetype/msttcorefonts",
      recursive = FALSE, prompt = FALSE, pattern = "^[Aa]rial"
    )
    extrafont::loadfonts(device = "pdf", quiet = TRUE)
  }
}, silent = TRUE)
base_family <- if ("Arial" %in% tryCatch(extrafont::fonts(), error = function(e) character())) {
  "Arial"
} else {
  "sans"
}
# One type scale for the whole page. geom_text uses mm; theme uses pt.
# 11.5 pt ≈ 4.0 mm, so tip labels, axes, legend and in-plot stats match.
txt_mm <- 4.0
txt_pt <- 11.5
lab_pt <- 14

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) {
  args[[1]]
} else {
  .ebov_data_here
}

nwk <- file.path(root, "artifacts/plot/display.nwk")
tips_tsv <- file.path(root, "artifacts/plot/display_tips.tsv")
fig_dir <- file.path(root, "figs")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

tr <- read.tree(nwk)
raw <- read.delim(tips_tsv, stringsAsFactors = FALSE)
raw$n <- as.numeric(raw$n)
raw$frac_551 <- as.numeric(raw$frac_551)
raw$n_covary551 <- as.numeric(raw$n_covary551)
raw$true_r2t <- as.numeric(raw$true_r2t)
raw$plot_r2t <- as.numeric(raw$plot_r2t)
raw$short_label[is.na(raw$short_label)] <- ""
raw$max_depth <- as.numeric(raw$max_depth)
raw$min_depth <- as.numeric(raw$min_depth)
raw$min_depth[is.na(raw$min_depth)] <- 0
raw$year <- if ("year" %in% names(raw)) as.numeric(raw$year) else NA_real_
raw$tri_fill <- ifelse(raw$taxon == "Zaire", sequential[[2]], "#D9D9D9")
raw$is_family <- raw$taxon != "Zaire"
covar_max <- max(raw$n_covary551, na.rm = TRUE)
stopifnot(all(tr$tip.label %in% raw$id))
raw <- raw[match(tr$tip.label, raw$id), ]

yam_ids <- raw$id[raw$outbreak == "Ebov-1976" | raw$kind == "query" | raw$id == "NC_002549.1"]
kasai_ids <- raw$id[raw$outbreak == "Ebov-2025" | raw$short_label == "2025 Kasai"]
focus_ids <- unique(c(yam_ids, kasai_ids))
focus_ids <- focus_ids[focus_ids %in% tr$tip.label]
yam_node <- if (length(focus_ids) >= 2) ape::getMRCA(tr, focus_ids) else NA_integer_
n_ref <- max(raw$n[raw$kind == "triangle"], na.rm = TRUE)
x_max <- max(ape::node.depth.edgelength(tr))
zaire_stem_true <- NA_real_
if (any(raw$taxon == "Zaire" & !is.na(raw$true_r2t) & !is.na(raw$plot_r2t))) {
  zaire_stem_true <- median(
    raw$true_r2t[raw$taxon == "Zaire"] - raw$plot_r2t[raw$taxon == "Zaire"],
    na.rm = TRUE
  )
}

meta <- data.frame(
  label = raw$id,
  kind = raw$kind,
  n = raw$n,
  taxon = raw$taxon,
  short_label = raw$short_label,
  tri_fill = raw$tri_fill,
  stringsAsFactors = FALSE
)

vis_depth <- function(d, d_lo = 0.0065, d_hi = 0.020) {
  ld <- log10(pmax(as.numeric(d), 1e-5))
  t <- (ld - log10(1e-5)) / (log10(0.18) - log10(1e-5))
  t <- pmin(pmax(t, 0), 1)
  d_lo + (d_hi - d_lo) * t
}

wedge_h <- function(n, n_ref, h_min, h_max) {
  h_min + (h_max - h_min) * sqrt(pmax(as.numeric(n), 1) / max(n_ref, 1))
}

mixed_wedges <- function(df, h_min, h_max) {
  if (nrow(df) == 0) {
    return(data.frame(group = character(), x = numeric(), y = numeric(), fill = character()))
  }
  rows <- lapply(seq_len(nrow(df)), function(i) {
    r <- df[i, ]
    h <- wedge_h(r$n, n_ref, h_min, h_max)
    d_far <- vis_depth(r$max_depth)
    d_near <- min(vis_depth(r$min_depth), d_far)
    data.frame(
      group = r$label,
      x = c(r$x, r$x + d_near, r$x + d_far),
      y = c(r$y, r$y - h / 2, r$y + h / 2),
      fill = r$tri_fill,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

style_tips <- function(p) {
  p +
    geom_tippoint(
      data = td_filter(kind == "query"),
      shape = 23, size = 3.2, fill = accent_red, color = black, stroke = 0.4
    ) +
    geom_tippoint(
      data = td_filter(kind == "isolate"),
      shape = 21, size = 2.2, fill = categorical[[1]], color = black, stroke = 0.35
    ) +
    geom_tippoint(
      data = td_filter(kind == "yambuku"),
      shape = 21, size = 2.0, fill = "white", color = categorical[[1]], stroke = 0.75
    ) +
    geom_tippoint(
      data = td_filter(kind == "outgroup"),
      shape = 21, size = 1.8, fill = grey, color = black, stroke = 0.3
    )
}

add_wedges <- function(p, raw_df, h_min, h_max) {
  td <- as.data.frame(p$data)
  ann <- merge(td[td$isTip, c("label", "y", "x")], raw_df, by.x = "label", by.y = "id")
  ann$short_label[is.na(ann$short_label)] <- ""
  wedges <- mixed_wedges(ann[ann$kind == "triangle", ], h_min, h_max)
  ann$x_end <- ann$x
  if (nrow(wedges) > 0) {
    far <- aggregate(x ~ group, wedges, max)
    ann$x_end[match(far$group, ann$label)] <- far$x
    p <- p + geom_polygon(
      data = wedges, aes(x = x, y = y, group = group),
      inherit.aes = FALSE, fill = wedges$fill, color = "#08306B", linewidth = 0.25
    )
  }
  list(p = p, ann = ann)
}

build_tree <- function() {
  p <- ggtree(tr, layout = "rectangular") %<+% meta
  p <- p + geom_tree(linewidth = 0.32, color = black)
  if (!is.null(yam_node) && !is.na(yam_node)) {
    p <- p + geom_hilight(node = yam_node, fill = accent_red, alpha = 0.13, extend = 0.014)
  }
  p <- style_tips(p)
  packed <- add_wedges(p, raw, 0.58, 1.95)
  p <- packed$p
  ann <- packed$ann
  zaire_tri <- ann$kind == "triangle" & ann$taxon == "Zaire" & ann$short_label != "2025 Kasai"
  ann$short_label[zaire_tri] <- ""
  ann$short_label <- sub(" \\(n=[0-9]+\\)$", "", ann$short_label)
  ann$short_label <- sub("^n=[0-9]+$", "", ann$short_label)
  x_tip <- max(ann$x_end, ann$x, na.rm = TRUE)
  col_w <- 0.0064
  lab_n <- max(nchar(ann$short_label[nzchar(ann$short_label)]), na.rm = TRUE)
  x_year <- x_tip + 0.022 + lab_n * 0.00285
  x_lab <- x_year - col_w / 2 - 0.011
  x_cov <- x_year + 0.0105
  y_top <- max(ann$y, na.rm = TRUE) + 1.15
  ann$year_tile <- ifelse(ann$is_family, grey, ifelse(is.finite(ann$year), NA_character_, year_na))
  zaire_year <- ann[!ann$is_family & is.finite(ann$year), ]
  other_year <- ann[ann$is_family | !is.finite(ann$year), ]
  p +
    geom_segment(
      data = ann,
      aes(x = x_end, xend = x_year - col_w / 2, y = y, yend = y),
      inherit.aes = FALSE, linewidth = 0.15, color = "#BDBDBD", linetype = "22"
    ) +
    geom_text(
      data = ann[nzchar(ann$short_label) & ann$taxon == "Zaire" & ann$kind != "isolate", ],
      aes(x = x_lab, y = y, label = short_label),
      inherit.aes = FALSE, hjust = 1, size = txt_mm, color = black, family = base_family
    ) +
    geom_text(
      data = ann[nzchar(ann$short_label) & (ann$taxon != "Zaire" | ann$kind == "isolate"), ],
      aes(x = x_lab, y = y, label = short_label),
      inherit.aes = FALSE, hjust = 1, size = txt_mm, color = black,
      family = base_family, fontface = "italic"
    ) +
    geom_tile(
      data = zaire_year, aes(x = x_year, y = y, fill = year),
      width = col_w, height = 0.84, inherit.aes = FALSE, color = "white", linewidth = 0.12
    ) +
    scale_fill_gradientn(
      colours = year_ramp, values = year_ramp_pos, limits = c(1976, 2025),
      na.value = year_na, guide = "none"
    ) +
    geom_tile(
      data = other_year, aes(x = x_year, y = y),
      width = col_w, height = 0.84, inherit.aes = FALSE,
      fill = other_year$year_tile, color = "white", linewidth = 0.12
    ) +
    new_scale_fill() +
    geom_tile(
      data = ann, aes(x = x_cov, y = y, fill = n_covary551),
      width = col_w, height = 0.84, inherit.aes = FALSE, color = "white", linewidth = 0.12
    ) +
    scale_fill_gradientn(
      colours = covar_ramp,
      values = covar_pos,
      limits = c(0, covar_max),
      guide = "none"
    ) +
    annotate(
      "text", x = x_year, y = y_top, label = "Year",
      hjust = 1, size = txt_mm, color = black, family = base_family
    ) +
    annotate(
      "text", x = x_cov, y = y_top, label = "n",
      hjust = 0, size = txt_mm, color = black, family = base_family
    ) +
    coord_cartesian(xlim = c(0, x_cov + 0.034), ylim = c(0.15, y_top + 0.85), clip = "off") +
    theme_tree() +
    theme(
      text = element_text(family = base_family),
      plot.margin = margin(10, 6, 2, 4),
      legend.position = "none"
    )
}

build_inset <- function() {
  inset_ids <- unique(c(yam_ids, raw$id[raw$outbreak == "Ebov-2025" | raw$short_label == "2025 Kasai"]))
  inset_ids <- inset_ids[inset_ids %in% tr$tip.label]
  sub <- ape::keep.tip(tr, inset_ids)
  p_in <- ggtree(sub, layout = "rectangular") %<+% meta[meta$label %in% inset_ids, ]
  p_in <- p_in + geom_tree(linewidth = 0.35, color = black)
  p_in <- style_tips(p_in)
  packed <- add_wedges(p_in, raw, 0.28, 0.70)
  packed$p +
    geom_tiplab(aes(label = short_label), size = 2.05, offset = 0.00002, color = black) +
    geom_treescale(
      x = 0, y = -0.7, width = 0.0002, fontsize = 2.05, linesize = 0.3,
      label = "0.0002", offset = 0.35
    ) +
    coord_cartesian(clip = "off") +
    theme_tree() +
    theme(
      plot.margin = margin(8, 48, 8, 8),
      plot.background = element_rect(fill = "white", colour = "#BDBDBD", linewidth = 0.3)
    )
}

ramp_cols <- function(pal, t) {
  apply(grDevices::colorRamp(pal, space = "Lab")(t), 1, function(rgb) {
    grDevices::rgb(rgb[1], rgb[2], rgb[3], maxColorValue = 255)
  })
}

year_color <- function(yrs) {
  pal <- grDevices::colorRamp(year_ramp, space = "Lab")
  u <- stats::approx(year_ramp_pos, seq(0, 1, length.out = length(year_ramp_pos)), xout = (yrs - 1976) / 49, rule = 2)$y
  rgb <- pal(u)
  grDevices::rgb(rgb[, 1], rgb[, 2], rgb[, 3], maxColorValue = 255)
}

covar_pos <- c(0, min(1, 1 / max(covar_max, 1)), 0.40, 1)

# Vertical stack for the upper-left blank of panel a: scale, identity, Year, Covar.
build_ul_legend <- function() {
  year_vals <- c(1976, 2007, 2014, 2025)
  year_df <- data.frame(y = seq_along(year_vals), lab = as.character(year_vals), fill = year_color(year_vals))
  id_df <- data.frame(
    y = 5:1,
    lab = c(
      "This study (2 SNPs)",
      "Synonymous-analysis genome",
      "1976 neighbour",
      "Collapsed clade",
      "Family / outgroup"
    )
  )
  p_scale <- ggplot() +
    annotate("segment", x = 0.08, xend = 1.35, y = 0.72, yend = 0.72, color = black, linewidth = 0.45) +
    annotate(
      "text", x = 1.48, y = 0.72, label = "0.01 substitutions/site",
      hjust = 0, vjust = 0.5, size = txt_mm, color = black, family = base_family
    ) +
    xlim(0, 6.8) +
    ylim(0, 1.1) +
    theme_void()
  p_id <- ggplot(id_df, aes(x = 0.08, y = y)) +
    geom_point(data = data.frame(x = 0.20, y = 5), shape = 23, size = 2.5, fill = accent_red, color = black) +
    geom_point(data = data.frame(x = 0.20, y = 4), shape = 21, size = 2.1, fill = categorical[[1]], color = black) +
    geom_point(data = data.frame(x = 0.20, y = 3), shape = 21, size = 1.95, fill = "white", color = categorical[[1]], stroke = 0.75) +
    geom_point(data = data.frame(x = 0.20, y = 2), shape = 24, size = 2.5, fill = sequential[[2]], color = "#08306B") +
    geom_point(data = data.frame(x = 0.20, y = 1), shape = 21, size = 1.85, fill = grey, color = black) +
    geom_text(aes(x = 0.42, label = lab), hjust = 0, size = txt_mm, color = black, family = base_family) +
    xlim(0, 6.8) +
    ylim(0.4, 5.6) +
    theme_void()
  tile <- 0.32
  step <- 0.56
  year_stack <- data.frame(
    y = step * (5:0),
    lab = c(rev(as.character(year_vals)), "family", "no year"),
    fill = c(rev(year_df$fill), grey, year_na)
  )
  p_year <- ggplot(year_stack, aes(x = 0.24, y = y, fill = fill)) +
    geom_tile(width = tile, height = tile, color = "white", linewidth = 0.12) +
    scale_fill_identity() +
    geom_text(aes(x = 0.50, label = lab), hjust = 0, size = txt_mm, color = black, family = base_family) +
    annotate("text", x = 0.08, y = step * 5 + 0.38, label = "Year", size = txt_mm, color = black, hjust = 0, family = base_family) +
    coord_fixed(xlim = c(0, 6.8), ylim = c(-0.28, step * 5 + 0.58), ratio = 1, expand = FALSE) +
    theme_void()
  n_strip <- 72
  y_lo <- 0.10
  y_hi <- step * 2 + 0.20
  cov_strip <- data.frame(
    y = seq(y_lo, y_hi, length.out = n_strip),
    z = seq(0, covar_max, length.out = n_strip)
  )
  p_cov <- ggplot(cov_strip, aes(x = 0.24, y = y, fill = z)) +
    geom_tile(width = tile, height = (y_hi - y_lo) / (n_strip - 1) * 1.08) +
    scale_fill_gradientn(
      colours = covar_ramp, values = covar_pos, limits = c(0, covar_max), guide = "none"
    ) +
    annotate("segment", x = 0.42, xend = 0.42, y = y_lo, yend = y_hi, color = black, linewidth = 0.3) +
    annotate("text", x = 0.50, y = y_lo, label = "0", hjust = 0, vjust = 0.5, size = txt_mm, color = black, family = base_family) +
    annotate("text", x = 0.50, y = y_hi, label = as.character(covar_max), hjust = 0, vjust = 0.5, size = txt_mm, color = black, family = base_family) +
    annotate("text", x = 0.08, y = y_hi + 0.38, label = "Covar. n", size = txt_mm, color = black, hjust = 0, family = base_family) +
    coord_fixed(xlim = c(0, 6.8), ylim = c(-0.28, y_hi + 0.58), ratio = 1, expand = FALSE) +
    theme_void()
  bars <- plot_grid(p_year, p_cov, ncol = 1, rel_heights = c(1.55, 0.92), align = "v")
  plot_grid(p_scale, p_id, bars, ncol = 1, rel_heights = c(0.20, 0.58, 0.95), align = "v")
}

theme_fig2 <- function(base = txt_pt) {
  theme_classic(base_size = base, base_family = base_family) +
    theme(
      text = element_text(family = base_family, color = black, size = base),
      axis.line = element_line(linewidth = 0.4, colour = black),
      axis.ticks = element_line(linewidth = 0.35, colour = black),
      axis.ticks.length = unit(1.5, "mm"),
      axis.text = element_text(color = black, size = base, family = base_family),
      axis.title = element_text(color = black, size = base, family = base_family),
      plot.background = element_blank(),
      panel.background = element_blank(),
      legend.position = "none",
      plot.margin = margin(12, 8, 6, 8)
    )
}

build_panel_b <- function() {
  cmp <- file.path(root, "artifacts/compare/nextstrain/shared_tips.tsv")
  sum_p <- file.path(root, "artifacts/compare/nextstrain/summary.tsv")
  tips <- read.delim(cmp, stringsAsFactors = FALSE)
  tips$ns_div <- as.numeric(tips$ns_div)
  tips$iq_r2t <- as.numeric(tips$iq_r2t)
  summ <- read.delim(sum_p, stringsAsFactors = FALSE)
  val <- function(key) summ$value[summ$metric == key]
  rho <- suppressWarnings(cor(tips$ns_div, tips$iq_r2t, method = "spearman"))
  lim <- range(c(tips$ns_div, tips$iq_r2t), na.rm = TRUE)
  pad <- diff(lim) * 0.07
  lim <- c(0, lim[2] + pad)
  brk <- c(0, 0.01, 0.02, 0.03)
  ggplot(tips, aes(x = ns_div, y = iq_r2t)) +
    geom_abline(slope = 1, intercept = 0, color = "#BDBDBD", linewidth = 0.4) +
    geom_point(
      shape = 21, size = 2.15, fill = "#2166AC", color = "white",
      stroke = 0.28, alpha = 0.80
    ) +
    scale_x_continuous(breaks = brk) +
    scale_y_continuous(breaks = brk) +
    coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
    annotate(
      "text",
      x = lim[1] + 0.06 * diff(lim),
      y = lim[2] - 0.06 * diff(lim),
      hjust = 0, vjust = 1, size = txt_mm, color = black, lineheight = 1.05,
      family = base_family,
      label = paste0(
        "n = ", val("shared_tips"), "\n",
        "backbone RF = ", val("backbone_normalized_rf"), "\n",
        "r = ", sprintf("%.3f", rho)
      )
    ) +
    labs(
      x = "Nextstrain (substitutions/site)",
      y = "This study (substitutions/site)"
    ) +
    theme_fig2()
}

outbreak_lab <- c(
  "Ebov-1976" = "Yambuku / Bonduni",
  "Ebov-1994" = "Gabon 1994",
  "Ebov-1995" = "Kikwit",
  "Ebov-1996b" = "Gabon 1996",
  "Ebov-2001a" = "Ilembe",
  "Ebov-2007" = "Luebo",
  "Ebov-2014" = "Lomela",
  "Ebov-2013" = "Makona",
  "Ebov-2017" = "Likati",
  "Ebov-2018a" = "Bikoro",
  "Ebov-2018b" = "Ituri",
  "Ebov-2013/r2021" = "Guinea 2021",
  "Ebov-2018b/r2021b" = "Nord-Kivu 2021",
  "Ebov-2018b/r2022" = "Nord-Kivu 2022",
  "Ebov-2022" = "Equateur 2022",
  "Ebov-2025" = "Kasai 2025"
)

lineage_of <- function(outbreak) {
  out <- as.character(outbreak)
  lin <- rep("Other", length(out))
  lin[out == "Ebov-1976"] <- "Mayinga"
  lin[out %in% c("Ebov-1994", "Ebov-1995", "Ebov-1996b")] <- "Kikwit / Gabon"
  lin[out %in% c("Ebov-2013", "Ebov-2013/r2021")] <- "Makona"
  lin[out %in% c("Ebov-2018b", "Ebov-2018b/r2021b", "Ebov-2018b/r2022")] <- "Ituri"
  lin[out == "Ebov-2025"] <- "Kasai"
  lin
}

lineage_cols <- c(
  Mayinga = "#2166AC",
  "Kikwit / Gabon" = "#1B7837",
  Makona = "#F1A340",
  Ituri = "#762A83",
  Kasai = "#B2182B",
  Other = "#666666"
)

outbreak_tips <- function() {
  plus_path <- file.path(root, "artifacts/clade/outbreak_tips.tsv")
  plus <- read.delim(plus_path, stringsAsFactors = FALSE)
  tips <- data.frame(
    id = plus$id,
    outbreak = plus$outbreak,
    year_pt = plus$year,
    in_ds = as.logical(plus$in_ds),
    stringsAsFactors = FALSE
  )
  tips$outbreak_lab <- unname(outbreak_lab[tips$outbreak])
  tips$outbreak_lab[is.na(tips$outbreak_lab)] <- plus$short
  tips$lineage <- factor(
    ifelse(plus$lineage %in% names(lineage_cols), plus$lineage, lineage_of(tips$outbreak)),
    levels = names(lineage_cols)
  )
  tips$set <- factor(
    ifelse(tips$in_ds, "codon MSA", "tree only"),
    levels = c("codon MSA", "tree only")
  )
  tips
}

build_panel_c <- function() {
  tips <- outbreak_tips()
  tips$outbreak_lab <- factor(
    tips$outbreak_lab,
    levels = rev(unique(tips$outbreak_lab[order(tips$year_pt, tips$outbreak_lab)]))
  )
  n_genomes <- nrow(tips)
  y_top <- levels(tips$outbreak_lab)[[nlevels(tips$outbreak_lab)]]
  ggplot(tips, aes(x = year_pt, y = outbreak_lab, fill = lineage)) +
    geom_point(
      shape = 21, size = 2.35, color = black, stroke = 0.28,
      position = position_jitter(width = 0.16, height = 0.07, seed = 1)
    ) +
    annotate(
      "text",
      x = 2030,
      y = y_top,
      hjust = 1,
      vjust = 0,
      size = 3.0,
      color = black,
      family = base_family,
      lineheight = 1.05,
      label = paste0(
        "n = ", n_genomes, " genomes\n",
        "(one row: multiple isolates)"
      )
    ) +
    scale_fill_manual(values = lineage_cols, name = "Lineage") +
    scale_x_continuous(breaks = c(1976, 2014, 2025), limits = c(1970, 2032)) +
    scale_y_discrete(expand = expansion(add = c(2.6, 1.45))) +
    labs(x = "Year", y = NULL) +
    guides(
      fill = guide_legend(ncol = 1, override.aes = list(shape = 21, color = black))
    ) +
    theme_fig2() +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.10, 0.02),
      legend.justification = c(0, 0),
      legend.background = element_rect(fill = "white", color = NA),
      legend.margin = margin(1, 3, 1, 1),
      legend.title = element_text(size = txt_pt, family = base_family, color = black, face = "bold"),
      legend.text = element_text(size = txt_pt, family = base_family, color = black),
      legend.spacing.y = unit(0.6, "mm"),
      legend.spacing.x = unit(2.0, "mm"),
      legend.key.size = unit(3.6, "mm"),
      axis.text.x = element_text(angle = 0, hjust = 0.5, size = txt_pt, family = base_family, color = black),
      axis.text.y = element_text(size = txt_pt, family = base_family, color = black, lineheight = 0.88),
      plot.margin = margin(20, 8, 8, 12)
    )
}

build_panel_d <- function() {
  pairs <- read.delim(file.path(root, "artifacts/compare/pairwise/pairwise_ng86.tsv"), stringsAsFactors = FALSE)
  long <- rbind(
    data.frame(kind = "Sd", value = pairs$Sd, stringsAsFactors = FALSE),
    data.frame(kind = "Nd", value = pairs$Nd, stringsAsFactors = FALSE)
  )
  long$kind <- factor(long$kind, levels = c("Sd", "Nd"))
  long$xpos <- ifelse(long$kind == "Sd", 0.88, 2.28)
  sd_v <- long$value[long$kind == "Sd"]
  nd_v <- long$value[long$kind == "Nd"]
  mx <- max(boxplot.stats(sd_v)$stats[5], boxplot.stats(nd_v)$stats[5], na.rm = TRUE)
  mn <- min(boxplot.stats(sd_v)$stats[1], boxplot.stats(nd_v)$stats[1], na.rm = TRUE)
  pad <- (mx - mn) * 0.18
  n_pos <- sum(pairs$Sd > 0)
  y_lo <- min(long$value, mn - pad * 0.1, na.rm = TRUE)
  y_hi <- max(long$value, mx + pad, na.rm = TRUE)
  ggplot(long, aes(x = xpos, y = value, fill = kind, group = kind)) +
    geom_jitter(
      width = 0.08, height = 0, shape = 16, size = 1.05,
      color = black, alpha = 0.28
    ) +
    geom_boxplot(
      outlier.shape = NA, width = 0.42, coef = 1.5,
      linewidth = 0.4, median.linewidth = 0.7, color = black, alpha = 0.88
    ) +
    scale_fill_manual(values = c(Sd = "#6BAED6", Nd = "#D6604D"), guide = "none") +
    scale_x_continuous(
      breaks = c(0.88, 2.28),
      labels = c("Synonymous", "Nonsynonymous"),
      limits = c(0.12, 3.05)
    ) +
    coord_cartesian(ylim = c(y_lo, y_hi), expand = FALSE) +
    annotate(
      "text", x = 3.00, y = y_hi * 0.98, hjust = 1, vjust = 1,
      size = txt_mm, color = black, family = base_family, lineheight = 1.08,
      label = paste0(
        n_pos, "/", nrow(pairs), " pairs have\nsynonymous changes\n",
        "median synonymous = ", sprintf("%.0f", median(sd_v)), "\n",
        "median nonsynonymous = ", sprintf("%.0f", median(nd_v))
      )
    ) +
    labs(x = NULL, y = "Pairwise substitutions\n(Nei–Gojobori)") +
    theme_fig2() +
    theme(
      plot.margin = margin(8, 4, 10, 4),
      axis.text.x = element_text(size = txt_pt, family = base_family, color = black)
    )
}

save_fig <- function(fig, stem, width, height) {
  out_pdf <- file.path(fig_dir, paste0(stem, ".pdf"))
  out_png <- file.path(fig_dir, paste0(stem, ".png"))
  if (isTRUE(capabilities("cairo"))) {
    ggsave(out_pdf, fig, width = width, height = height, device = cairo_pdf, bg = "white", limitsize = FALSE)
  } else {
    ggsave(out_pdf, fig, width = width, height = height, bg = "white", limitsize = FALSE)
  }
  ggsave(out_png, fig, width = width, height = height, dpi = 600, bg = "white", limitsize = FALSE)
  message("wrote ", out_png)
}

p_tree <- build_tree()
p_a <- ggdraw(p_tree) +
  draw_plot(build_ul_legend(), x = 0.008, y = 0.52, width = 0.34, height = 0.46)
p_b <- build_panel_b()
p_c <- build_panel_c()
  p_d <- plot_grid(
  NULL, build_panel_d(), NULL,
  nrow = 1, rel_widths = c(0.02, 0.96, 0.02)
)
right <- plot_grid(
  p_b, p_c, p_d,
  ncol = 1, rel_heights = c(0.96, 1.16, 0.96),
  labels = c("b", "c", "d"),
  label_size = lab_pt, label_fontface = "bold", label_fontfamily = base_family,
  label_x = 0.000, label_y = 1.0
)
page <- plot_grid(
  p_a, right,
  ncol = 2, rel_widths = c(2.0, 1.12),
  labels = c("a", ""),
  label_size = lab_pt, label_fontface = "bold", label_fontfamily = base_family,
  label_x = 0.002, label_y = 0.998
)
if (isTRUE(getOption("ebov.save_tree_page", TRUE))) {
  save_fig(page, "fig_tree_layers", 11.2, 10.2)
} else {
  message("tree page built; fig_tree_layers.* not overwritten")
}
message(sprintf(
  "rectangular xmax=%.4f tips=%s triangles=%s year_n=%s covar_n=%s",
  x_max, sum(meta$kind != "triangle"), sum(meta$kind == "triangle"),
  sum(is.finite(raw$year)), sum(raw$frac_551 > 0, na.rm = TRUE)
))

