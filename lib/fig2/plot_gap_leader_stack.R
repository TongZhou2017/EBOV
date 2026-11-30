#!/usr/bin/env Rscript
# Stacked mRNA/cRNA bars: in vivo intergenic gap only.
# Huh7.5.1 and Vero E6, one bar each.
# English labels. Does not overwrite fig_mrna_crna_fraction.

source(file.path(Sys.getenv("EBOV_LIB_DIR", dirname(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]))), "roots.R"), local = FALSE)
suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggtext)
  library(ragg)
})

tab <- file.path(.ebov_data_here, "tables/mrna_crna_fraction_by_dataset.tsv")
figs <- file.path(.ebov_data_here, "figs")
dir.create(figs, showWarnings = FALSE, recursive = TRUE)

base_family <- if ("Arial" %in% tryCatch(extrafont::fonts(), error = function(e) character())) {
  "Arial"
} else {
  "sans"
}

plus <- read_tsv(tab, show_col_types = FALSE) %>%
  filter(.data$strand == "plus") %>%
  mutate(
    cell = factor(
      if_else(grepl("^huh7", .data$dataset), "Huh7.5.1", "Vero E6"),
      levels = c("Huh7.5.1", "Vero E6")
    ),
    condition = factor(
      if_else(grepl("_vivo_", .data$dataset), "in vivo", "in vitro"),
      levels = c("in vivo", "in vitro")
    ),
    # Depth ratio versus the unweighted CDS mean. Do not cap at 1:
    # Vero trailer depth exceeds CDS, so the mixture fraction is undefined.
    gap = as.numeric(.data$frac_full_length),
    leader = as.numeric(.data$mean_leader) / as.numeric(.data$mean_cds_interior),
    trailer = as.numeric(.data$mean_trailer) / as.numeric(.data$mean_cds_interior)
  ) %>%
  select("cell", "condition", "leader", "gap", "trailer") %>%
  pivot_longer(c("leader", "gap", "trailer"), names_to = "method", values_to = "cRNA") %>%
  mutate(
    method = factor(
      .data$method,
      levels = c("leader", "gap", "trailer"),
      labels = c("Leader", "Intergenic", "Trailer")
    ),
    library = factor(
      paste0(.data$cell, "<br><i>", .data$condition, "</i>"),
      levels = c(
        "Huh7.5.1<br><i>in vivo</i>",
        "Huh7.5.1<br><i>in vitro</i>",
        "Vero E6<br><i>in vivo</i>",
        "Vero E6<br><i>in vitro</i>"
      )
    ),
    mRNA = if_else(.data$cRNA <= 1, 1 - .data$cRNA, NA_real_)
  ) %>%
  filter(.data$condition == "in vivo", .data$method == "Intergenic") %>%
  mutate(library = droplevels(.data$library))

long <- plus %>%
  filter(.data$cRNA <= 1) %>%
  select("cell", "mRNA", "cRNA") %>%
  pivot_longer(c("mRNA", "cRNA"), names_to = "species", values_to = "fraction") %>%
  mutate(
    species = factor(.data$species, levels = c("mRNA", "cRNA")),
    percent = 100 * .data$fraction
  )

crna_lab <- plus %>%
  filter(.data$cRNA <= 1) %>%
  mutate(
    label = sprintf("%.1f", 100 * .data$cRNA),
    lab_y = 100 * .data$cRNA,
    lab_vjust = -0.25,
    lab_hjust = 0.5,
    lab_colour = "white"
  )

# Ratio > 1 is not a composition. Label trailer/CDS instead of painting 100% cRNA.
exceed_lab <- plus %>%
  filter(.data$cRNA > 1) %>%
  mutate(
    label = sprintf("%.2fx", .data$cRNA),
    lab_y = 50,
    lab_vjust = 0.5,
    lab_hjust = 0.5,
    lab_colour = "#222222"
  )

p <- ggplot(long, aes(x = .data$cell, y = .data$percent, fill = .data$species)) +
  geom_col(width = 0.50, colour = NA) +
  geom_text(
    data = crna_lab,
    aes(
      x = .data$cell,
      y = .data$lab_y,
      label = .data$label,
      vjust = .data$lab_vjust,
      hjust = .data$lab_hjust,
      colour = .data$lab_colour
    ),
    inherit.aes = FALSE,
    size = 1.35,
    family = base_family
  ) +
  geom_text(
    data = exceed_lab,
    aes(
      x = .data$cell,
      y = .data$lab_y,
      label = .data$label,
      vjust = .data$lab_vjust,
      hjust = .data$lab_hjust,
      colour = .data$lab_colour
    ),
    inherit.aes = FALSE,
    size = 1.35,
    family = base_family
  ) +
  scale_colour_identity() +
  scale_fill_manual(
    values = c(mRNA = "#C23B32", cRNA = "#2F6DB3"),
    name = "RNA species"
  ) +
  scale_x_discrete(expand = expansion(add = 0.55)) +
  scale_y_continuous(
    breaks = c(0, 50, 100),
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(ylim = c(0, 100), clip = "off") +
  labs(x = NULL, y = "RNA (%)") +
  theme_classic(base_size = 6, base_family = base_family) +
  theme(
    axis.line = element_line(linewidth = 0.3, colour = "#222222"),
    axis.ticks = element_line(linewidth = 0.3, colour = "#222222"),
    axis.ticks.length = unit(0.6, "mm"),
    axis.text.y = element_text(size = 5, colour = "#222222"),
    axis.text.x = element_text(
      size = 4.2, colour = "#222222", angle = 0, hjust = 0.5, vjust = 1
    ),
    axis.title.y = element_text(size = 5.5, colour = "#222222"),
    legend.position = "right",
    legend.title = element_text(size = 5, colour = "#222222"),
    legend.text = element_text(size = 5),
    legend.key.size = unit(2.0, "mm"),
    legend.spacing.y = unit(0.2, "mm"),
    legend.margin = margin(0, 0, 0, -1),
    plot.margin = margin(1.6, 0.6, 0.4, 0.4, unit = "mm")
  )

stem <- file.path(figs, "fig_mrna_crna_gap_leader_stack")
# Two in vivo bars instead of four libraries x three estimators.
# Keep the y-axis and legend; shrink the panel with the bar count.
# Axis is tightened with the half-width bars, with a small gap between cell-line labels.
w_in <- 33.4 / 25.4
# No facet strips. Top margin clears the 100 tick. Bar panel stays 30% of 30.2 mm.
h_in <- (2.8 + 3.2 + 30.2 * 0.30) / 25.4
svglite::svglite(paste0(stem, ".svg"), width = w_in, height = h_in, bg = "white")
print(p)
dev.off()
grDevices::cairo_pdf(paste0(stem, ".pdf"), width = w_in, height = h_in, family = base_family)
print(p)
dev.off()
ragg::agg_png(paste0(stem, ".png"), width = w_in, height = h_in, units = "in", res = 600, background = "white")
print(p)
dev.off()
message("Wrote ", stem)
