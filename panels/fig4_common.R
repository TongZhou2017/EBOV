# Figure 4b / Figure 4c: paired-fraction panels from packaged tables.

source(file.path(dirname(sys.frames()[[1]]$ofile), "package_paths.R"), local = TRUE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggtext)
})

data_dir <- .ebov_data_dir("Fig4")
gene_means_path <- file.path(data_dir, "huh7_plus_utr_cds_gene_means.tsv")

genes <- c("NP", "VP35", "VP40", "GP", "VP30", "VP24", "L")
ink <- "#1F4E79"
cond_cols <- c("In vitro" = "#9A9A9A", "In vivo" = ink)

fmt_p <- function(p) {
  txt <- if (p >= 0.1) sprintf("%.2f", p) else sprintf("%.3f", p)
  paste0("*P* = ", txt)
}

p_label <- function(a, b) {
  fmt_p(wilcox.test(a, b, paired = TRUE, exact = TRUE)$p.value)
}

mean_ticks <- function(data, y, xcol) {
  agg <- aggregate(data[[y]], list(x = data[[xcol]]), mean)
  names(agg)[2] <- "mu"
  agg$xn <- as.numeric(agg$x)
  agg
}

theme_fig <- theme_classic(base_size = 7.2, base_family = "Arial") +
  theme(
    axis.line = element_line(linewidth = 0.3, colour = "black"),
    axis.ticks = element_line(linewidth = 0.3, colour = "black"),
    axis.text = element_text(colour = "black", size = 6.4),
    axis.title = element_text(size = 7),
    plot.tag = element_text(size = 9, face = "bold", family = "Arial"),
    plot.tag.position = c(0.01, 0.98),
    legend.position = "none",
    panel.grid = element_blank(),
    plot.margin = margin(6, 3, 2, 2),
    plot.title = element_blank()
  )

add_brackets <- function(p, brackets) {
  p +
    geom_segment(
      data = brackets,
      aes(x = x, xend = xend, y = y, yend = y),
      inherit.aes = FALSE, linewidth = 0.25
    ) +
    geom_segment(
      data = brackets,
      aes(x = x, xend = x, y = y - tip, yend = y),
      inherit.aes = FALSE, linewidth = 0.25
    ) +
    geom_segment(
      data = brackets,
      aes(x = xend, xend = xend, y = y - tip, yend = y),
      inherit.aes = FALSE, linewidth = 0.25
    ) +
    geom_richtext(
      data = brackets,
      aes(x = (x + xend) / 2, y = y + nudge, label = label),
      inherit.aes = FALSE, family = "Arial", size = 2.15, vjust = 0,
      fill = NA, label.colour = NA, label.padding = unit(0, "pt")
    )
}

.load_gene_means <- function() {
  if (!file.exists(gene_means_path)) {
    stop("Missing Fig 4 table: ", gene_means_path)
  }
  raw <- read.delim(gene_means_path, stringsAsFactors = FALSE)
  raw$gene <- factor(raw$gene, levels = genes)
  raw
}

transcript_paired <- function(raw) {
  parts <- split(raw, list(raw$gene, raw$cond), drop = TRUE)
  rows <- lapply(parts, function(d) {
    data.frame(
      gene = d$gene[1],
      cond = d$cond[1],
      n = sum(d$n),
      paired_frac = sum(d$paired_frac * d$n) / sum(d$n),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out$gene <- factor(out$gene, levels = genes)
  out$cond <- factor(out$cond, levels = c("vitro", "vivo"), labels = c("In vitro", "In vivo"))
  out
}

.polish_panel <- function(p) {
  if (is.null(p)) {
    return(p)
  }
  p +
    ggplot2::theme(
      plot.tag = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(8, 5, 5, 5, unit = "mm")
    )
}

build_fig4b <- function() {
  raw <- .load_gene_means()
  tr <- transcript_paired(raw)
  vitro <- tr[tr$cond == "In vitro", ]
  vivo <- tr[tr$cond == "In vivo", ]
  vitro <- vitro[order(vitro$gene), ]
  vivo <- vivo[order(vivo$gene), ]
  br <- data.frame(
    x = 1, xend = 2, y = 0.43, tip = 0.012, nudge = 0.003,
    label = p_label(vivo$paired_frac, vitro$paired_frac)
  )
  ticks <- mean_ticks(tr, "paired_frac", "cond")
  p <- ggplot(tr, aes(cond, paired_frac, group = gene)) +
    geom_line(colour = "#C8C8C8", linewidth = 0.28) +
    geom_point(aes(colour = cond), size = 1.15) +
    geom_segment(
      data = ticks,
      aes(x = xn - 0.16, xend = xn + 0.16, y = mu, yend = mu),
      inherit.aes = FALSE, linewidth = 0.5, colour = "black"
    ) +
    scale_colour_manual(values = cond_cols) +
    scale_x_discrete(
      labels = c("In vitro" = "*in vitro*", "In vivo" = "*in vivo*"),
      expand = expansion(add = 0.45)
    ) +
    coord_cartesian(ylim = c(0.24, 0.48), clip = "off") +
    labs(tag = "b", x = NULL, y = "Paired fraction") +
    theme_fig +
    theme(aspect.ratio = 308 / 250) +
    theme(axis.text.x = element_markdown(size = 6, colour = "black", family = "Arial"))
  .polish_panel(add_brackets(p, br))
}

build_fig4c <- function() {
  raw <- .load_gene_means()
  vivo <- raw[raw$cond == "vivo", ]
  vivo$region <- factor(
    vivo$region,
    levels = c("5UTR", "CDS", "3UTR"),
    labels = c("5\u2032UTR", "CDS", "3\u2032UTR")
  )
  vivo$gene <- factor(vivo$gene, levels = genes)
  one <- function(left, right) {
    a <- vivo[vivo$region == left, ]
    b <- vivo[vivo$region == right, ]
    a <- a[order(a$gene), ]
    b <- b[order(b$gene), ]
    p_label(a$paired_frac, b$paired_frac)
  }
  labs_p <- c(one("5\u2032UTR", "CDS"), one("CDS", "3\u2032UTR"))
  br <- data.frame(
    x = c(1, 2), xend = c(2, 3),
    y = c(0.58, 0.66), tip = 0.012, nudge = 0.004,
    label = labs_p
  )
  ticks <- mean_ticks(vivo, "paired_frac", "region")
  p <- ggplot(vivo, aes(region, paired_frac, group = gene)) +
    geom_line(colour = "#C8C8C8", linewidth = 0.28) +
    geom_point(colour = ink, size = 1.15) +
    geom_segment(
      data = ticks,
      aes(x = xn - 0.16, xend = xn + 0.16, y = mu, yend = mu),
      inherit.aes = FALSE, linewidth = 0.5, colour = "black"
    ) +
    scale_x_discrete(expand = expansion(add = 0.42)) +
    coord_cartesian(ylim = c(0.08, 0.74), clip = "off") +
    labs(tag = "c", x = NULL, y = "Paired fraction") +
    theme_fig +
    theme(aspect.ratio = 373 / 274) +
    theme(axis.text.x = element_text(size = 5, margin = margin(t = 1)))
  .polish_panel(add_brackets(p, br))
}
