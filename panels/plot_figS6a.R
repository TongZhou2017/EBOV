#!/usr/bin/env Rscript
# Figure S6a: MST dose-response curves with in-panel 2D structures.

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(gridExtra)
})

HAS_PNG <- requireNamespace("png", quietly = TRUE)
if (!HAS_PNG) message("png package is not installed; curves will be drawn without structures. install.packages('png')")



# ==============================================================================
# 1. Constants and style
# ==============================================================================

TEAL_COLOR <- "#1F7A5C"

# Figure size: ~150 mm live area.
FIG_W_MM <- 150
FIG_H_MM <- 114
MM2IN    <- function(x) x / 25.4
# ggplot2 geom_text/annotate size is mm; theme text size is pt.
PT2MM    <- function(pt) pt * 25.4 / 72.27

FONT_SIZE_BASE       <- 5     # tick labels, pt
FONT_SIZE_AXIS_TITLE <- 5     # axis titles, pt
FONT_ANNOT_CAS       <- 5     # in-panel name/CAS / Kd text, pt
FONT_ANNOT_CAS_MIN   <- 4.2   # minimum annotation size, pt
TEXT_AVAIL_MM        <- 29.0  # usable in-panel text width, mm
FONT_SIZE_MAIN_TITLE <- 6     # top title, pt

# Line-width conversion
# ggplot2 element_line/element_rect size is mm, but it is converted to
# grid lwd (1/96 in), so the drawn width is size * (72.27/96) = size*0.7528 mm.
# panel.border is centered on the panel edge, so the outer half is clipped.
# To get a visible 0.5 pt border, convert size as below rather than PT2MM(0.5).
PT_PER_MM      <- 72 / 25.4          # 1 pt = 0.3528 mm
BORDER_PT      <- 0.5                # target visible line width, 0.5 pt
GG_LINE_FACTOR <- 72.27 / 96         # ggplot2 size (mm) -> drawn mm
TICK_SIZE      <- BORDER_PT / PT_PER_MM / GG_LINE_FACTOR          # ticks
BORDER_SIZE_VAL <- BORDER_PT / PT_PER_MM / GG_LINE_FACTOR * 2     # panel border (outer half clipped)

CURVE_SIZE_VAL  <- 0.35      # fitted curve width, mm
POINT_SIZE_VAL  <- 0.65      # point size, mm

FONT_FAMILY <- "sans"
if (capabilities("cairo")) {
  af <- suppressWarnings(system("fc-match -f '%{family}' Arial 2>/dev/null", intern = TRUE))
  if (length(af) == 1 && grepl("Arial", af, fixed = TRUE)) FONT_FAMILY <- "Arial"
}

# All panels use a black frame.
ANTIVIRAL_COLOR <- "red"
ANTIVIRAL_CAS <- character(0)

# Shared axis range (all seven compounds, 7.63E-10 to 2.5E-05).
X_MIN <- 3e-10
X_MAX <- 8e-5
X_BREAKS <- c(1e-9, 1e-8, 1e-7, 1e-6, 1e-5)

Y_MIN <- -0.70   # Some points reach -0.58; keep lower padding.
# Leave a structure band at the top of the y axis: some molecules such as Dihydroresveratrol
# have points at 0.9-1.3 in the low-dose region that would overlap the structure.
Y_MAX <- 1.85
Y_BREAKS <- seq(-0.5, 1.5, 0.5)

N_COLS_TARGET <- as.integer(Sys.getenv("MST_NCOL", "4"))   # columns (4 = published layout)

# Structure placement inside each panel
# Structures are top-left aligned: left edge on the panel, top just below CAS/Kd text,
# sized from the molecule (structures.tsv mm_per_px, mm).
# Structures sit at the left of the panel, just below the annotation text.
# They occupy the low-dose region above the data band.
STRUCT_XN    <- 0.03    # structure left edge, panel npc
# Structures are drawn at a shared bond length; oversized drawings are
# scaled down so they do not overlap the curve.
STRUCT_MAX_H_MM <- 10.0   # max structure height, mm
STRUCT_MAX_W_MM <- 16.0   # max structure width, mm
TEXT_NPC_X   <- 0.03    # text left edge, panel npc
TEXT_NPC_Y   <- 0.985   # first text line, panel npc
LINE_NPC     <- 0.070   # CAS / Kd line spacing, panel npc

# Two layouts: one text line (CAS) vs two lines (CAS + Kd).
# The extra Kd line needs a higher y-axis so the structure does not overlap the curve.
LAYOUT_MAIN <- list(ymax = 1.85, struct_top = 0.885, kd = FALSE)   # 150 mm figure
LAYOUT_A4   <- list(ymax = 2.05, struct_top = 0.845, kd = TRUE)    # A4 figure

# npc <-> data coordinates
NPC2X <- function(p) X_MIN * 10^(p * log10(X_MAX / X_MIN))
NPC2Y <- function(p) Y_MIN + p * (Y_MAX - Y_MIN)

# ==============================================================================
# 2. Core functions
# ==============================================================================

# Quadratic binding equation (same form as the MST fit).
calculate_fraction_bound <- function(c_ligand, kd, c_target) {
  term1 <- c_ligand + c_target + kd
  term2 <- sqrt(term1^2 - 4 * c_ligand * c_target)
  return(((term1 - term2) / 2) / c_target)
}

# Scientific notation (Python-like 1.0E-8).
custom_scientific_format <- function(x, digits = 1) {
  sapply(x, function(val) {
    if (is.na(val)) return("NA")
    if (val == 0) return("0")
    e <- floor(log10(abs(val)))
    sprintf(paste0("%.", digits, "fE%+d"), val / 10^e, e)
  })
}

# Place an image inside the panel
# ggplot2 annotation_custom() on a log10 axis treats data values as already transformed,
# so the structure would be drawn off-panel. A custom Geom places the image in the panel viewport
# with npc position and absolute inch size, independent of the axis scale.
GeomPanelImg <- ggproto("GeomPanelImg", Geom,
  required_aes = character(0),
  default_aes  = aes(),
  draw_panel   = function(data, panel_params, coord, grob) grob,
  draw_key     = function(...) nullGrob()
)

panel_image <- function(grob) {
  layer(geom = GeomPanelImg, data = data.frame(x = 0), mapping = aes(),
        stat = StatIdentity, position = PositionIdentity, inherit.aes = FALSE,
        show.legend = FALSE, params = list(grob = grob))
}

# Structure grob: npc top-left placement + absolute physical size.
structure_grob <- function(img, w_mm, h_mm, top_npc) {
  gTree(children = gList(
    rasterGrob(img, interpolate = TRUE,
               x = unit(STRUCT_XN, "npc"), y = unit(top_npc, "npc"),
               just = c("left", "top"),
               width = unit(w_mm, "mm"), height = unit(h_mm, "mm"))
  ))
}

# In-panel annotation: name(cas:xxx)
annot_label <- function(name, cas_no) {
  nm <- if (is.null(name) || length(name) == 0 || is.na(name)) "" else as.character(name)
  sprintf("%s(cas:%s)", nm, cas_no)
}

# Annotation text width, mm
# "name(cas:xxx)" must stay inside the panel so it does not overlap the next y-axis.
# Measure width with grid font metrics (a device must already be open), then choose one annotation size.
text_width_mm <- function(label, fs) {
  convertWidth(grobWidth(textGrob(label, gp = gpar(fontsize = fs, family = FONT_FAMILY))),
               "mm", valueOnly = TRUE)
}

# Shared annotation size: start at FONT_ANNOT_CAS, scale down to FONT_ANNOT_CAS_MIN if needed.
.annot_fs_reported <- FALSE
fit_annot_fs <- function(labels) {
  w <- tryCatch(vapply(labels, text_width_mm, numeric(1), fs = FONT_ANNOT_CAS),
                error = function(e) NULL)
  if (is.null(w) || length(w) == 0 || anyNA(w) || max(w) <= 0) return(FONT_ANNOT_CAS)
  fs <- FONT_ANNOT_CAS * TEXT_AVAIL_MM / max(w)
  fs <- max(min(FONT_ANNOT_CAS, fs), FONT_ANNOT_CAS_MIN)
  if (!.annot_fs_reported) {
    message(sprintf("   longest annotation %.1f mm (available %.1f mm) -> annotation size %.2f pt",
                    max(w), TEXT_AVAIL_MM, fs))
    .annot_fs_reported <<- TRUE
  }
  fs
}

# One compound panel
plot_single_curve <- function(df, kd, target, cas_no,
                              struct = NULL, show_y_title = TRUE,
                              ymax = LAYOUT_MAIN$ymax,
                              struct_top = LAYOUT_MAIN$struct_top,
                              show_kd = FALSE,
                              annot = NULL,                 # "name(cas:xxx)"
                              annot_fs = FONT_ANNOT_CAS) {
  min_dose <- min(df$Dose, na.rm = TRUE)
  max_dose <- max(df$Dose, na.rm = TRUE)
  x_fit <- 10^seq(log10(min_dose) - 0.4, log10(max_dose) + 0.4, length.out = 300)
  fit_df <- data.frame(x = x_fit, y = calculate_fraction_bound(x_fit, kd, target))

  x_txt <- NPC2X(TEXT_NPC_X)
  y_txt <- function(npc) Y_MIN + npc * (ymax - Y_MIN)
  if (is.null(annot)) annot <- annot_label(NULL, cas_no)
  # Known antiviral molecules get a red border.
  is_antiviral <- cas_no %in% ANTIVIRAL_CAS
  box_col <- if (is_antiviral) ANTIVIRAL_COLOR else "black"
  p <- ggplot()
  # Structure sits behind points and the fitted curve.
  if (!is.null(struct)) {
    p <- p + panel_image(structure_grob(struct$img, struct$w_mm, struct$h_mm, struct_top))
  }
  p <- p +
    geom_line(data = fit_df, aes(x = x, y = y),
              color = TEAL_COLOR, size = CURVE_SIZE_VAL) +
    geom_point(data = df, aes(x = Dose, y = Response),
               color = TEAL_COLOR, size = POINT_SIZE_VAL) +
    scale_x_log10(breaks = X_BREAKS, labels = custom_scientific_format,
                  limits = c(X_MIN, X_MAX), expand = c(0, 0)) +
    scale_y_continuous(breaks = Y_BREAKS, limits = c(Y_MIN, ymax),
                       labels = function(x) sprintf("%.1f", x), expand = c(0, 0)) +
    # Keep the y-axis title on every panel (transparent if not first column) so columns share width.
    labs(x = NULL, y = "Fraction Bound [-]") +
    annotate("text", x = x_txt, y = y_txt(TEXT_NPC_Y), label = annot,
             hjust = 0, vjust = 1, size = PT2MM(annot_fs),
             family = FONT_FAMILY, fontface = "plain") +
    { if (show_kd) annotate("text", x = x_txt, y = y_txt(TEXT_NPC_Y - LINE_NPC),
                            label = paste0("Kd = ", custom_scientific_format(kd, 2), " M"),
                            hjust = 0, vjust = 1, size = PT2MM(annot_fs),
                            family = FONT_FAMILY, fontface = "plain") } +
    theme_classic(base_size = FONT_SIZE_BASE, base_family = FONT_FAMILY) +
    theme(
      # theme_classic draws axis.line on the left/bottom only; it overlaps panel.border
      # and would double the left/bottom stroke. Drop axis.line so
      # all four edges come from panel.border only.
      axis.line    = element_blank(),
      axis.ticks   = element_line(color = "black", size = TICK_SIZE),
      axis.ticks.length = unit(-0.075, "cm"),
      axis.text.x  = element_text(angle = 45, hjust = 1, margin = margin(t = 2.5)),
      axis.text.y  = element_text(margin = margin(r = 1.8)),
      axis.title   = element_text(face = "plain", size = FONT_SIZE_AXIS_TITLE),
      axis.title.y = element_text(colour = if (show_y_title) "black" else NA),
      panel.border = element_rect(color = box_col, fill = NA, size = BORDER_SIZE_VAL),
      plot.margin  = margin(2, 2, 2, 2)
    )

  p
}

# ==============================================================================
# 3. Read data
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)

# Environment variables are injected by the EBOV runner; fall back to the
# packaged data directory and the per-panel output directory (relative to
# the panels/ directory so the script can also be run directly).
DATA_DIR <- Sys.getenv("EBOV_FIG_DATA_DIR",
                       Sys.getenv("EBOV_DATA_DIR", "../data/FigS6"))
OUT_DIR <- Sys.getenv("EBOV_FIG_OUTPUT_DIR",
                      Sys.getenv("EBOV_OUTPUT_DIR", "../outputs/FigS6a"))

if (length(args) >= 1) DATA_DIR <- args[1]
if (length(args) >= 2) OUT_DIR <- args[2]

DATA_DIR <- normalizePath(DATA_DIR, winslash = "/", mustWork = FALSE)
OUT_DIR <- normalizePath(OUT_DIR, winslash = "/", mustWork = FALSE)
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Structures and dose-response data are looked up in the data directory.
setwd(DATA_DIR)
data_file <- "mst_data.tsv"
struct_file <- "structures.tsv"

if (!file.exists(data_file)) stop("data file not found: ", file.path(DATA_DIR, data_file))

raw <- read.delim(data_file, sep = "\t", header = TRUE,
                  stringsAsFactors = FALSE, check.names = FALSE)
need <- c("compound_title", "kd", "target_conc", "dose", "response")
miss <- setdiff(need, colnames(raw))
if (length(miss) > 0) stop("data table is missing columns: ", paste(miss, collapse = ", "))

struct_tbl <- NULL
if (file.exists(struct_file)) {
  struct_tbl <- read.delim(struct_file, sep = "\t", header = TRUE,
                           stringsAsFactors = FALSE, check.names = FALSE)
  mm_per_px <- if ("mm_per_px" %in% colnames(struct_tbl)) struct_tbl$mm_per_px else 1.25 / 70
  struct_tbl$w_mm <- struct_tbl$px_w * mm_per_px
  struct_tbl$h_mm <- struct_tbl$px_h * mm_per_px
  scale_f <- pmin(1, STRUCT_MAX_H_MM / struct_tbl$h_mm, STRUCT_MAX_W_MM / struct_tbl$w_mm)
  struct_tbl$w_mm <- struct_tbl$w_mm * scale_f
  struct_tbl$h_mm <- struct_tbl$h_mm * scale_f
} else {
  message("structures table not found: ", struct_file, "; drawing curves only.")
}

compounds <- unique(raw$compound_title)
n_plots_actual <- length(compounds)
n_rows_needed  <- ceiling(n_plots_actual / N_COLS_TARGET)
total_slots    <- N_COLS_TARGET * n_rows_needed

# 4. Draw
# ==============================================================================

message("drawing figure...")
main_title <- sprintf("MST Binding Curves (%d compounds)", n_plots_actual)

# Per-compound display: name / CAS / structure (parsed once).
# Prefer structures.tsv display_name; fall back to compound_title.
compound_meta <- lapply(compounds, function(key) {
  cas <- "-"; nm <- key; struct <- NULL
  if (!is.null(struct_tbl)) {
    hit <- which(struct_tbl$key == key)
    if (length(hit) > 0) {
      hit <- hit[1]
      cas <- struct_tbl$cas[hit]
      if ("display_name" %in% colnames(struct_tbl) &&
          !is.na(struct_tbl$display_name[hit]) && nzchar(struct_tbl$display_name[hit])) {
        nm <- struct_tbl$display_name[hit]
      }
      png_file <- struct_tbl$png[hit]
      if (HAS_PNG && file.exists(png_file)) {
        struct <- list(img = png::readPNG(png_file),
                       w_mm = struct_tbl$w_mm[hit], h_mm = struct_tbl$h_mm[hit])
      } else if (!file.exists(png_file)) {
        message("   missing structure file: ", png_file)
      }
    }
  }
  list(name = nm, cas = cas, struct = struct, label = annot_label(nm, cas))
})

# Build the montage for a layout (y max / structure top / Kd on or off).
# title = FALSE hides the top title but keeps the same height so panel positions match.
build <- function(layout, title = TRUE) {
  annot_fs <- fit_annot_fs(vapply(compound_meta, function(m) m$label, character(1)))
  plot_list <- list()
  for (i in seq_along(compounds)) {
    key <- compounds[i]
    m   <- compound_meta[[i]]
    sub <- raw[raw$compound_title == key, , drop = FALSE]
    kd  <- as.numeric(sub$kd[1])
    tc  <- as.numeric(sub$target_conc[1])
    df  <- data.frame(Dose = as.numeric(sub$dose), Response = as.numeric(sub$response))

    plot_list[[i]] <- plot_single_curve(df, kd, tc, m$cas, m$struct,
                                        show_y_title = (i %% N_COLS_TARGET == 1),
                                        ymax = layout$ymax,
                                        struct_top = layout$struct_top,
                                        show_kd = layout$kd,
                                        annot = m$label, annot_fs = annot_fs)
  }
  if (n_plots_actual < total_slots) {
    for (i in (n_plots_actual + 1):total_slots) plot_list[[i]] <- ggplot() + theme_void()
  }
  gridExtra::arrangeGrob(
    grobs = plot_list, ncol = N_COLS_TARGET, nrow = n_rows_needed,
    top = textGrob(main_title, gp = gpar(fontsize = FONT_SIZE_MAIN_TITLE,
                                         fontface = "plain", fontfamily = FONT_FAMILY,
                                         col = if (title) "black" else NA)),
    bottom = textGrob("Ligand Concentration [M]",
                      gp = gpar(fontsize = FONT_SIZE_AXIS_TITLE, fontface = "plain",
                                fontfamily = FONT_FAMILY))
  )
}

# ==============================================================================
# 5. Save Figure S6a
# ==============================================================================

message("drawing figure...")

ROW_PITCH_MM <- 35.35
FIG_H_MM <- round(114 - (3 - n_rows_needed) * ROW_PITCH_MM, 1)
message(sprintf("   layout: %d rows x %d columns, canvas %.0f x %.1f mm",
                n_rows_needed, N_COLS_TARGET, FIG_W_MM, FIG_H_MM))

annot_fs <- fit_annot_fs(vapply(compound_meta, function(m) m$label, character(1)))

plot_list <- list()
for (i in seq_along(compounds)) {
  key <- compounds[i]
  m   <- compound_meta[[i]]
  sub <- raw[raw$compound_title == key, , drop = FALSE]
  kd  <- as.numeric(sub$kd[1])
  tc  <- as.numeric(sub$target_conc[1])
  df  <- data.frame(Dose = as.numeric(sub$dose), Response = as.numeric(sub$response))

  plot_list[[i]] <- plot_single_curve(df, kd, tc, m$cas, m$struct,
                                      show_y_title = (i %% N_COLS_TARGET == 1),
                                      ymax = LAYOUT_A4$ymax,
                                      struct_top = LAYOUT_A4$struct_top,
                                      show_kd = LAYOUT_A4$kd,
                                      annot = m$label, annot_fs = annot_fs)
}
if (n_plots_actual < total_slots) {
  for (i in (n_plots_actual + 1):total_slots) plot_list[[i]] <- ggplot() + theme_void()
}

panel_grob <- gridExtra::arrangeGrob(
  grobs = plot_list, ncol = N_COLS_TARGET, nrow = n_rows_needed,
  top = textGrob("", gp = gpar(fontsize = FONT_SIZE_MAIN_TITLE, col = NA)),
  bottom = textGrob("Ligand Concentration [M]",
                    gp = gpar(fontsize = FONT_SIZE_AXIS_TITLE, fontface = "plain",
                              fontfamily = FONT_FAMILY))
)

output_pdf <- file.path(OUT_DIR, "fig_ebov_figs6a.pdf")
output_png <- file.path(OUT_DIR, "fig_ebov_figs6a.png")

cairo_pdf(output_pdf, width = MM2IN(FIG_W_MM), height = MM2IN(FIG_H_MM))
grid.draw(panel_grob)
dev.off()
message("PDF saved: ", output_pdf)

png(output_png, width = MM2IN(FIG_W_MM), height = MM2IN(FIG_H_MM),
    units = "in", res = 600, type = "cairo")
grid.draw(panel_grob)
dev.off()
message("PNG saved: ", output_png)

