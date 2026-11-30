# Figure 3 panel extraction helpers
#
# Sources the composite R script once while suppressing its whole-figure
# save, then exposes each panel object through a builder function. Each
# standalone panel script sources this module and saves only its panel.

# Resolve paths relative to this file so no server-specific absolute paths are
# hard-coded.  ``sys.frames()[[1]]$ofile`` gives the path of the sourced file.
source(file.path(dirname(sys.frames()[[1]]$ofile), "package_paths.R"), local = TRUE)
this_file <- normalizePath(sys.frames()[[1]]$ofile, winslash = "/")
this_dir <- dirname(this_file)

ORIG_SCRIPT <- .ebov_analysis_script(c("fig3", "plot_fig3_selected.R"))
Sys.setenv(
  EBOV_PACKAGE_ROOT = .ebov_package_root(),
  EBOV_LIB_DIR = dirname(ORIG_SCRIPT),
  EBOV_FIG_GROUP = "Fig3"
)
if (!nzchar(Sys.getenv("EBOV_FIG_DATA_DIR", unset = ""))) {
  Sys.setenv(EBOV_FIG_DATA_DIR = .ebov_data_dir("Fig3"))
}

.save_placeholder <- function(...) invisible(NULL)
.no_system2 <- function(...) 0L

# Helper to read a structure image and return an aspect ratio.
.ss_aspect <- function(path) {
  if (grepl("\\.svg$", path, ignore.case = TRUE)) {
    varna_prepare(path)$aspect
  } else {
    info <- magick::image_info(magick::image_read(path))
    info$width[[1]] / info$height[[1]]
  }
}

# Helper to turn one block + aligned track into a single-panel drawable object.
.build_structure_panel <- function(block, track) {
  if (is.null(track)) {
    stop("Track not available for panel ", block$letter)
  }

  # Heat/arc height sets the structure image height.
  grDevices::pdf(NULL, width = 8, height = 6)
  on.exit(grDevices::dev.off(), add = TRUE)

  slot_h <- vapply(track$grobs, function(g) {
    sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
  }, numeric(1))

  plus_aspect <- .ss_aspect(block$ss_plus)
  minus_aspect <- .ss_aspect(block$ss_minus)
  max_aspect <- max(plus_aspect, minus_aspect)

  heat_h <- slot_h[[3]]
  arc_h <- slot_h[[4]]
  struct_w <- max_aspect * heat_h
  gap_mm <- 2
  total_w <- track$width_mm + gap_mm + struct_w
  total_h <- sum(slot_h)

  kids <- list()

  # Stacked track grobs (feature, modules, heatmap, arc plot).
  y_cursor <- total_h
  for (i in seq_along(track$grobs)) {
    gh <- slot_h[[i]]
    y_cursor <- y_cursor - gh
    kids[[length(kids) + 1L]] <- grid::gTree(
      children = grid::gList(track$grobs[[i]]),
      vp = grid::viewport(
        x = grid::unit(0, "mm"),
        y = grid::unit(y_cursor, "mm"),
        width = grid::unit(track$width_mm, "mm"),
        height = grid::unit(gh, "mm"),
        just = c("left", "bottom")
      )
    )
  }

  # Letter label, placed to the left of the feature bar panel.
  feat <- track$grobs[[1]]
  panel_col <- feat$layout$l[feat$layout$name == "panel"]
  panel_row <- feat$layout$t[feat$layout$name == "panel"]
  bar_left <- if (panel_col > 1L) {
    sum(grid::convertWidth(feat$widths[seq_len(panel_col - 1L)], "mm", valueOnly = TRUE))
  } else {
    0
  }
  above_mm <- if (panel_row > 1L) {
    sum(grid::convertHeight(feat$heights[seq_len(panel_row - 1L)], "mm", valueOnly = TRUE))
  } else {
    0
  }
  bar_h <- grid::convertHeight(feat$heights[panel_row], "mm", valueOnly = TRUE)

  kids[[length(kids) + 1L]] <- grid::textGrob(
    block$letter,
    x = grid::unit(bar_left - 0.5, "mm"),
    y = grid::unit(total_h - above_mm - bar_h / 2, "mm"),
    just = c("right", "centre"),
    gp = grid::gpar(fontsize = 7, fontface = "bold", fontfamily = "Arial")
  )

  # Gene/coordinate header above the structure images.
  header_h <- sum(slot_h[1:2])
  kids[[length(kids) + 1L]] <- grid::textGrob(
    sprintf("%s\n%d-%d", block$gene, block$lo, block$hi),
    x = grid::unit(track$width_mm + 0.4, "mm"),
    y = grid::unit(total_h - header_h / 2, "mm"),
    just = c("left", "centre"),
    gp = grid::gpar(fontsize = 6.2, fontface = "bold", fontfamily = "Arial", lineheight = 0.92)
  )

  # Structure images (plus / minus) beside the heatmap / arc rows.
  add_struct <- function(path, aspect, y, h) {
    iw <- aspect * h
    if (grepl("\\.svg$", path, ignore.case = TRUE)) {
      grob <- varna_prepare(path)$grob
    } else {
      img <- magick::image_read(path)
      grob <- grid::rasterGrob(
        as.raster(tryCatch(magick::image_trim(img, fuzz = 4), error = function(e) img)),
        x = grid::unit(0, "npc"), y = grid::unit(0, "npc"),
        width = grid::unit(1, "npc"), height = grid::unit(1, "npc"),
        just = c("left", "bottom")
      )
    }
    grid::gTree(
      children = grid::gList(grob),
      vp = grid::viewport(
        x = grid::unit(track$width_mm + gap_mm, "mm"),
        y = grid::unit(y, "mm"),
        width = grid::unit(iw, "mm"),
        height = grid::unit(h, "mm"),
        just = c("left", "bottom")
      )
    )
  }

  heat_bottom <- total_h - sum(slot_h[1:3])
  arc_bottom <- total_h - sum(slot_h[1:4])
  kids[[length(kids) + 1L]] <- add_struct(block$ss_plus, plus_aspect, heat_bottom, heat_h)
  kids[[length(kids) + 1L]] <- add_struct(block$ss_minus, minus_aspect, arc_bottom, arc_h)

  panel_grob <- grid::gTree(
    children = do.call(grid::gList, kids),
    vp = grid::viewport(
      width = grid::unit(total_w, "mm"),
      height = grid::unit(total_h, "mm")
    )
  )

  p <- cowplot::ggdraw() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = "white", colour = NA)) +
    cowplot::draw_grob(panel_grob, x = 0, y = 0, width = 1, height = 1)

  attr(p, "width_mm") <- total_w
  attr(p, "height_mm") <- total_h
  p
}

source_fig3 <- function() {
  # Mask functions that would write whole-figure outputs or shell out.
  mask <- c("commandArgs", "save_pub", "save_selected", "save_drawn", "cairo_pdf", "pdf", "system2")
  old <- list()
  for (nm in mask) {
    if (exists(nm, envir = .GlobalEnv)) {
      old[[nm]] <- get(nm, envir = .GlobalEnv)
    }
  }

  # Make commandArgs report the composite script path so nested source()
  # calls resolve sibling scripts.
  assign("commandArgs", function(trailingOnly = FALSE) {
    if (isTRUE(trailingOnly)) {
      character(0)
    } else {
      c(paste0("--file=", ORIG_SCRIPT))
    }
  }, envir = .GlobalEnv)

  assign("save_pub", .save_placeholder, envir = .GlobalEnv)
  assign("save_selected", .save_placeholder, envir = .GlobalEnv)
  assign("save_drawn", .save_placeholder, envir = .GlobalEnv)
  assign("cairo_pdf", .save_placeholder, envir = .GlobalEnv)
  assign("pdf", .save_placeholder, envir = .GlobalEnv)
  assign("system2", .no_system2, envir = .GlobalEnv)

  # Read the original composite script and suppress its final whole-figure save.
  lines <- readLines(ORIG_SCRIPT, warn = FALSE)
  lines <- sub(
    '^save_selected\\("fig_ebov_fig3_selected"\\)$',
    'invisible(NULL)',
    lines
  )

  # Evaluate in the global environment so that the script's sourced modules
  # populate the same objects they would during a normal run.
  expr <- parse(text = lines, keep.source = FALSE)
  eval(expr, envir = .GlobalEnv)

  # Restore or remove masked functions.
  for (nm in mask) {
    if (nm %in% names(old)) {
      assign(nm, old[[nm]], envir = .GlobalEnv)
    } else if (exists(nm, envir = .GlobalEnv)) {
      rm(list = nm, envir = .GlobalEnv)
    }
  }

  # Collect the objects needed to build individual panels.
  obj_names <- c(
    "fig_a", "fig_b", "fig_c",
    "blocks", "bot_blocks",
    "tracks", "bot_tracks",
    "lead_block", "lead_track"
  )
  out <- list()
  for (nm in obj_names) {
    if (exists(nm, envir = .GlobalEnv)) {
      out[[nm]] <- get(nm, envir = .GlobalEnv)
    }
  }
  out
}

build_fig3a <- function() source_fig3()[["fig_a"]]
build_fig3b <- function() source_fig3()[["fig_b"]]
build_fig3c <- function() source_fig3()[["fig_c"]]

build_fig3d <- function() {
  env <- source_fig3()
  .build_structure_panel(env$lead_block, env$lead_track)
}

build_fig3e <- function() {
  env <- source_fig3()
  .build_structure_panel(env$blocks[["NP"]], env$tracks[["NP"]])
}

build_fig3f <- function() {
  env <- source_fig3()
  .build_structure_panel(env$blocks[["GP"]], env$tracks[["GP"]])
}

build_fig3g <- function() {
  env <- source_fig3()
  .build_structure_panel(env$blocks[["VP30"]], env$tracks[["VP30"]])
}

build_fig3h <- function() {
  env <- source_fig3()
  .build_structure_panel(env$blocks[["VP24"]], env$tracks[["VP24"]])
}

build_fig3i <- function() {
  env <- source_fig3()
  .build_structure_panel(env$blocks[["L"]], env$tracks[["L"]])
}

build_fig3j <- function() {
  env <- source_fig3()
  .build_structure_panel(env$bot_blocks[["R053"]], env$bot_tracks[["R053"]])
}

build_fig3k <- function() {
  env <- source_fig3()
  .build_structure_panel(env$bot_blocks[["R057"]], env$bot_tracks[["R057"]])
}

build_fig3l <- function() {
  env <- source_fig3()
  .build_structure_panel(env$bot_blocks[["R074"]], env$bot_tracks[["R074"]])
}
