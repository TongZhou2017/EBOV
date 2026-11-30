# Common helpers for standalone panel scripts

save_panel <- function(plot, path, width = 7, height = 7, dpi = 300, ...) {
  options(ragg.max_dim = max(200000, getOption("ragg.max_dim", 50000)))
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required to save panels")
  }
  # Use ragg for high-quality anti-aliased PNG output when available; otherwise
  # fall back to the default ggplot2 device.
  if (requireNamespace("ragg", quietly = TRUE) && grepl("\\.png$", path, ignore.case = TRUE)) {
    # ragg does not accept ggsave-specific arguments like limitsize.
    extra <- list(...)
    extra$limitsize <- NULL
    ragg::agg_png(filename = path, width = width, height = height, units = "in", res = dpi, background = "white")
    print(plot)
    grDevices::dev.off()
    invisible(path)
  } else {
    ggplot2::ggsave(filename = path, plot = plot, width = width, height = height, dpi = dpi, bg = "white", ...)
    invisible(path)
  }
}
