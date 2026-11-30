# Figure S4 panel extraction helpers
#
# Sources the phylogeny composite script once while suppressing its
# whole-figure saves, then exposes each panel object through a builder
# function.  Each standalone panel script sources this module and saves only
# its panel.

# Resolve paths relative to this file so no server-specific absolute paths are
# hard-coded.  ``sys.frames()[[1]]$ofile`` gives the path of the sourced file.
source(file.path(dirname(sys.frames()[[1]]$ofile), "package_paths.R"), local = TRUE)
this_file <- normalizePath(sys.frames()[[1]]$ofile, winslash = "/")
this_dir <- dirname(this_file)

ORIG_SCRIPT <- .ebov_analysis_script(c("figs4", "plot_figs4.R"))
fig_data <- .ebov_data_dir("FigS4")
Sys.setenv(
  EBOV_PACKAGE_ROOT = .ebov_package_root(),
  EBOV_LIB_DIR = dirname(ORIG_SCRIPT),
  EBOV_FIG_GROUP = "FigS4"
)
if (!nzchar(Sys.getenv("EBOV_FIG_DATA_DIR", unset = ""))) {
  Sys.setenv(EBOV_FIG_DATA_DIR = fig_data)
}

.save_placeholder <- function(...) invisible(NULL)
.no_system2 <- function(...) 0L

.mask_ns <- function(pkg, fun, replacement) {
  ns <- asNamespace(pkg)
  if (!exists(fun, envir = ns, inherits = FALSE)) {
    return(NULL)
  }
  locked <- FALSE
  if (bindingIsLocked(fun, ns)) {
    unlockBinding(fun, ns)
    locked <- TRUE
  }
  old <- get(fun, envir = ns, inherits = FALSE)
  assign(fun, replacement, envir = ns)
  if (locked) {
    lockBinding(fun, ns)
  }
  old
}

.mask_restore <- function(pkg, fun, old) {
  ns <- asNamespace(pkg)
  locked <- FALSE
  if (bindingIsLocked(fun, ns)) {
    unlockBinding(fun, ns)
    locked <- TRUE
  }
  assign(fun, old, envir = ns)
  if (locked) {
    lockBinding(fun, ns)
  }
}

source_figs4_composite <- function() {
  if (!requireNamespace("svglite", quietly = TRUE)) {
    stop("svglite is required to source the original Figure S4 script")
  }

  # The composite writes an intermediate SVG here and then checks that it
  # exists.  If it is missing, create a dummy so the check passes while svglite
  # output is suppressed.
  tree_svg <- file.path(fig_data, "artifacts/tree_layers.svg")
  created_dummy <- FALSE
  if (!file.exists(tree_svg)) {
    dummy <- c(
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<svg xmlns="http://www.w3.org/2000/svg" width="1in" height="1in"></svg>',
      paste(rep("<!-- dummy -->", 200), collapse = "\n")
    )
    dir.create(dirname(tree_svg), showWarnings = FALSE, recursive = TRUE)
    writeLines(dummy, tree_svg)
    created_dummy <- TRUE
  }

  # Suppress svglite output from the composite script.
  old_svglite <- .mask_ns("svglite", "svglite", .save_placeholder)

  # Redirect the tree helper's data root via commandArgs.
  data_root <- Sys.getenv("EBOV_DATA_DIR", fig_data)
  old_global <- list()
  mask_global <- c("system2", "commandArgs")
  for (nm in mask_global) {
    if (exists(nm, envir = .GlobalEnv)) {
      old_global[[nm]] <- get(nm, envir = .GlobalEnv)
    }
  }
  assign("system2", .no_system2, envir = .GlobalEnv)
  assign("commandArgs", function(trailingOnly = TRUE) {
    if (isTRUE(trailingOnly)) c(data_root) else base::commandArgs(trailingOnly = FALSE)
  }, envir = .GlobalEnv)

  # Suppress the tree module's own figure saves.
  old_opt <- options(ebov.save_tree_page = FALSE)

  # Open a throw-away PDF device so print(page) has a canvas even though the
  # composite's svglite device is suppressed.
  dummy_pdf <- tempfile()
  dummy_dev <- grDevices::dev.cur()
  grDevices::pdf(dummy_pdf)
  dummy_dev <- grDevices::dev.cur()

  source(ORIG_SCRIPT, local = FALSE)

  # Close and remove the throw-away device.
  if (grDevices::dev.cur() == dummy_dev) {
    grDevices::dev.off()
  }
  unlink(dummy_pdf)

  options(old_opt)

  .mask_restore("svglite", "svglite", old_svglite)
  for (nm in mask_global) {
    if (nm %in% names(old_global)) {
      assign(nm, old_global[[nm]], envir = .GlobalEnv)
    } else if (exists(nm, envir = .GlobalEnv)) {
      rm(list = nm, envir = .GlobalEnv)
    }
  }

  if (isTRUE(created_dummy)) {
    unlink(tree_svg)
  }

  obj_names <- c("p_a", "p_b", "p_c", "p_d")
  out <- list()
  for (nm in obj_names) {
    if (exists(nm, envir = .GlobalEnv)) {
      out[[nm]] <- get(nm, envir = .GlobalEnv)
    }
  }

  out
}

build_figS4a <- function() source_figs4_composite()[["p_a"]]
build_figS4b <- function() source_figs4_composite()[["p_b"]]
build_figS4c <- function() source_figs4_composite()[["p_c"]]
build_figS4d <- function() source_figs4_composite()[["p_d"]]
