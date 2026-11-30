# Figure S5 panel extraction helpers
#
# Sources the composite R script once while suppressing its whole-figure
# saves, then exposes each panel object through a builder function.  Each
# standalone panel script sources this module and saves only its panel.

# Resolve paths relative to this file so no server-specific absolute paths are
# hard-coded.  ``sys.frames()[[1]]$ofile`` gives the path of the sourced file.
source(file.path(dirname(sys.frames()[[1]]$ofile), "package_paths.R"), local = TRUE)
this_file <- normalizePath(sys.frames()[[1]]$ofile, winslash = "/")
this_dir <- dirname(this_file)

ORIG_SCRIPT <- .ebov_analysis_script(c("figs5", "plot_figs5.R"))
Sys.setenv(
  EBOV_PACKAGE_ROOT = .ebov_package_root(),
  EBOV_LIB_DIR = dirname(ORIG_SCRIPT),
  EBOV_FIG_GROUP = "FigS5"
)
if (!nzchar(Sys.getenv("EBOV_FIG_DATA_DIR", unset = ""))) {
  Sys.setenv(EBOV_FIG_DATA_DIR = .ebov_data_dir("FigS5"))
}

.save_placeholder <- function(...) invisible(NULL)
.no_system2 <- function(...) 0L
.no_dev_off <- function(...) 1L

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

source_figS5 <- function() {
  # Ensure packages used by the save block are loaded so namespace masking works.
  if (!requireNamespace("svglite", quietly = TRUE)) {
    stop("svglite is required to source the original Figure S5 script")
  }
  if (!requireNamespace("rsvg", quietly = TRUE)) {
    stop("rsvg is required to source the original Figure S5 script")
  }

  # Mask file-writing package functions used in the save block.
  old_svglite <- .mask_ns("svglite", "svglite", .save_placeholder)
  old_rsvg_pdf <- .mask_ns("rsvg", "rsvg_pdf", .save_placeholder)

  # Mask base/global functions used in the save block.
  mask_global <- c("system2", "dev.off", "pdf", "cairo_pdf")
  old_global <- list()
  for (nm in mask_global) {
    if (exists(nm, envir = .GlobalEnv)) {
      old_global[[nm]] <- get(nm, envir = .GlobalEnv)
    }
  }
  assign("system2", .no_system2, envir = .GlobalEnv)
  assign("dev.off", .no_dev_off, envir = .GlobalEnv)
  assign("pdf", .save_placeholder, envir = .GlobalEnv)
  assign("cairo_pdf", .save_placeholder, envir = .GlobalEnv)

  # Open a dummy device so that print(page) in the original script has a canvas
  # without writing to the composite figure files.
  dummy_file <- tempfile()
  dummy_dev <- grDevices::dev.cur()
  grDevices::pdf(dummy_file)
  dummy_dev <- grDevices::dev.cur()

  # The original script sources its modules and creates all panel objects in the
  # global environment.
  source(ORIG_SCRIPT, local = FALSE)

  # Close and remove the dummy device if it is still current.
  if (grDevices::dev.cur() == dummy_dev) {
    grDevices::dev.off()
  }
  unlink(dummy_file)

  # Restore masked package functions.
  if (!is.null(old_svglite)) {
    .mask_restore("svglite", "svglite", old_svglite)
  }
  if (!is.null(old_rsvg_pdf)) {
    .mask_restore("rsvg", "rsvg_pdf", old_rsvg_pdf)
  }

  # Restore or remove masked global functions.
  for (nm in mask_global) {
    if (nm %in% names(old_global)) {
      assign(nm, old_global[[nm]], envir = .GlobalEnv)
    } else if (exists(nm, envir = .GlobalEnv)) {
      rm(list = nm, envir = .GlobalEnv)
    }
  }

  obj_names <- c("p_tree", "p_b", "p_heat", "p_enr", "p_sc", "p_g")
  out <- list()
  for (nm in obj_names) {
    if (exists(nm, envir = .GlobalEnv)) {
      out[[nm]] <- get(nm, envir = .GlobalEnv)
    }
  }

  out
}

build_figS5a <- function() source_figS5()[["p_tree"]]
build_figS5b <- function() source_figS5()[["p_b"]]
build_figS5c <- function() source_figS5()[["p_heat"]]
build_figS5d <- function() source_figS5()[["p_enr"]]
build_figS5e <- function() source_figS5()[["p_sc"]]
build_figS5f <- function() source_figS5()[["p_g"]]
