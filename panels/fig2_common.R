# Figure 2 / Figure S2 panel extraction helpers
#
# Sources the composite R script once while suppressing its whole-figure
# saves, then exposes each panel object through a builder function.  Each
# standalone panel script sources this module and saves only its panel.

# Resolve paths relative to this file so no server-specific absolute paths are
# hard-coded.  ``sys.frames()[[1]]$ofile`` gives the path of the sourced file.
source(file.path(dirname(sys.frames()[[1]]$ofile), "package_paths.R"), local = TRUE)
this_file <- normalizePath(sys.frames()[[1]]$ofile, winslash = "/")
this_dir <- dirname(this_file)

ORIG_SCRIPT <- .ebov_analysis_script(c("fig2", "plot_fig2.R"))
ORIG_DIR <- normalizePath(dirname(ORIG_SCRIPT), winslash = "/")
Sys.setenv(
  EBOV_PACKAGE_ROOT = .ebov_package_root(),
  EBOV_LIB_DIR = ORIG_DIR,
  EBOV_FIG_GROUP = "Fig2"
)
if (!nzchar(Sys.getenv("EBOV_FIG_DATA_DIR", unset = ""))) {
  Sys.setenv(EBOV_FIG_DATA_DIR = .ebov_data_dir("Fig2"))
}

.save_placeholder <- function(...) invisible(NULL)
.no_system2 <- function(...) 0L

# Mask a function in a namespace or the global environment.
mask_function <- function(nm, envir = .GlobalEnv) {
  old <- NULL
  if (exists(nm, envir = envir, mode = "function", inherits = FALSE)) {
    old <- get(nm, envir = envir, mode = "function", inherits = FALSE)
    if (bindingIsLocked(nm, envir)) {
      unlockBinding(nm, envir)
      on.exit(lockBinding(nm, envir), add = TRUE)
    }
    assign(nm, .save_placeholder, envir = envir)
  }
  old
}

unmask_function <- function(nm, envir = .GlobalEnv, old = NULL) {
  if (is.null(old)) {
    if (exists(nm, envir = envir, inherits = FALSE)) {
      rm(list = nm, envir = envir)
    }
  } else {
    if (bindingIsLocked(nm, envir)) {
      unlockBinding(nm, envir)
      on.exit(lockBinding(nm, envir), add = TRUE)
    }
    assign(nm, old, envir = envir)
  }
}

source_fig2 <- function() {
  # Only mask the exact high-level save functions used by the composite script.
  # Cowplot's internal alignment uses temporary devices, so we leave the base
  # grDevices graphics functions alone.
  targets <- list(
    list(name = "save_pub", envir = .GlobalEnv),
    list(name = "cairo_pdf", envir = .GlobalEnv),
    list(name = "system2", envir = .GlobalEnv),
    list(name = "commandArgs", envir = .GlobalEnv),
    list(name = "cairo_pdf", envir = asNamespace("grDevices")),
    list(name = "agg_png", envir = asNamespace("ragg"))
  )

  masked <- list()
  for (t in targets) {
    old <- mask_function(t$name, t$envir)
    if (!is.null(old)) {
      masked[[length(masked) + 1]] <- list(name = t$name, envir = t$envir, old = old)
    }
  }
  on.exit({
    for (m in masked) {
      try(unmask_function(m$name, m$envir, m$old), silent = TRUE)
    }
  }, add = TRUE)

  # The original script locates itself via commandArgs("--file=...").  Feed it
  # the original script path so all relative paths resolve correctly even
  # though we are sourcing it from a different directory.
  fake_commandArgs <- function(trailingOnly = FALSE, ...) {
    if (trailingOnly) {
      character(0)
    } else {
      c(paste0("--file=", ORIG_SCRIPT), "--no-save", "--no-restore")
    }
  }
  assign("commandArgs", fake_commandArgs, envir = .GlobalEnv)

  # Run the original script in its own directory; this also fixes nested
  # relative source() calls.
  old_wd <- getwd()
  setwd(ORIG_DIR)
  on.exit(setwd(old_wd), add = TRUE)
  source(ORIG_SCRIPT, local = FALSE)

  obj_names <- c(
    "fig_a_block", "fig_2b", "fig_c_new", "fig_d_block",
    "fig_e", "fig_f_block", "fig_a_s2", "fig_s2b", "fig_s2c"
  )
  out <- list()
  for (nm in obj_names) {
    if (exists(nm, envir = .GlobalEnv)) {
      out[[nm]] <- get(nm, envir = .GlobalEnv)
    }
  }

  out
}

build_fig2a <- function() source_fig2()[["fig_a_block"]]
build_fig2b <- function() source_fig2()[["fig_2b"]]
build_fig2c <- function() source_fig2()[["fig_c_new"]]
build_fig2d <- function() source_fig2()[["fig_d_block"]]
build_fig2e <- function() source_fig2()[["fig_e"]]
build_fig2f <- function() source_fig2()[["fig_f_block"]]

build_figS2a <- function() source_fig2()[["fig_a_s2"]]
build_figS2b <- function() source_fig2()[["fig_s2b"]]
build_figS2c <- function() source_fig2()[["fig_s2c"]]
