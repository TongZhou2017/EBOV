# Figure S3 panel extraction helpers
#
# Sources the composite R script once while suppressing its whole-figure
# save, then exposes each panel object through a builder function.  Each
# standalone panel script sources this module and saves only its panel.

# Resolve paths relative to this file so no server-specific absolute paths are
# hard-coded.  ``sys.frames()[[1]]$ofile`` gives the path of the sourced file.
source(file.path(dirname(sys.frames()[[1]]$ofile), "package_paths.R"), local = TRUE)
this_file <- normalizePath(sys.frames()[[1]]$ofile, winslash = "/")
this_dir <- dirname(this_file)

ORIG_SCRIPT <- .ebov_analysis_script(c("figs3", "plot_figs3.R"))
ORIG_DIR <- normalizePath(dirname(ORIG_SCRIPT), winslash = "/")
Sys.setenv(
  EBOV_PACKAGE_ROOT = .ebov_package_root(),
  EBOV_LIB_DIR = ORIG_DIR,
  EBOV_FIG_GROUP = "FigS3"
)
if (!nzchar(Sys.getenv("EBOV_FIG_DATA_DIR", unset = ""))) {
  Sys.setenv(EBOV_FIG_DATA_DIR = .ebov_data_dir("FigS3"))
}

.save_placeholder <- function(...) invisible(NULL)
.no_system2 <- function(...) 0L
options(ragg.max_dim = 200000)

source_figS3 <- function() {
  # Save existing global functions we are about to mask.
  mask <- c("save_pub", "cairo_pdf", "pdf", "system2", "commandArgs")
  old <- list()
  for (nm in mask) {
    if (exists(nm, envir = .GlobalEnv)) {
      old[[nm]] <- get(nm, envir = .GlobalEnv)
    }
  }

  # Mask output/save helpers so whole-figure files are not written.
  assign("save_pub", .save_placeholder, envir = .GlobalEnv)
  assign("cairo_pdf", .save_placeholder, envir = .GlobalEnv)
  assign("pdf", .save_placeholder, envir = .GlobalEnv)
  assign("system2", .no_system2, envir = .GlobalEnv)

  # The original script locates itself via commandArgs("--file=...").  We feed
  # it the original script path so all relative paths resolve correctly even
  # though we are sourcing it from a different directory.
  fake_commandArgs <- function(trailingOnly = FALSE, ...) {
    if (trailingOnly) {
      character(0)
    } else {
      c(paste0("--file=", ORIG_SCRIPT), "--no-save", "--no-restore")
    }
  }
  assign("commandArgs", fake_commandArgs, envir = .GlobalEnv)

  # Run the original script in its own directory; this also fixes any nested
  # relative source() calls.
  old_wd <- getwd()
  setwd(ORIG_DIR)
  on.exit(setwd(old_wd), add = TRUE)

  # Build panel objects and stop before the composite save block.
  lines <- readLines(ORIG_SCRIPT, warn = FALSE)
  cut <- grep("^panel_stack <-", lines)
  if (length(cut) != 1L) {
    stop("Could not locate panel_stack assignment in ", ORIG_SCRIPT)
  }
  src <- paste(lines[seq_len(cut[[1]])], collapse = "\n")
  exprs <- parse(text = src)
  eval(exprs, envir = .GlobalEnv)

  # Restore or remove masked functions.
  for (nm in mask) {
    if (nm %in% names(old)) {
      assign(nm, old[[nm]], envir = .GlobalEnv)
    } else if (exists(nm, envir = .GlobalEnv)) {
      rm(list = nm, envir = .GlobalEnv)
    }
  }

  stack <- get0("panel_stack", envir = .GlobalEnv, ifnotfound = list())
  out <- list(
    panel_a = get0("panel_a", envir = .GlobalEnv, ifnotfound = NULL),
    panel_b = if (length(stack) >= 1L) stack[[1L]] else NULL,
    panel_c = if (length(stack) >= 2L) stack[[2L]] else NULL,
    panel_d = if (length(stack) >= 3L) stack[[3L]] else NULL,
    panel_e = if (length(stack) >= 4L) stack[[4L]] else NULL
  )

  missing <- names(out)[vapply(out, is.null, logical(1))]
  if (length(missing) > 0L) {
    stop("Missing panel objects after sourcing FigS3 script: ", paste(missing, collapse = ", "))
  }

  out
}

build_figS3a <- function() source_figS3()[["panel_a"]]
build_figS3b <- function() source_figS3()[["panel_b"]]
build_figS3c <- function() source_figS3()[["panel_c"]]
build_figS3d <- function() source_figS3()[["panel_d"]]
build_figS3e <- function() source_figS3()[["panel_e"]]
