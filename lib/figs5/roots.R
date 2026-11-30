# Shared path helpers for packaged analysis scripts.
# Data come from EBOV_FIG_DATA_DIR / data/<Fig>; sibling scripts from EBOV_LIB_DIR.

.ebov_lib_here <- local({
  env <- Sys.getenv("EBOV_LIB_DIR", unset = "")
  if (nzchar(env) && dir.exists(env)) {
    return(normalizePath(env, winslash = "/"))
  }
  ca <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(ca)) {
    return(normalizePath(dirname(sub("^--file=", "", ca[1])), winslash = "/"))
  }
  normalizePath(getwd(), winslash = "/")
})

.ebov_data_here <- local({
  d <- Sys.getenv("EBOV_FIG_DATA_DIR", unset = "")
  if (!nzchar(d)) {
    d <- Sys.getenv("EBOV_DATA_DIR", unset = "")
  }
  if (nzchar(d) && dir.exists(d)) {
    return(normalizePath(d, winslash = "/"))
  }
  pkg <- Sys.getenv("EBOV_PACKAGE_ROOT", unset = "")
  if (!nzchar(pkg)) {
    pkg <- normalizePath(file.path(.ebov_lib_here, "..", ".."), winslash = "/")
  }
  fig <- Sys.getenv("EBOV_FIG_GROUP", unset = "")
  if (nzchar(fig) && dir.exists(file.path(pkg, "data", fig))) {
    return(normalizePath(file.path(pkg, "data", fig), winslash = "/"))
  }
  stop(
    "Cannot resolve packaged data. Set EBOV_FIG_DATA_DIR or run via ./EBOV <panel>."
  )
})

.ebov_cell_root <- function() {
  .ebov_data_here
}

.ebov_script <- function(name) {
  lib <- file.path(.ebov_lib_here, name)
  if (file.exists(lib)) {
    return(lib)
  }
  stop("Cannot find packaged analysis script: ", name)
}
