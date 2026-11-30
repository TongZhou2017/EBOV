# Package-relative paths for standalone panel scripts.
# The package root is the parent of panels/ (the scripts/ directory).

.ebov_this_dir <- function() {
  ofile <- tryCatch(normalizePath(sys.frames()[[1]]$ofile, winslash = "/"), error = function(e) "")
  if (nzchar(ofile)) {
    return(dirname(ofile))
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
  if (length(file_arg) == 1L && nzchar(file_arg)) {
    return(dirname(normalizePath(file_arg, winslash = "/")))
  }
  normalizePath(getwd(), winslash = "/")
}

.ebov_package_root <- function() {
  env <- Sys.getenv("EBOV_PACKAGE_ROOT", unset = "")
  if (nzchar(env) && dir.exists(env)) {
    return(normalizePath(env, winslash = "/"))
  }
  normalizePath(file.path(.ebov_this_dir(), ".."), winslash = "/", mustWork = FALSE)
}

.ebov_env_dir <- function(keys) {
  for (key in keys) {
    value <- Sys.getenv(key, unset = "")
    if (nzchar(value) && dir.exists(value)) {
      return(normalizePath(value, winslash = "/"))
    }
  }
  NA_character_
}

.ebov_data_dir <- function(figure) {
  env <- .ebov_env_dir(c("EBOV_FIG_DATA_DIR", "EBOV_DATA_DIR"))
  if (!is.na(env)) {
    return(env)
  }
  cand <- file.path(.ebov_package_root(), "data", figure)
  if (dir.exists(cand)) {
    return(normalizePath(cand, winslash = "/"))
  }
  cand
}

.ebov_output_dir <- function(fallback) {
  env <- .ebov_env_dir(c("EBOV_FIG_OUTPUT_DIR", "EBOV_OUTPUT_DIR"))
  if (!is.na(env)) {
    return(env)
  }
  file.path(.ebov_package_root(), "outputs", fallback)
}

.ebov_lib_script <- function(...) {
  file.path(.ebov_package_root(), "lib", ...)
}

.ebov_analysis_script <- function(lib_parts, repo_rel = "") {
  lib <- do.call(.ebov_lib_script, as.list(lib_parts))
  if (file.exists(lib)) {
    return(normalizePath(lib, winslash = "/"))
  }
  if (nzchar(repo_rel)) {
    env_root <- Sys.getenv("EBOV_PROJECT_ROOT", unset = "")
    if (nzchar(env_root) && file.exists(file.path(env_root, repo_rel))) {
      return(normalizePath(file.path(env_root, repo_rel), winslash = "/"))
    }
  }
  stop(
    "Missing analysis script: ", paste(lib_parts, collapse = "/"),
    ". Place it under lib/."
  )
}
