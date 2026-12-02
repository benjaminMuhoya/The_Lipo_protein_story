find_pipeline_root <- function() {
  is_root <- function(path) {
    nzchar(path) && file.exists(file.path(path, "R", "project_helpers.R")) &&
      file.exists(file.path(path, "scripts", "00_setup.R"))
  }
  candidates <- character()
  env_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = "")
  if (nzchar(env_root)) candidates <- c(candidates, env_root)

  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg)) {
    script_file <- sub("^--file=", "", file_arg[[1]])
    candidates <- c(candidates, dirname(dirname(normalizePath(script_file, mustWork = FALSE))))
  }
  frame_files <- unlist(lapply(sys.frames(), function(frame) if (is.null(frame$ofile)) NA_character_ else frame$ofile), use.names = FALSE)
  frame_files <- frame_files[!is.na(frame_files)]
  if (length(frame_files)) {
    candidates <- c(candidates, dirname(dirname(normalizePath(frame_files, mustWork = FALSE))))
  }
  wd <- normalizePath(getwd(), mustWork = TRUE)
  candidates <- c(candidates, wd, dirname(wd))
  candidates <- unique(candidates)
  hit <- candidates[vapply(candidates, is_root, logical(1))]
  if (!length(hit)) {
    stop("Could not locate the JULY_2026_unified_pipeline project root. Run this script from the project root or scripts/ directory, or set JULY_2026_PIPELINE_ROOT.", call. = FALSE)
  }
  normalizePath(hit[[1]], mustWork = TRUE)
}

standalone_initialize <- function(require_nmr_data = TRUE) {
  root <- find_pipeline_root()
  Sys.setenv(JULY_2026_PIPELINE_ROOT = root)
  source(file.path(root, "R", "project_helpers.R"), local = .GlobalEnv)
  source(file.path(root, "R", "palettes_and_labels.R"), local = .GlobalEnv)
  source(file.path(root, "R", "figure_theme.R"), local = .GlobalEnv)

  if (!isTRUE(getOption("july2026.setup.loaded"))) {
    source(file.path(root, "scripts", "00_setup.R"), local = .GlobalEnv)
    options(july2026.setup.loaded = TRUE)
  }
  if (require_nmr_data &&
      (!exists("Data_for_NMR_ANALYSIS", envir = .GlobalEnv, inherits = FALSE) ||
       !exists("RAW_Data_for_NMR_ANALYSIS", envir = .GlobalEnv, inherits = FALSE))) {
    source(file.path(root, "scripts", "01_data_preparation.R"), local = .GlobalEnv)
  }
  invisible(root)
}
