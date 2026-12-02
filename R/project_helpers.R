project_root <- function() {
  root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = getwd())
  normalizePath(root, mustWork = TRUE)
}

project_path <- function(...) file.path(project_root(), ...)

ensure_dirs <- function(paths) {
  invisible(vapply(paths, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
}

assert_required_files <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing required input files: ", paste(missing, collapse = ", "))
  invisible(paths)
}

assert_columns <- function(data, columns, context = "data") {
  missing <- setdiff(columns, names(data))
  if (length(missing)) stop(context, " is missing required columns: ", paste(missing, collapse = ", "))
  invisible(data)
}

standardize_lifestyle <- function(x) {
  x <- as.character(x)
  out <- dplyr::case_when(
    x %in% c("Pastoralist", "PeriUrban", "Rural", "Non_Urban") ~ "Rural",
    x == "Urban" ~ "Urban",
    is.na(x) | trimws(x) %in% c("", "NA", "N/A") ~ NA_character_,
    TRUE ~ paste0("UNEXPECTED:", x)
  )
  bad <- unique(out[!is.na(out) & startsWith(out, "UNEXPECTED:")])
  if (length(bad)) stop("Unexpected lifestyle values: ", paste(sub("^UNEXPECTED:", "", bad), collapse = ", "))
  factor(out, levels = c("Rural", "Urban"))
}

validate_two_groups <- function(x, context = "lifestyle") {
  observed <- sort(unique(as.character(stats::na.omit(x))))
  if (!identical(observed, c("Rural", "Urban"))) {
    stop(context, " must contain exactly Rural and Urban; observed: ", paste(observed, collapse = ", "))
  }
  invisible(x)
}

analysis_dirs <- function(name, children) {
  base <- project_path("results", name)
  dirs <- file.path(base, children)
  ensure_dirs(c(base, dirs))
  setNames(dirs, children)
}

with_analysis_dir <- function(name, code) {
  base <- project_path("results", name)
  ensure_dirs(base)
  old <- getwd(); on.exit(setwd(old), add = TRUE)
  setwd(base)
  force(code)
}

write_analysis_manifest <- function(name, source, outputs = NULL, notes = NULL) {
  base <- project_path("results", name)
  ensure_dirs(base)
  files <- if (is.null(outputs)) list.files(base, recursive = TRUE, full.names = FALSE) else outputs
  tab <- data.frame(analysis = name, authoritative_source = source,
                    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                    output = files, notes = notes %||% "", stringsAsFactors = FALSE)
  utils::write.csv(tab, file.path(base, "analysis_manifest.csv"), row.names = FALSE)
  invisible(tab)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

run_archived_lines <- function(script, from, to, envir = .GlobalEnv) {
  path <- project_path("scripts", "original", script)
  lines <- readLines(path, warn = FALSE)
  if (to > length(lines)) stop("Requested line exceeds ", script, " length")
  code <- lines[from:to]
  code <- code[!grepl("^\\s*setwd\\(", code)]
  code <- gsub('/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/RAW_Data_for_NMR_ANALYSIS.csv',
               project_path("data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv"), code, fixed = TRUE)
  code <- gsub('/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/NMR_metabolomics/RAW_Data_for_NMR_ANALYSIS.csv',
               project_path("data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv"), code, fixed = TRUE)
  code <- gsub('/Users/bm0211/Downloads/turkana_mvpa_8Mar2024.txt',
               project_path("data", "raw", "turkana_mvpa_8Mar2024.txt"), code, fixed = TRUE)
  expr <- parse(text = code, keep.source = TRUE)
  for (e in expr) eval(e, envir = envir)
  invisible(TRUE)
}

safe_module <- function(id, script) {
  started <- Sys.time()
  status <- "completed"; message_text <- ""
  tryCatch(source(project_path("scripts", script), local = .GlobalEnv),
           error = function(e) { status <<- "failed"; message_text <<- conditionMessage(e) })
  data.frame(module = id, script = script, status = status,
             started = format(started, "%Y-%m-%dT%H:%M:%S%z"),
             finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
             message = message_text, stringsAsFactors = FALSE)
}
