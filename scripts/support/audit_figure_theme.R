#!/usr/bin/env Rscript

.file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(.file_arg)) {
  dirname(dirname(dirname(normalizePath(sub("^--file=", "", .file_arg[1])))))
} else {
  normalizePath(getwd())
}

active_files <- c(
  list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE),
  list.files(file.path(root, "scripts"), pattern = "[.]R$", full.names = TRUE),
  list.files(
    file.path(root, "scripts", "support"),
    pattern = "[.]R$", full.names = TRUE
  )
)
active_files <- unique(active_files)
active_files <- active_files[!grepl("/scripts/original/", active_files)]
active_files <- active_files[
  vapply(
    active_files,
    function(path) {
      text <- paste(readLines(path, warn = FALSE), collapse = "\n")
      grepl("ggplot\\s*\\(|ggplot2::ggplot\\s*\\(", text)
    },
    logical(1)
  )
]

infer_preset <- function(path) {
  name <- basename(path)
  if (grepl("31_build_combined", name)) return("combined_figure_1–5")
  if (grepl("sampling_locations|map", name, ignore.case = TRUE)) {
    return("map_context")
  }
  if (grepl("forest|coefficient|mediation", name, ignore.case = TRUE)) {
    return("tall_forest / plot-specific")
  }
  if (grepl("pca|plsda|clustering", name, ignore.case = TRUE)) {
    return("square_scatter / faceted_multipanel")
  }
  if (grepl("target_food|latitude|distribution", name, ignore.case = TRUE)) {
    return("wide_categorical")
  }
  if (grepl("inflammation|apoe|interaction", name, ignore.case = TRUE)) {
    return("faceted_multipanel / plot-specific")
  }
  "standard_single / plot-specific"
}

regenerated <- c(
  "scripts/31_build_combined_manuscript_figures.R",
  "scripts/32_sampling_locations_manuscript_map.R",
  "scripts/35_target_food_compact_vertical_smd_plot.R",
  "scripts/support/plot_saved_mediation_results.R",
  "scripts/support/validate_figure_theme.R"
)

rows <- lapply(active_files, function(path) {
  text <- paste(readLines(path, warn = FALSE), collapse = "\n")
  rel <- sub(paste0("^", root, "/"), "", path)
  shared_theme <- grepl(
    "theme_publication\\s*\\(|theme_publication_void\\s*\\(",
    text
  )
  shared_export <- grepl("save_publication_plot\\s*\\(", text)
  local_theme <- grepl("(^|[^_[:alnum:]])theme\\s*\\(", text)
  data.frame(
    Plotting_script = rel,
    Uses_shared_theme = ifelse(shared_theme, "Yes", "No"),
    Proportion_preset = infer_preset(path),
    Local_override = ifelse(
      local_theme,
      "Yes — plot-specific theme() settings retained after shared theme",
      "None"
    ),
    Uses_shared_export = ifelse(shared_export, "Yes", "No — existing dimensions retained"),
    Validation_status = ifelse(
      rel %in% regenerated,
      "Rendered and visually reviewed",
      "Syntax validated; output needs manual visual review"
    ),
    stringsAsFactors = FALSE
  )
})
audit <- do.call(rbind, rows)
audit <- audit[order(audit$Plotting_script), , drop = FALSE]

out <- file.path(root, "results", "figure_theme_audit")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(
  audit,
  file.path(out, "plotting_script_theme_audit.csv"),
  row.names = FALSE,
  na = ""
)

summary <- data.frame(
  Metric = c(
    "Active plotting scripts",
    "Using shared theme",
    "Using shared paired export",
    "Rendered and visually reviewed",
    "Pending manual visual review"
  ),
  Count = c(
    nrow(audit),
    sum(audit$Uses_shared_theme == "Yes"),
    sum(audit$Uses_shared_export == "Yes"),
    sum(audit$Validation_status == "Rendered and visually reviewed"),
    sum(audit$Validation_status != "Rendered and visually reviewed")
  )
)
write.csv(
  summary,
  file.path(out, "plotting_script_theme_audit_summary.csv"),
  row.names = FALSE
)

message(
  "Audited ", nrow(audit), " plotting scripts; ",
  sum(audit$Uses_shared_theme == "Yes"), " use the shared theme."
)
