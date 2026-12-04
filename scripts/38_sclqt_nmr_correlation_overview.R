.file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.root_env <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
root <- if (nzchar(.root_env)) normalizePath(.root_env, mustWork=TRUE) else if (length(.file_arg)) {
  dirname(dirname(normalizePath(sub("^--file=", "", .file_arg[1]))))
} else normalizePath(getwd())
source(file.path(root, "R", "figure_theme.R"))

source(file.path(root, "R", "sclqt_nmr_correlation_overview.R"))

dat <- readRDS(file.path(root, "data", "processed", "nmr_analysis_log10_scaled_iqr_filtered.rds"))
plots <- build_sclqt_nmr_correlation_overview(dat)
save_publication_plot(plots$overview,
  file.path(root, "results", "field_nmr_correlations", "figures", "SCLQT_NMR_correlation_overview"),
  width=19, height=7.4)
