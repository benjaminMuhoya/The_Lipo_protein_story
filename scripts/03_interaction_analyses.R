.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 03_interaction_analyses.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

with_analysis_dir("interaction_analyses", {
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 534, 759)
  ensure_dirs(c("figures", "model_results", "plot_data"))
  for (f in list.files(pattern = "^Interaction_.*\\.png$")) file.rename(f, file.path("figures", f))
  utils::write.csv(lrt_summary, file.path("model_results", "lifestyle_by_sex_lrt_results.csv"), row.names = FALSE)
  utils::write.csv(lrt_summary_age, file.path("model_results", "lifestyle_by_age_spline_lrt_results.csv"), row.names = FALSE)
  utils::write.csv(em_all, file.path("plot_data", "lifestyle_by_sex_emmeans_plot_data.csv"), row.names = FALSE)
})
write_analysis_manifest("interaction_analyses", "NMR_Volcanoes_Apr_2026.R")
