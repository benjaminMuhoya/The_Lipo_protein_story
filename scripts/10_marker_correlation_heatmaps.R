.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 10_marker_correlation_heatmaps.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

with_analysis_dir("marker_correlation_heatmaps", {
  if (!exists("inflammation_and_diet_ish_cols")) {
    inflammation_and_diet_ish_cols <- names(Data_for_NMR_ANALYSIS)[intersect(c(13,87,88,56,57,60:64), seq_along(Data_for_NMR_ANALYSIS))]
    if ("water_activity_score" %in% names(Data_for_NMR_ANALYSIS)) inflammation_and_diet_ish_cols <- c(inflammation_and_diet_ish_cols,"water_activity_score")
  }
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 2715, 2957)
  ensure_dirs(c("figures", "tables"))
  for (f in list.files(pattern = "\\.png$")) file.rename(f, file.path("figures", f))
  for (f in list.files(pattern = "\\.csv$")) file.rename(f, file.path("tables", f))
})
write_analysis_manifest("marker_correlation_heatmaps", "NMR_Volcanoes_Apr_2026.R")
