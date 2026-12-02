.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 05_subclass_abundance.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

with_analysis_dir("subclass_abundance", {
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 842, 1145)
  ensure_dirs(c("figures", "tables", "plot_data"))
  for (f in list.files(pattern = "PieChart.*\\.png$")) file.rename(f, file.path("figures", f))
  utils::write.csv(hdl_combined_summary, file.path("tables", "hdl_subclass_composition_summary.csv"), row.names = FALSE)
  utils::write.csv(ldl_combined_summary, file.path("tables", "ldl_subclass_composition_summary.csv"), row.names = FALSE)
  if (exists("vldl_combined_summary")) utils::write.csv(vldl_combined_summary, file.path("tables", "vldl_subclass_composition_summary.csv"), row.names = FALSE)
})
write_analysis_manifest("subclass_abundance", "NMR_Volcanoes_Apr_2026.R")
