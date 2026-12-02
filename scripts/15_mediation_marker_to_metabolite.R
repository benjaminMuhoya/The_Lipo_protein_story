.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 15_mediation_marker_to_metabolite.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

with_analysis_dir("mediation_marker_to_metabolite", {
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 2958, 3865)
  ensure_dirs(c("figures","tables","plot_data","model_results","diagnostics"))
  for (f in list.files(pattern="\\.png$")) file.rename(f,file.path("figures",f))
  for (f in list.files(pattern="\\.csv$")) file.rename(f,file.path(ifelse(grepl("QC|Dropped",f),"diagnostics","tables"),f))
})
# Write the saved-results table consumed by manuscript Figure 5.
sys.source(project_path("scripts", "support", "plot_saved_mediation_results.R"),
           envir = new.env(parent = globalenv()))
write_analysis_manifest("mediation_marker_to_metabolite", "NMR_Volcanoes_Apr_2026.R current Lifestyle→marker→metabolite mediation")
