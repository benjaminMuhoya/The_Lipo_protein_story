.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 07_bootstrap_analysis.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

source(project_path("R", "bootstrap_functions.R"))
with_analysis_dir("bootstrap", {
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 1551, 1967)
  ensure_dirs(c("figures", "tables", "plot_data", "model_results", "diagnostics"))
  if (file.exists("BOOTSTRAP_HDL_APO1.png")) file.rename("BOOTSTRAP_HDL_APO1.png", file.path("figures", "bootstrap_predictor_effects_10000_iterations_n700.png"))
  if (file.exists("Bootstrap_AllModels_Lifestyle_Sex_Age_and_Interactions.csv")) file.rename("Bootstrap_AllModels_Lifestyle_Sex_Age_and_Interactions.csv", file.path("model_results", "bootstrap_all_models_10000_iterations_n700.csv"))
})
write_analysis_manifest("bootstrap", "NMR_Volcanoes_Apr_2026.R; safe cached-drop1 optimization pending equivalence gate")
