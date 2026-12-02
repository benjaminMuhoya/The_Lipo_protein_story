.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 06_fatty_acid_analysis.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

with_analysis_dir("fatty_acids", {
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 1455, 1550)
  ensure_dirs(c("figures", "tables", "plot_data", "model_results"))
  file.rename("FattyAcids_by_Lifestyle_Regression_Annotated.png", file.path("figures", "fatty_acids_rural_vs_urban_adjusted_regression.png"))
  utils::write.csv(fa_reg_results, file.path("model_results", "fatty_acids_lifestyle_age_sex_models.csv"), row.names = FALSE)
  utils::write.csv(fa_plot_long, file.path("plot_data", "fatty_acids_plot_data.csv"), row.names = FALSE)
})
write_analysis_manifest("fatty_acids", "NMR_Volcanoes_Apr_2026.R")
