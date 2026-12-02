.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 01_data_preparation.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=FALSE)

run_archived_lines("NMR_Volcanoes_Apr_2026.R", 13, 235)
Data_for_NMR_ANALYSIS$lifestyle_group_MW <- standardize_lifestyle(Data_for_NMR_ANALYSIS$lifestyle_group_MW)
RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW <- standardize_lifestyle(RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW)
validate_two_groups(Data_for_NMR_ANALYSIS$lifestyle_group_MW, "prepared NMR lifestyle")
saveRDS(Data_for_NMR_ANALYSIS, project_path("data", "processed", "nmr_analysis_log10_scaled_iqr_filtered.rds"))
saveRDS(RAW_Data_for_NMR_ANALYSIS, project_path("data", "processed", "nmr_analysis_selected_raw_scale.rds"))
utils::write.csv(as.data.frame(table(Data_for_NMR_ANALYSIS$lifestyle_group_MW, useNA = "ifany")),
                 project_path("data", "processed", "nmr_lifestyle_group_counts.csv"), row.names = FALSE)
