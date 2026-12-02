options(stringsAsFactors = FALSE)
.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","project_helpers.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","project_helpers.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 00_setup.R",call.=FALSE)
Sys.setenv(JULY_2026_PIPELINE_ROOT=normalizePath(.local_root,mustWork=TRUE))
source(file.path(Sys.getenv("JULY_2026_PIPELINE_ROOT"), "R", "project_helpers.R"))
source(project_path("R", "palettes_and_labels.R"))
assert_required_files(project_path("data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv"))
ensure_dirs(c(project_path("data", "processed"), project_path("logs"), project_path("results")))
