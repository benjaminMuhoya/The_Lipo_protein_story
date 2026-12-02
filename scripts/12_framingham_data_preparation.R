.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 12_framingham_data_preparation.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=FALSE)

input <- project_path("data","raw","framingham","RAW_Data_for_NMR_ANALYSIS_python_ran.csv")
assert_required_files(input)
framingham_data <- rio::import(input)
assert_columns(framingham_data, c("MW_scores_lifestyle","Age","Sex","Framingham_10yr_CVD_Risk","BMI","Waist.circumference.1.cm.","Body.fat.percentage","Total.cholesterol.mg.dL.","HDL.cholesterol.mg.dL","LDL.cholesterol.mg.dL","Triglycerides.mg.dL","Glucose.level.mg.dL.","Blood.pressure.mm.Hg.systolic.","Blood.pressure.mm.Hg.diastolic."), "Framingham input")
framingham_data$lifestyle_group_MW <- standardize_lifestyle(framingham_data$MW_scores_lifestyle)
framingham_data <- dplyr::filter(framingham_data, !is.na(lifestyle_group_MW))
validate_two_groups(framingham_data$lifestyle_group_MW, "Framingham lifestyle")
thresholds <- c(BMI=28, Waist=100, BodyFat=25, TotalCholesterol=200, HDL=40, LDL=130, Triglycerides=150, Glucose=100, Systolic=130, Diastolic=80)
flags <- cbind(framingham_data$BMI > 28, framingham_data$Waist.circumference.1.cm. > 100, framingham_data$Body.fat.percentage > 25, framingham_data$Total.cholesterol.mg.dL. > 200, framingham_data$HDL.cholesterol.mg.dL < 40, framingham_data$LDL.cholesterol.mg.dL > 130, framingham_data$Triglycerides.mg.dL > 150, framingham_data$Glucose.level.mg.dL. > 100, framingham_data$Blood.pressure.mm.Hg.systolic. > 130, framingham_data$Blood.pressure.mm.Hg.diastolic. > 80)
n_valid <- rowSums(!is.na(flags)); framingham_data$composite_score <- ifelse(n_valid >= 3, rowSums(flags,na.rm=TRUE)/n_valid, NA_real_)
saveRDS(framingham_data, project_path("data","processed","framingham_two_group_analysis_dataset.rds"))
utils::write.csv(data.frame(component=names(thresholds),threshold=thresholds),project_path("data","metadata","clinical_composite_thresholds.csv"),row.names=FALSE)
