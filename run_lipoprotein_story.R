root <- normalizePath(getwd(), mustWork = TRUE)
Sys.setenv(JULY_2026_PIPELINE_ROOT = root)
source(file.path(root, "R", "project_helpers.R"))

full_cohort <- project_path("data", "raw", "framingham",
                            "THGP_database_TurkanaOnly_corrected_merged_2025-10-02.csv")
meta_analysis <- project_path("data", "meta_analysis", "raw", "Meta_analysis_Frozen_April_2025.csv")
assert_required_files(c(full_cohort, meta_analysis))
nmr_input <- project_path("data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
source(project_path("R", "prepare_turkana_nmr_input.R"))
prepare_turkana_nmr_input(full_cohort, nmr_input)

Sys.setenv(JULY_RUN_META_FIRST = "1", JULY_RUN_COMBINED_FIGURES = "1")
source(project_path("run_all.R"))

unfinished <- report[report$status != "completed", ]
if (nrow(unfinished)) {
  stop("Some requested modules did not finish. See logs/module_execution_report.csv.", call. = FALSE)
}
