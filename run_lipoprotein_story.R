root <- normalizePath(getwd(), mustWork = TRUE)
Sys.setenv(JULY_2026_PIPELINE_ROOT = root)
source(file.path(root, "R", "project_helpers.R"))
source(project_path("R", "watowich_lifestyle.R"))
source(project_path("R", "prepare_turkana_analysis_cohort.R"))

merged_input <- Sys.getenv("JULY_STORY_MERGED_NMR_INPUT",
                           project_path("data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv"))
raw_before <- tools::md5sum(merged_input)
prepared <- prepare_turkana_analysis_cohort(
  merged_input,
  project_path("data", "raw", "watowich_sampling_sites.tsv"),
  project_path("data", "raw", "Kenya_density_2020_2pt5_min.txt")
)

# Use the existing modules with their usual relative paths inside a private run.
run_parent <- project_path("data", "processed", "watowich_through_2024")
ensure_dirs(run_parent)
run_root <- tempfile("run-", tmpdir = run_parent)
if (!dir.create(run_root, mode = "0700")) stop("Could not create the private analysis directory")
message("Turkana through 2024 run: ", run_root)
if (!all(file.copy(project_path(c("R", "scripts", "tests", "run_all.R")), run_root, recursive = TRUE))) {
  stop("Could not stage the pipeline code")
}
ensure_dirs(file.path(run_root, c("data/raw", "data/raw/framingham", "data/metadata", "logs")))
input_name <- file.path("data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
utils::write.csv(prepared$cohort, file.path(run_root, input_name), row.names = FALSE)
utils::write.csv(prepared$audit, file.path(run_root, "logs", "cohort_inclusion.csv"), row.names = FALSE)
utils::write.csv(prepared$coverage, file.path(run_root, "logs", "watowich_score_coverage.csv"), row.names = FALSE)
utils::write.csv(prepared$sites, file.path(run_root, "logs", "watowich_site_urbanicity.csv"), row.names = FALSE)

# The environmental module reads the cohort table at its established path.
framingham_dir <- file.path("data", "raw", "framingham")
environment_dir <- file.path("data", "raw", "environmental")
legacy_cohort <- file.path(framingham_dir, "THGP_database_TurkanaOnly_corrected_merged_2025-10-02.csv")
if (!file.copy(file.path(run_root, input_name), file.path(run_root, legacy_cohort))) {
  stop("Could not stage the cutoff cohort for environmental linkage")
}
risk_input <- file.path(framingham_dir, "RAW_Data_for_NMR_ANALYSIS_python_ran.csv")
stage_cutoff_phenotypes(project_path(risk_input), file.path(run_root, risk_input),
                        prepared$cohort, refresh_lifestyle = TRUE)
for (name in c("participants_with_temp.csv", "temperature.csv")) {
  rel <- file.path(environment_dir, name)
  stage_cutoff_phenotypes(project_path(rel), file.path(run_root, rel), prepared$cohort)
}
reference_inputs <- c(
  "data/raw/turkana_mvpa_8Mar2024.txt",
  file.path(framingham_dir, "cvd_risk_results_male_female.csv"),
  file.path(framingham_dir, "turkana_apoe_19Aug2025.txt"),
  "data/meta_analysis/raw/Meta_analysis_Frozen_April_2025.csv"
)
for (rel in reference_inputs) {
  if (file.exists(project_path(rel))) {
    dest <- file.path(run_root, rel)
    ensure_dirs(dirname(dest))
    if (!file.copy(project_path(rel), dest)) stop("Could not stage input ", rel)
  }
}
stopifnot(identical(raw_before, tools::md5sum(merged_input)))

Sys.setenv(JULY_2026_PIPELINE_ROOT = run_root, JULY_RUN_META_FIRST = "1",
           JULY_RUN_STORY_PLOTS = "1", JULY_RUN_COMBINED_FIGURES = "1")
setwd(run_root)
source("run_all.R")
if (any(report$status != "completed")) {
  stop("Some requested modules did not finish. See ", file.path(run_root, "logs/module_execution_report.csv"),
       call. = FALSE)
}
