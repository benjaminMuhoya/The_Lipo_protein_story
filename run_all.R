root <- normalizePath(getwd(),mustWork=TRUE)
Sys.setenv(JULY_2026_PIPELINE_ROOT=root)
source(file.path(root,"R","project_helpers.R"))
ensure_dirs(c(project_path("logs"),project_path("results"),project_path("data","processed")))
raw_files <- c(list.files(project_path("data","raw"),recursive=TRUE,full.names=TRUE), list.files(project_path("data","meta_analysis","raw"),recursive=TRUE,full.names=TRUE))
raw_before <- tools::md5sum(raw_files)
modules <- c("00_setup.R","01_data_preparation.R","02_lifestyle_volcano.R","03_interaction_analyses.R","04_field_nmr_correlations.R","05_subclass_abundance.R","06_fatty_acid_analysis.R","07_bootstrap_analysis.R","08_physical_activity.R","09_lipoprotein_composition.R","10_marker_correlation_heatmaps.R","11_inflammation.R","12_framingham_data_preparation.R","13_framingham_and_composite_risk.R","14_risk_metabolite_associations.R","15_mediation_marker_to_metabolite.R","17_environmental_linkage.R","18_external_subclass_comparisons.R","19_apoe_homozygous_nmr.R","20_volcano_trait_boxplots.R","21_lipoprotein_cargo_enrichment.R","22_subclass_particle_number_lifestyle.R","23_meta_pairwise_cohens_d.R","24_meta_population_lipid_distributions.R","25_meta_population_clustering.R","26_meta_geographic_analysis.R","29_meta_cross_cohort_heritability.R","34_dietary_pca.R","35_cetp_regional_association_plots.R","35_target_food_compact_vertical_smd_plot.R","36_tg_locus_allele_frequencies.R","36_target_food_grouped_compact_vertical_smd_plot.R")
if (identical(Sys.getenv("JULY_RUN_META_FIRST", unset = "0"), "1")) {
  is_meta <- grepl("^[0-9]+_meta_", modules)
  modules <- c(modules[is_meta], modules[!is_meta])
}
story_plots <- c("37_lifestyle_metric_stacked_histograms.R", "38_sclqt_nmr_correlation_overview.R")
combined_figures <- "31_build_combined_manuscript_figures.R"
optional_modules <- c(story_plots, combined_figures)
requested <- trimws(strsplit(Sys.getenv("JULY_2026_MODULES", unset=""), ",", fixed=TRUE)[[1]])
requested <- requested[nzchar(requested)]
if (identical(Sys.getenv("JULY_RUN_STORY_PLOTS", unset="0"), "1")) {
  modules <- c(modules, story_plots)
}
if (identical(Sys.getenv("JULY_RUN_COMBINED_FIGURES", unset="0"), "1")) {
  modules <- c(modules, combined_figures)
}
if (length(requested)) {
  modules <- unique(c(modules, optional_modules))
  keep <- modules %in% requested | sub("_.*$", "", modules) %in% requested
  if (!any(keep)) stop("JULY_2026_MODULES did not match a module number or filename")
  modules <- modules[keep]
}
log_con <- file(project_path("logs","pipeline_console.log"),open="wt"); sink(log_con,type="output",split=TRUE); sink(log_con,type="message")
on.exit({sink(type="message");sink(type="output");close(log_con)},add=TRUE)
module_prerequisite <- function(script) {
  if (identical(script, "34_dietary_pca.R")) {
    audit_dir <- project_path("results", "dietary_variable_audit")
    audit_inputs <- file.path(audit_dir, c("dietary_variable_audit.xlsx", "dietary_variables_primary.csv"))
    if (!any(file.exists(audit_inputs))) {
      return("Missing dietary audit. Run `python3 scripts/33_dietary_variable_audit.py` first.")
    }
  }
  required <- switch(script,
    "35_target_food_compact_vertical_smd_plot.R" = project_path("results","diet_pca","all_foods_descriptive_plot","all_foods_descriptive_weekly_frequency_target_foods_ranked_smd_plot_data.csv"),
    "36_tg_locus_allele_frequencies.R" = project_path("results","CEPTresults","region_bonferroni_summary","cetp_region_significant_snps_plotted.csv"),
    "36_target_food_grouped_compact_vertical_smd_plot.R" = project_path("results","diet_pca","all_foods_descriptive_plot","all_foods_descriptive_rural_urban_descriptive_summary.csv"),
    character()
  )
  if (identical(script,"35_cetp_regional_association_plots.R")) {
    association_files <- Sys.glob(project_path("results","CEPTresults","*","*_LMM.assoc.txt"))
    if (!length(association_files)) return("Missing allele-frequency/GEMMA association files under results/CEPTresults/<trait>/.")
  }
  missing <- required[!file.exists(required)]
  if (!length(missing)) return("")
  prefix <- if (identical(script,"36_tg_locus_allele_frequencies.R")) {
    "Missing allele-frequency prerequisite; run 35_cetp_regional_association_plots.R first: "
  } else {
    "Missing prerequisite output: "
  }
  paste0(prefix,paste(missing,collapse=", "))
}
run_module <- function(script) {
  message_text <- module_prerequisite(script)
  if (!nzchar(message_text)) return(safe_module(sub("_.*$", "", script),script))
  timestamp <- format(Sys.time(),"%Y-%m-%dT%H:%M:%S%z")
  message("SKIPPED ",script,": ",message_text)
  data.frame(module=sub("_.*$", "", script),script=script,status="skipped_missing_prerequisite",started=timestamp,finished=timestamp,message=message_text,stringsAsFactors=FALSE)
}
report <- do.call(rbind,lapply(modules,run_module))
raw_after <- tools::md5sum(raw_files)
if (!identical(raw_before,raw_after)) stop("A raw input changed during execution")
utils::write.csv(report,project_path("logs","module_execution_report.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),project_path("logs","session_info.txt"))
outputs <- list.files(project_path("results"),recursive=TRUE,full.names=TRUE)
manifest <- data.frame(path=sub(paste0("^",project_root(),"/"),"",outputs),bytes=file.info(outputs)$size,md5=unname(tools::md5sum(outputs)),stringsAsFactors=FALSE)
utils::write.csv(manifest,project_path("logs","output_manifest.csv"),row.names=FALSE)
source(project_path("tests","test_static.R")); source(project_path("tests","test_bootstrap_equivalence.R"))
print(report)
