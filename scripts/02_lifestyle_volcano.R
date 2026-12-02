.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 02_lifestyle_volcano.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

with_analysis_dir("lifestyle_volcano", {
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 236, 529)
  # Canonical reporting contrast for the unified pipeline is Urban minus Rural.
  # The archived block fits Rural minus Urban; reversing the coefficient and t
  # statistic changes only parameterization, not fitted values or p-values.
  anova_results <- anova_results |>
    dplyr::mutate(
      coef = -coef,
      t_value = -t_value,
      reference_group = "Rural",
      comparison_group = "Urban",
      contrast = "Urban - Rural",
      outcome_scale = "log10-transformed, z-standardized processed abundance",
      multiplicity_family = "all lipoprotein traits in this volcano scan"
    )

  # The archived selector omitted XXL and XS prefixed traits. Refit only those
  # omitted traits with the identical model and HC3 inference, then correct the
  # complete family together.
  extreme_data <- Data_for_NMR_ANALYSIS |>
    dplyr::select(lifestyle_group_MW, Age, Sex,
                  dplyr::matches("^(XXL|XS)_(HDL|LDL|VLDL|IDL)_.+")) |>
    tidyr::pivot_longer(-c(lifestyle_group_MW, Age, Sex),
                        names_to = "Molecule", values_to = "Value") |>
    dplyr::mutate(
      lifestyle_group_MW = factor(lifestyle_group_MW, levels = c("Rural", "Urban")),
      SubClass = dplyr::case_when(
        stringr::str_detect(Molecule, "^XXL_") ~ "Extra Extra Large",
        stringr::str_detect(Molecule, "^XS_") ~ "Extra Small"),
      Lipoprotein = dplyr::case_when(
        stringr::str_detect(Molecule, "VLDL") ~ "VLDL",
        stringr::str_detect(Molecule, "(^|_)LDL") ~ "LDL",
        stringr::str_detect(Molecule, "HDL") ~ "HDL",
        stringr::str_detect(Molecule, "IDL") ~ "IDL"),
      Particle = dplyr::case_when(
        stringr::str_detect(Molecule, "_P$") ~ "No. of Particles",
        stringr::str_detect(Molecule, "_C$") ~ "Cholesterol",
        stringr::str_detect(Molecule, "_TG$") ~ "Triglycerides",
        stringr::str_detect(Molecule, "_PL$") ~ "Phospholipids",
        stringr::str_detect(Molecule, "_CE$") ~ "Cholesterol Ester",
        stringr::str_detect(Molecule, "_FC$") ~ "Free Cholesterol",
        stringr::str_detect(Molecule, "_L$") ~ "Total Lipids",
        TRUE ~ "Other"),
      Full_Class = paste(SubClass, Lipoprotein, Particle, sep = "_")) |>
    dplyr::filter(!is.na(Value), !is.na(Lipoprotein))

  extreme_results <- extreme_data |>
    dplyr::group_by(Full_Class) |>
    dplyr::group_split() |>
    purrr::map_dfr(function(df) {
      d <- df |> dplyr::select(Value, lifestyle_group_MW, Age, Sex) |>
        tidyr::drop_na() |> droplevels()
      counts <- table(d$lifestyle_group_MW)
      nr <- if ("Rural" %in% names(counts)) unname(counts["Rural"]) else 0
      nu <- if ("Urban" %in% names(counts)) unname(counts["Urban"]) else 0
      if (nrow(d) < 5 || nr < 2 || nu < 2) return(tibble::tibble(
        Full_Class=unique(df$Full_Class), coef=NA_real_, t_value=NA_real_,
        p_value=NA_real_, N=nrow(d), n_Urban=nu, n_Rural=nr))
      fit <- stats::lm(Value ~ lifestyle_group_MW + splines::ns(Age, df=3) + Sex, data=d)
      ct <- lmtest::coeftest(fit, vcov.=sandwich::vcovHC(fit, type="HC3"))
      tibble::tibble(Full_Class=unique(df$Full_Class),
        coef=ct["lifestyle_group_MWUrban","Estimate"],
        t_value=ct["lifestyle_group_MWUrban","t value"],
        p_value=ct["lifestyle_group_MWUrban","Pr(>|t|)"], N=nrow(d),
        n_Urban=nu, n_Rural=nr)
    })
  if (nrow(extreme_results)) {
    extreme_results <- extreme_results |>
      dplyr::mutate(reference_group="Rural", comparison_group="Urban",
        contrast="Urban - Rural",
        outcome_scale="log10-transformed, z-standardized processed abundance",
        multiplicity_family="all lipoprotein traits in this volcano scan")
    anova_results <- dplyr::bind_rows(anova_results, extreme_results) |>
      dplyr::distinct(Full_Class, .keep_all=TRUE) |>
      dplyr::mutate(p_adj=stats::p.adjust(p_value, method="bonferroni"))
  }

  # Rebuild the volcano input using the canonical coefficient direction.
  volcano_df <- anova_results |>
    dplyr::mutate(NegLogP=-log10(p_value), Sig_raw=p_value < 0.05,
      Sig_corrected=p_adj < 0.05,
      Beta_direction=dplyr::case_when(!Sig_corrected ~ "Not Significant",
                                      coef > 0 ~ "Urban", coef < 0 ~ "Rural",
                                      TRUE ~ "Not Significant"))
  raw_cutoff <- 0.05
  corrected_raw_cutoff <- 0.05 / nrow(anova_results)
  corrected_label <- paste0("Bonferroni p = ", signif(corrected_raw_cutoff, 2))

  # Reuse the authoritative selective-label plot block with only its sign rules
  # changed to the canonical Urban-minus-Rural contrast.
  .plot_lines <- readLines(project_path("scripts","original","NMR_Volcanoes_Apr_2026.R"))[
    3876:4032]
  .plot_code <- paste(.plot_lines, collapse="\n")
  .plot_code <- sub("Sig_corrected, coef > 0,", "Sig_corrected, coef < 0,",
                    .plot_code, fixed=TRUE)
  .plot_code <- gsub("Lipoprotein == \"LDL\" & coef < 0 & Sig_corrected",
                     "Lipoprotein == \"LDL\" & coef > 0 & Sig_corrected",
                     .plot_code, fixed=TRUE)
  .plot_code <- sub('x = "Beta coefficient"',
                    'x = "Adjusted regression coefficient (Urban − Rural)"',
                    .plot_code, fixed=TRUE)
  eval(parse(text=.plot_code), envir=environment())
  ensure_dirs(c("figures", "tables", "plot_data", "model_results"))
  file.rename("Clean_volcano_key_lipoproteins_plus_rural_HDL.png", file.path("figures", "lifestyle_volcano_rural_vs_urban_hc3_bonferroni_selective_labels.png"))
  if (file.exists("Tidy_volcano_shapes_subclass_labels.png")) file.rename("Tidy_volcano_shapes_subclass_labels.png", file.path("figures", "lifestyle_volcano_all_significant_labels_reference.png"))
  utils::write.csv(anova_results, file.path("model_results", "lifestyle_volcano_hc3_spline_age_sex_bonferroni.csv"), row.names = FALSE)
  utils::write.csv(plot_df_clean, file.path("plot_data", "lifestyle_volcano_plot_data.csv"), row.names = FALSE)
  utils::write.csv(label_df_clean, file.path("plot_data", "lifestyle_volcano_selected_labels.csv"), row.names = FALSE)
  utils::write.csv(STAT_data, file.path("plot_data", "lifestyle_volcano_exact_processed_input.csv"), row.names = FALSE)
})
write_analysis_manifest("lifestyle_volcano", "NMR_Volcanoes_Apr_2026.R final volcano block")
