.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_file <- if (length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(
    if (nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),
    getwd(), dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root))
  stop("Cannot locate project root for 22_subclass_particle_number_lifestyle.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=FALSE)
source(file.path(.local_root, "R", "figure_theme.R"))

with_analysis_dir("subclass_particle_number_lifestyle", {
  ensure_dirs(c("figures","tables","plot_data","model_results","diagnostics"))

  subclass_order <- c("XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL",
                      "IDL","L_LDL","M_LDL","S_LDL","XL_HDL","L_HDL","M_HDL","S_HDL")
  volcano_file <- project_path("results","lifestyle_volcano","model_results",
    "lifestyle_volcano_hc3_spline_age_sex_bonferroni.csv")
  if (!file.exists(volcano_file)) stop(
    "Required authoritative volcano results are missing: ",volcano_file,
    ". Run scripts/02_lifestyle_volcano.R first.",call.=FALSE)
  volcano <- utils::read.csv(volcano_file,check.names=FALSE)
  assert_columns(volcano,c("Full_Class","coef","t_value","p_value","p_adj","N",
    "n_Urban","n_Rural","reference_group","contrast"),"authoritative volcano results")
  volcano$p_fdr_bh <- stats::p.adjust(volcano$p_value,method="BH")

  volcano_names <- c(
    XXL_VLDL="Extra Extra Large_VLDL_No. of Particles",
    XL_VLDL="Extra Large_VLDL_No. of Particles", L_VLDL="Large_VLDL_No. of Particles",
    M_VLDL="Medium_VLDL_No. of Particles", S_VLDL="Small_VLDL_No. of Particles",
    XS_VLDL="Extra Small_VLDL_No. of Particles", IDL="Whole_IDL_No. of Particles",
    L_LDL="Large_LDL_No. of Particles", M_LDL="Medium_LDL_No. of Particles",
    S_LDL="Small_LDL_No. of Particles", XL_HDL="Extra Large_HDL_No. of Particles",
    L_HDL="Large_HDL_No. of Particles", M_HDL="Medium_HDL_No. of Particles",
    S_HDL="Small_HDL_No. of Particles")
  missing <- setdiff(unname(volcano_names),volcano$Full_Class)
  if (length(missing)) stop("Particle-number traits missing from volcano results: ",
    paste(missing,collapse=", "),call.=FALSE)

  results <- volcano |>
    dplyr::filter(Full_Class %in% unname(volcano_names)) |>
    dplyr::mutate(subclass=names(volcano_names)[match(Full_Class,volcano_names)]) |>
    dplyr::transmute(subclass,volcano_trait=Full_Class,beta=coef,t_value,p_value,
      p_bonferroni=p_adj,p_fdr_bh,N,n_Rural,n_Urban,reference_group,comparison_group,
      contrast,outcome_scale,multiplicity_family,
      std_error=abs(beta/t_value),residual_df=pmax(N-6,1),
      conf_low=beta-stats::qt(.975,residual_df)*std_error,
      conf_high=beta+stats::qt(.975,residual_df)*std_error,
      significant_bonferroni=!is.na(p_bonferroni)&p_bonferroni<.05,
      significant_fdr=!is.na(p_fdr_bh)&p_fdr_bh<.05,
      model_formula="Value ~ lifestyle + ns(Age, 3) + Sex",
      variance_estimator="HC3",
      result_source=basename(volcano_file),
      confidence_interval_note="95% CI reconstructed from saved volcano beta and HC3 t statistic; df = N - 6") |>
    dplyr::arrange(match(subclass,subclass_order))

  labels <- c(XXL_VLDL="XXL VLDL",XL_VLDL="XL VLDL",L_VLDL="L VLDL",
    M_VLDL="M VLDL",S_VLDL="S VLDL",XS_VLDL="XS VLDL",IDL="IDL",
    L_LDL="L LDL",M_LDL="M LDL",S_LDL="S LDL",XL_HDL="XL HDL",
    L_HDL="L HDL",M_HDL="M HDL",S_HDL="S HDL")
  plot_data <- results |>
    dplyr::mutate(
      family=dplyr::case_when(stringr::str_detect(subclass,"VLDL$")~"VLDL",
        subclass=="IDL"~"IDL",stringr::str_detect(subclass,"LDL$")~"LDL",
        stringr::str_detect(subclass,"HDL$")~"HDL"),
      family=factor(family,levels=c("VLDL","IDL","LDL","HDL")),
      subclass_label=unname(labels[subclass]),
      subclass_label=factor(subclass_label,levels=rev(unname(labels[subclass_order]))),
      point_color=dplyr::case_when(
        !significant_bonferroni ~ "grey70",
        beta > 0 ~ URBAN_COLOR,
        beta < 0 ~ RURAL_COLOR,
        TRUE ~ "grey70"),
      significance_label=ifelse(significant_bonferroni,
        paste0("Bonferroni P = ",formatC(p_bonferroni,format="g",digits=2)),""))

  p <- ggplot2::ggplot(plot_data,ggplot2::aes(beta,subclass_label))+
    ggplot2::geom_vline(xintercept=0,linetype="dashed",color="grey45",linewidth=.6)+
    ggplot2::geom_errorbar(ggplot2::aes(xmin=conf_low,xmax=conf_high),orientation="y",
      width=.13,color="grey55",linewidth=.7)+
    ggplot2::geom_point(ggplot2::aes(color=point_color),size=8)+
    ggplot2::geom_text(ggplot2::aes(x=conf_high,label=significance_label),hjust=-.08,size=3.2,
      color="grey20",na.rm=TRUE)+
    ggplot2::scale_color_identity()+
    ggplot2::facet_grid(family~.,scales="free_y",space="free_y")+
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(.08,.42)))+
    ggplot2::labs(
      title="Forest plot of lifestyle differences in subclass particle number",
      subtitle="Particle-number estimates extracted from the full lifestyle volcano analysis;\nBonferroni-significant traits are colored by the group with the higher value (Rural clay, Urban indigo)",
      x="Adjusted regression coefficient (Urban − Rural)",y=NULL)+
    theme_publication()+
    ggplot2::theme(plot.title=ggplot2::element_text(face="bold",size=14),
      axis.text.y=ggplot2::element_text(face="bold"),
      panel.spacing.y=grid::unit(.8,"lines"),plot.margin=ggplot2::margin(10,35,10,10))

  utils::write.csv(results,file.path("model_results",
    "subclass_particle_number_extracted_from_volcano_bonferroni.csv"),row.names=FALSE)
  utils::write.csv(results|>dplyr::filter(significant_bonferroni),file.path("tables",
    "subclass_particle_number_volcano_bonferroni_significant.csv"),row.names=FALSE)
  utils::write.csv(plot_data,file.path("plot_data",
    "subclass_particle_number_forest_plot_data.csv"),row.names=FALSE)
  utils::write.csv(data.frame(particle_traits_displayed=nrow(results),
    volcano_family_size=nrow(volcano),significant_bonferroni=sum(results$significant_bonferroni),
    reference_group="Rural",source_file=volcano_file),file.path("diagnostics",
    "subclass_particle_number_analysis_summary.csv"),row.names=FALSE)
  save_publication_plot(
    p, file.path("figures","subclass_particle_number_volcano_bonferroni_forest"),
    size = "tall_forest", width = 10.5, height = 10, dpi = 400
  )

  obsolete <- c(
    file.path("model_results","subclass_particle_number_urban_vs_rural_hc3_age_spline_sex_bh_fdr.csv"),
    file.path("tables","subclass_particle_number_urban_vs_rural_bh_fdr_significant.csv"),
    file.path("plot_data","subclass_particle_number_exact_analysis_data.rds"),
    file.path("figures","subclass_particle_number_urban_vs_rural_bh_fdr_forest.png"),
    file.path("figures","subclass_particle_number_urban_vs_rural_bh_fdr_forest.pdf"))
  unlink(obsolete[file.exists(obsolete)])
})

write_analysis_manifest("subclass_particle_number_lifestyle",
  "Authoritative lifestyle-volcano results",
  notes="Visualization-only extraction of the 14 subclass particle-number traits. No new models or multiple-testing correction. Colored points passed the volcano analysis Bonferroni correction across its full test family; significant positive betas are Urban indigo, significant negative betas are Rural clay, and nonsignificant points are grey.")
