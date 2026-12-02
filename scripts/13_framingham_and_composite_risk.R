.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 13_framingham_and_composite_risk.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=FALSE)

if (!exists("framingham_data",inherits=FALSE)) {
  .framingham_input <- project_path("data","processed","framingham_two_group_analysis_dataset.rds")
  assert_required_files(.framingham_input)
  framingham_data <- readRDS(.framingham_input)
}
assert_columns(framingham_data,c("Framingham_10yr_CVD_Risk","composite_score","lifestyle_group_MW","Age","Sex"),"processed Framingham analysis data")

with_analysis_dir("framingham_and_composite_risk", {
  ensure_dirs(c("figures","tables","plot_data","model_results"))
  d <- framingham_data |> dplyr::mutate(Age=as.numeric(Age),Sex=factor(Sex),lifestyle_group_MW=factor(lifestyle_group_MW,levels=c("Rural","Urban")))
  fit_f <- lm(Framingham_10yr_CVD_Risk ~ lifestyle_group_MW + Age + Sex,d)
  fit_c <- glm(composite_score ~ lifestyle_group_MW + Age + Sex,family=quasibinomial("logit"),data=d)
  em_f <- emmeans::emmeans(fit_f,~lifestyle_group_MW); em_c <- emmeans::emmeans(fit_c,~lifestyle_group_MW,type="response")
  utils::write.csv(broom::tidy(fit_f,conf.int=TRUE),file.path("model_results","framingham_rural_urban_age_sex_model.csv"),row.names=FALSE)
  utils::write.csv(broom::tidy(fit_c,conf.int=TRUE),file.path("model_results","composite_risk_rural_urban_quasibinomial_model.csv"),row.names=FALSE)
  utils::write.csv(as.data.frame(em_f),file.path("plot_data","framingham_adjusted_emmeans.csv"),row.names=FALSE)
  utils::write.csv(as.data.frame(em_c),file.path("plot_data","composite_risk_adjusted_emmeans.csv"),row.names=FALSE)
  long <- tidyr::pivot_longer(d,c(Framingham_10yr_CVD_Risk,composite_score),names_to="outcome",values_to="value")
  utils::write.csv(long,file.path("plot_data","risk_distribution_plot_data.csv"),row.names=FALSE)
  p <- ggplot2::ggplot(long,ggplot2::aes(value,fill=lifestyle_group_MW))+ggplot2::geom_density(alpha=.35)+ggplot2::facet_wrap(~outcome,scales="free")+ggplot2::scale_fill_manual(values=c(Rural=RURAL_COLOR,Urban=URBAN_COLOR))+theme_publication()+ggplot2::theme(panel.grid=ggplot2::element_blank(),panel.border=ggplot2::element_rect(fill=NA,color="black"),legend.position="top")
  ggplot2::ggsave(file.path("figures","framingham_and_composite_risk_rural_vs_urban_distributions.png"),p,width=9,height=4,dpi=300)
})
write_analysis_manifest("framingham_and_composite_risk", "Framingham_CVD_Risk_and_CLEAN_Data_for_downstream.R corrected")
