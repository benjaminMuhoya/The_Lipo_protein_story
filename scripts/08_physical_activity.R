.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 08_physical_activity.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

with_analysis_dir("physical_activity", {
  assert_required_files(project_path("data", "raw", "turkana_mvpa_8Mar2024.txt"))
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 1968, 2073)
  ensure_dirs(c("tables", "plot_data", "model_results"))
  utils::write.csv(plot_df, file.path("plot_data", "water_activity_rural_urban_plot_data.csv"), row.names = FALSE)
  wt <- stats::wilcox.test(water_activity_score ~ lifestyle_group_MW, data=plot_df)
  utils::write.csv(broom::tidy(wt),file.path("model_results","water_activity_rural_vs_urban_wilcoxon.csv"),row.names=FALSE)
  ensure_dirs("figures")
  ann <- if(wt$p.value < .001) "Wilcoxon p < 0.001" else paste0("Wilcoxon p = ",format.pval(wt$p.value,digits=2))
  p_activity <- ggplot2::ggplot(plot_df,ggplot2::aes(lifestyle_group_MW,water_activity_score,fill=lifestyle_group_MW))+
    ggplot2::geom_violin(trim=FALSE,alpha=.7,color=NA)+ggplot2::geom_boxplot(width=.15,outlier.shape=NA,alpha=.9,color="black")+
    ggplot2::geom_jitter(width=.12,alpha=.20,size=.7)+ggplot2::annotate("text",x=1.5,y=max(plot_df$water_activity_score,na.rm=TRUE)*1.08,label=ann,fontface="bold",size=4)+
    ggplot2::scale_fill_manual(values=c(Rural=RURAL_COLOR,Urban=URBAN_COLOR))+ggplot2::labs(title="Water collection activity by lifestyle",x=NULL,y="Water activity score")+
    theme_publication(base_size=13)+ggplot2::theme(panel.grid=ggplot2::element_blank(),panel.border=ggplot2::element_rect(color="black",fill=NA,linewidth=.6),legend.position="none",plot.title=ggplot2::element_text(face="bold",hjust=.5))
  ggplot2::ggsave(file.path("figures","physical_activity_water_collection_rural_vs_urban.png"),p_activity,width=6,height=5,dpi=300,bg="white")
})
write_analysis_manifest("physical_activity", "NMR_Volcanoes_Apr_2026.R")
