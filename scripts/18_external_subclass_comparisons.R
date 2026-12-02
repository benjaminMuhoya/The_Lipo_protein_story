.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 18_external_subclass_comparisons.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=FALSE)

with_analysis_dir("external_subclass_comparisons", {
  ensure_dirs(c("figures","tables","plot_data"))
  hk <- data.frame(SubClass=c("Extra Large","Large","Medium","Small"),Mean_Value=c(.26,1.4,4.9,15),SD=c(.11,.9,1.2,1.9)) |> dplyr::mutate(Percentage=100*Mean_Value/sum(Mean_Value))
  ldl <- data.frame(SubClass=rep(c("LDL-1","LDL-2","LDL-3","LDL-4"),2),Mean_Value=c(34.6,24.9,5.5,.9,33.8,15.6,2.3,.04),SD=c(10.6,10.1,6.7,2.9,8.1,9.5,3.3,.2),Group=rep(c("Patients","Controls"),each=4)) |> dplyr::group_by(Group) |> dplyr::mutate(Percentage=100*Mean_Value/sum(Mean_Value)) |> dplyr::ungroup()
  utils::write.csv(hk,file.path("tables","hong_kong_hdl_subclass_summary.csv"),row.names=FALSE); utils::write.csv(ldl,file.path("tables","external_ldl_patient_control_subclass_summary.csv"),row.names=FALSE)
  p1 <- ggplot2::ggplot(hk,ggplot2::aes("",Percentage,fill=SubClass))+ggplot2::geom_col(color="white")+ggplot2::coord_polar(theta="y")+ggplot2::scale_fill_manual(values=HDL_subclass_colors)+theme_publication_void()+ggplot2::labs(title="Hong Kong HDL subclass distribution")
  p2 <- ggplot2::ggplot(ldl,ggplot2::aes("",Percentage,fill=SubClass))+ggplot2::geom_col(color="white")+ggplot2::coord_polar(theta="y")+ggplot2::facet_wrap(~Group)+theme_publication_void()+ggplot2::labs(title="External LDL subclass distribution")
  ggplot2::ggsave(file.path("figures","hong_kong_hdl_subclass_distribution.png"),p1,width=7,height=6,dpi=300); ggplot2::ggsave(file.path("figures","external_ldl_patients_vs_controls_subclass_distribution.png"),p2,width=9,height=5,dpi=300)
})
write_analysis_manifest("external_subclass_comparisons","NMR_2025.R unique published-summary comparisons")
