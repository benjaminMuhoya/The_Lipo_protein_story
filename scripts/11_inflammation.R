.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 11_inflammation.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)
source(file.path(.local_root, "R", "figure_theme.R"))

with_analysis_dir("inflammation", {
  ensure_dirs(c("figures", "tables", "plot_data", "model_results"))
  marker_candidates <- c("Albumin", "GlycA", "LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml", "COLO_C_REACTIVE_PROTEIN_mg/L")
  markers <- intersect(marker_candidates, names(Data_for_NMR_ANALYSIS))
  if (!length(markers)) stop("No retained inflammation marker columns found")
  long <- tidyr::pivot_longer(dplyr::select(Data_for_NMR_ANALYSIS, lifestyle_group_MW, Age, Sex, dplyr::all_of(markers)),
                              dplyr::all_of(markers), names_to = "marker", values_to = "value")
  marker_labels <- c(Albumin="Albumin",GlycA="GlycA",`COLO_C_REACTIVE_PROTEIN_mg/L`="CRP",LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml="LBP")
  summary_tab <- dplyr::summarise(dplyr::group_by(long, marker, lifestyle_group_MW), N = sum(!is.na(value)), mean = mean(value, na.rm=TRUE), sd=sd(value,na.rm=TRUE), median=median(value,na.rm=TRUE), .groups="drop")
  models <- purrr::map_dfr(markers, function(m) {
    d <- dplyr::select(Data_for_NMR_ANALYSIS, value=dplyr::all_of(m), lifestyle_group_MW, Age, Sex) |> tidyr::drop_na()
    fit <- lm(value ~ lifestyle_group_MW + Age + Sex, d)
    broom::tidy(fit) |> dplyr::filter(term == "lifestyle_group_MWUrban") |> dplyr::mutate(marker=m, N=nrow(d))
  }) |> dplyr::mutate(p_fdr=p.adjust(p.value,"fdr"))
  utils::write.csv(summary_tab, file.path("tables","inflammation_rural_urban_summary_statistics.csv"),row.names=FALSE)
  utils::write.csv(models, file.path("model_results","inflammation_rural_urban_age_sex_adjusted_fdr.csv"),row.names=FALSE)
  utils::write.csv(long, file.path("plot_data","inflammation_distribution_plot_data.csv"),row.names=FALSE)
  ann <- models |> dplyr::mutate(label=paste0("β = ",sprintf("%.2f",estimate),"\np = ",format.pval(p.value,digits=2,eps=.001))) |> dplyr::left_join(long |> dplyr::group_by(marker) |> dplyr::summarise(y=max(value,na.rm=TRUE)+.10*diff(range(value,na.rm=TRUE)),.groups="drop"),by="marker")
  p <- ggplot2::ggplot(long, ggplot2::aes(lifestyle_group_MW,value,fill=lifestyle_group_MW))+ggplot2::geom_violin(trim=FALSE,alpha=.7,color=NA)+ggplot2::geom_boxplot(width=.15,outlier.shape=NA,alpha=.9,color="black")+ggplot2::geom_jitter(width=.12,alpha=.20,size=.7)+ggplot2::geom_text(data=ann,ggplot2::aes(x=1.5,y=y,label=label),inherit.aes=FALSE,fontface="bold",size=3.2)+ggplot2::facet_wrap(~marker,scales="free_y",labeller=ggplot2::as_labeller(marker_labels))+ggplot2::scale_fill_manual(values=c(Rural=RURAL_COLOR,Urban=URBAN_COLOR),name="Lifestyle")+ggplot2::labs(title="Inflammation markers by lifestyle",x=NULL,y="Scaled concentration")+theme_publication()+ggplot2::theme(plot.title=ggplot2::element_text(hjust=.5))
  save_publication_plot(p,file.path("figures","inflammation_markers_rural_vs_urban"),size="faceted_multipanel",width=10,height=7,dpi=300)

  # Retain the older adjusted marker→metabolite positive/negative summaries.
  metabolite_vars <- intersect(metabolite_cols, names(Data_for_NMR_ANALYSIS))
  assoc <- purrr::map_dfr(markers, function(marker) purrr::map_dfr(metabolite_vars, function(metab) {
    dd <- Data_for_NMR_ANALYSIS |> dplyr::select(y=dplyr::all_of(metab), marker_value=dplyr::all_of(marker), lifestyle_group_MW, Age, Sex) |> tidyr::drop_na()
    if (nrow(dd) < 10 || stats::sd(dd$y) == 0 || stats::sd(dd$marker_value) == 0) return(NULL)
    fit <- stats::lm(y ~ marker_value + lifestyle_group_MW + lifestyle_group_MW:Sex + Age + Sex, data=dd)
    broom::tidy(fit) |> dplyr::filter(term=="marker_value") |> dplyr::mutate(marker=marker,metabolite=metab,N=nrow(dd))
  })) |> dplyr::group_by(marker) |> dplyr::mutate(p_fdr=p.adjust(p.value,"fdr"),direction=ifelse(estimate>0,"Positive","Negative")) |> dplyr::ungroup()
  hits <- assoc |> dplyr::filter(p_fdr < .05)
  utils::write.csv(assoc,file.path("model_results","inflammation_to_metabolite_all_adjusted_associations_fdr.csv"),row.names=FALSE)
  utils::write.csv(hits |> dplyr::filter(direction=="Positive"),file.path("tables","inflammation_positive_associations_fdr.csv"),row.names=FALSE)
  utils::write.csv(hits |> dplyr::filter(direction=="Negative"),file.path("tables","inflammation_negative_associations_fdr.csv"),row.names=FALSE)
  membership <- hits |> dplyr::distinct(direction,marker,metabolite) |> dplyr::mutate(present=1L) |> tidyr::pivot_wider(names_from=marker,values_from=present,values_fill=0)
  utils::write.csv(membership,file.path("tables","inflammation_association_overlap_membership.csv"),row.names=FALSE)
  for (dirn in c("Positive","Negative")) {
    sets <- split(hits$metabolite[hits$direction==dirn], hits$marker[hits$direction==dirn]); sets <- lapply(sets,unique)
    if (length(sets) >= 2 && requireNamespace("ggVennDiagram",quietly=TRUE)) {
      vp <- ggVennDiagram::ggVennDiagram(sets,label="count",label_alpha=0)+ggplot2::ggtitle(paste(dirn,"inflammation-marker association overlap"))+theme_publication()+ggplot2::theme(axis.line=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),axis.text=ggplot2::element_blank(),axis.title=ggplot2::element_blank(),plot.title=ggplot2::element_text(hjust=.5))
      save_publication_plot(vp,file.path("figures",paste0("inflammation_",tolower(dirn),"_association_overlap")),size="standard_single",width=8,height=7,dpi=300)
    }
  }
})
write_analysis_manifest("inflammation", "NMR_2025.R unique inflammation analyses; standardized Rural/Urban")
