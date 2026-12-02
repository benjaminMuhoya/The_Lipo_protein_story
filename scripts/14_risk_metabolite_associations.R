.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 14_risk_metabolite_associations.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=FALSE)

if (!exists("framingham_data",inherits=FALSE)) {
  .framingham_input <- project_path("data","processed","framingham_two_group_analysis_dataset.rds")
  assert_required_files(.framingham_input)
  framingham_data <- readRDS(.framingham_input)
}
assert_columns(framingham_data,c("Framingham_10yr_CVD_Risk","composite_score","lifestyle_group_MW","Age","Sex"),"processed Framingham analysis data")
if (!length(grep("^Nightingale_NMR_",names(framingham_data)))) stop("Processed Framingham analysis data contains no Nightingale NMR variables",call.=FALSE)

with_analysis_dir("risk_metabolite_associations", {
  ensure_dirs(c("figures","tables","plot_data","model_results"))
  nmr <- grep("^Nightingale_NMR_",names(framingham_data),value=TRUE)
  run <- function(outcome,family="gaussian") purrr::map_dfr(nmr,function(m){ d <- framingham_data |> dplyr::select(y=dplyr::all_of(outcome),x=dplyr::all_of(m),Age,Sex,lifestyle_group_MW) |> dplyr::mutate(y=suppressWarnings(as.numeric(as.character(y))),x=suppressWarnings(as.numeric(as.character(x))),Age=suppressWarnings(as.numeric(as.character(Age)))) |> tidyr::drop_na(); if(nrow(d)<10 || sd(d$x)==0) return(NULL); d$x <- as.numeric(scale(d$x)); fit <- if(family=="quasi") glm(y~x+Age+Sex+lifestyle_group_MW,family=quasibinomial(),data=d) else lm(y~x+Age+Sex+lifestyle_group_MW,data=d); broom::tidy(fit,conf.int=TRUE) |> dplyr::filter(term=="x") |> dplyr::mutate(metabolite=m,N=nrow(d),outcome=outcome,effect_scale="per 1-SD higher metabolite")})
  res <- dplyr::bind_rows(run("Framingham_10yr_CVD_Risk"),run("composite_score","quasi")) |> dplyr::group_by(outcome) |> dplyr::mutate(p_fdr=p.adjust(p.value,"fdr"),neglog10p=-log10(p.value),direction=ifelse(estimate>0,"Positive","Negative")) |> dplyr::ungroup()
  utils::write.csv(res,file.path("model_results","risk_metabolite_age_sex_lifestyle_adjusted_fdr.csv"),row.names=FALSE)
  utils::write.csv(res,file.path("plot_data","risk_metabolite_volcano_plot_data.csv"),row.names=FALSE)
  ranked <- res |> dplyr::group_by(outcome,direction) |> dplyr::arrange(p.value,dplyr::desc(abs(estimate)),.by_group=TRUE) |> dplyr::slice_head(n=20) |> dplyr::ungroup() |> dplyr::mutate(label=stringr::str_remove(metabolite,"^Nightingale_NMR_"))
  utils::write.csv(ranked,file.path("plot_data","risk_metabolite_top20_each_direction_plot_data.csv"),row.names=FALSE)
  p <- ggplot2::ggplot(ranked,ggplot2::aes(estimate,stats::reorder(label,estimate),color=direction))+ggplot2::geom_vline(xintercept=0,color="grey50",linetype="dashed")+ggplot2::geom_errorbarh(ggplot2::aes(xmin=conf.low,xmax=conf.high),height=0,linewidth=.7)+ggplot2::geom_point(size=2.5)+ggplot2::facet_grid(outcome~direction,scales="free",space="free_y")+ggplot2::scale_color_manual(values=c(Positive="#7B2CBF",Negative="#007C91"))+ggplot2::labs(x="Adjusted estimate per 1-SD higher metabolite",y=NULL,color="Risk association")+theme_publication(base_size=11)+ggplot2::theme(panel.grid=ggplot2::element_blank(),panel.border=ggplot2::element_rect(fill=NA,color="black"),strip.text=ggplot2::element_text(face="bold"),legend.position="top")
  ggplot2::ggsave(file.path("figures","risk_metabolite_top20_positive_negative_adjusted_coefficients.png"),p,width=13,height=14,dpi=300)
  overlap_sets <- split(ranked$label,ranked$outcome); overlap_sets <- lapply(overlap_sets,unique)
  overlap_members <- data.frame(metabolite=sort(unique(unlist(overlap_sets)))) |> dplyr::mutate(Framingham=metabolite %in% overlap_sets[["Framingham_10yr_CVD_Risk"]],Composite=metabolite %in% overlap_sets[["composite_score"]])
  utils::write.csv(overlap_members,file.path("tables","risk_top_metabolite_overlap_membership.csv"),row.names=FALSE)
  fset <- overlap_sets[["Framingham_10yr_CVD_Risk"]]; cset <- overlap_sets[["composite_score"]]; only_f<-length(setdiff(fset,cset)); both<-length(intersect(fset,cset)); only_c<-length(setdiff(cset,fset))
  circle <- function(cx,cy,r=1.35) data.frame(x=cx+r*cos(seq(0,2*pi,length.out=300)),y=cy+r*sin(seq(0,2*pi,length.out=300)))
  cf<-circle(-.75,0); cc<-circle(.75,0)
  pv<-ggplot2::ggplot()+ggplot2::geom_polygon(data=cf,ggplot2::aes(x,y),fill="#007C91",alpha=.42,color="#005B6B",linewidth=1)+ggplot2::geom_polygon(data=cc,ggplot2::aes(x,y),fill="#7B2CBF",alpha=.42,color="#551A8B",linewidth=1)+ggplot2::annotate("text",x=-1.25,y=0,label=only_f,size=8,fontface="bold")+ggplot2::annotate("text",x=0,y=0,label=both,size=8,fontface="bold")+ggplot2::annotate("text",x=1.25,y=0,label=only_c,size=8,fontface="bold")+ggplot2::annotate("text",x=-.75,y=1.65,label="Framingham risk",size=5,fontface="bold",color="#005B6B")+ggplot2::annotate("text",x=.75,y=-1.65,label="Composite risk",size=5,fontface="bold",color="#551A8B")+ggplot2::coord_fixed(xlim=c(-2.4,2.4),ylim=c(-2,2),clip="off")+ggplot2::labs(title="Overlap of top risk-associated metabolites",subtitle="Top 20 positive and top 20 negative associations per outcome")+theme_publication_void()+ggplot2::theme(plot.title=ggplot2::element_text(face="bold",hjust=.5,size=16),plot.subtitle=ggplot2::element_text(hjust=.5,size=11),plot.background=ggplot2::element_rect(fill="white",color=NA))
  ggplot2::ggsave(file.path("figures","risk_top_metabolite_overlap_venn.png"),pv,width=8,height=6,dpi=300,bg="white")
})
write_analysis_manifest("risk_metabolite_associations", "NMR_2025.R unique CVD/composite associations; corrected two-group naming")
