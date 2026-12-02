# Figure-only regeneration from saved mediation results. This script does not
# source or run either mediation analysis module.
.file_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
.script_path <- if(length(.file_arg)) normalizePath(sub("^--file=","",.file_arg[1]),mustWork=TRUE) else normalizePath("scripts/support/plot_saved_mediation_results.R",mustWork=TRUE)
.root_env <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = "")
.root <- if (nzchar(.root_env)) normalizePath(.root_env, mustWork = TRUE) else {
  normalizePath(file.path(dirname(.script_path), "..", ".."), mustWork = TRUE)
}
source(file.path(.root, "R", "figure_theme.R"), local = TRUE)
.input <- file.path(.root,"results","mediation_marker_to_metabolite","diagnostics","Mediation_Bubble_Input_QCfiltered.csv")
.figure_dir <- file.path(.root,"results","mediation_marker_to_metabolite","figures")
.plot_data_dir <- file.path(.root,"results","mediation_marker_to_metabolite","plot_data")
if (!file.exists(.input)) stop("Saved mediation plotting table is missing: ",.input,call.=FALSE)
dir.create(.figure_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(.plot_data_dir,recursive=TRUE,showWarnings=FALSE)

required_packages <- c("dplyr","ggplot2","readr","stringr","scales")
missing_packages <- required_packages[!vapply(required_packages,requireNamespace,logical(1),quietly=TRUE)]
if (length(missing_packages)) stop("Missing required plotting packages: ",paste(missing_packages,collapse=", "),call.=FALSE)

saved <- readr::read_csv(.input,show_col_types=FALSE)
required_columns <- c("Metabolite","Mediator_for_plot","ACME","ACME_lower","ACME_upper","ACME_p_FDR")
missing_columns <- setdiff(required_columns,names(saved))
if (length(missing_columns)) stop("Saved mediation table is missing columns: ",paste(missing_columns,collapse=", "),call.=FALSE)

mediator_levels <- c("Unsaturation","MUFA","SFA","PUFA","DHA","Omega_3","Omega_6","Albumin","GlycA")
mediator_colors <- c(
  Unsaturation="#3B9AB2", MUFA="#E58601", SFA="#9986A5",
  PUFA="#00A08A", DHA="#B40F20", Omega_3="#78B7C5",
  Omega_6="#F2AD00", Albumin="#79402E", GlycA="#CC79A7"
)

family_from_name <- function(x) dplyr::case_when(
  stringr::str_detect(x,"(^|_)VLDL_") ~ "VLDL",
  stringr::str_detect(x,"(^|_)LDL_") & !stringr::str_detect(x,"VLDL|Clinical_|cholesterol|non_HDL|Non\\.HDL") ~ "LDL",
  stringr::str_detect(x,"(^|_)HDL_") & !stringr::str_detect(x,"Clinical_|cholesterol|non_HDL|Non\\.HDL") ~ "HDL",
  TRUE ~ NA_character_
)
subclass_rank <- function(x,family) {
  dplyr::case_when(
    family=="HDL" & stringr::str_detect(x,"^HDL_") ~ 1,
    family=="HDL" & stringr::str_detect(x,"^XL_HDL_") ~ 2,
    family=="HDL" & stringr::str_detect(x,"^L_HDL_") ~ 3,
    family=="HDL" & stringr::str_detect(x,"^M_HDL_") ~ 4,
    family=="HDL" & stringr::str_detect(x,"^S_HDL_") ~ 5,
    family=="LDL" & stringr::str_detect(x,"^LDL_") ~ 1,
    family=="LDL" & stringr::str_detect(x,"^L_LDL_") ~ 2,
    family=="LDL" & stringr::str_detect(x,"^M_LDL_") ~ 3,
    family=="LDL" & stringr::str_detect(x,"^S_LDL_") ~ 4,
    family=="VLDL" & stringr::str_detect(x,"^VLDL_") ~ 1,
    family=="VLDL" & stringr::str_detect(x,"^XXL_VLDL_") ~ 2,
    family=="VLDL" & stringr::str_detect(x,"^XL_VLDL_") ~ 3,
    family=="VLDL" & stringr::str_detect(x,"^L_VLDL_") ~ 4,
    family=="VLDL" & stringr::str_detect(x,"^M_VLDL_") ~ 5,
    family=="VLDL" & stringr::str_detect(x,"^S_VLDL_") ~ 6,
    family=="VLDL" & stringr::str_detect(x,"^XS_VLDL_") ~ 7,
    TRUE ~ 99
  )
}

plot_df <- saved |>
  dplyr::mutate(
    family=family_from_name(Metabolite),
    Mediator_for_plot=factor(Mediator_for_plot,levels=mediator_levels),
    family=factor(family,levels=c("HDL","LDL","VLDL"))
  ) |>
  dplyr::filter(!is.na(family),!is.na(Mediator_for_plot),!is.na(ACME_p_FDR),ACME_p_FDR<0.05,
                !is.na(ACME),!is.na(ACME_lower),!is.na(ACME_upper)) |>
  dplyr::mutate(
    subclass_order=subclass_rank(Metabolite,as.character(family)),
    component_order=match(stringr::str_extract(Metabolite,"(size|CE|FC|PL|TG|C|L|P)$"),c("size","P","L","C","CE","FC","PL","TG")),
    component_order=dplyr::coalesce(component_order,99L),
    neglog10_fdr=-log10(pmax(ACME_p_FDR,1e-300))
  )
if (!nrow(plot_df)) stop("No saved FDR-significant HDL, LDL, or VLDL mediation results were found.",call.=FALSE)

component_levels <- plot_df |>
  dplyr::distinct(family,Metabolite,subclass_order,component_order) |>
  dplyr::arrange(family,subclass_order,component_order,Metabolite) |>
  dplyr::pull(Metabolite) |>
  unique()
plot_df <- plot_df |>
  dplyr::mutate(Metabolite=factor(Metabolite,levels=rev(component_levels)))

# A transparent layer trains the guide so mediators without plotted hits remain visible.
legend_training <- data.frame(
  ACME=Inf,Metabolite=factor(component_levels[[1]],levels=levels(plot_df$Metabolite)),
  Mediator_for_plot=factor(mediator_levels,levels=mediator_levels)
)
dodge <- ggplot2::position_dodge(width=.68)
forest <- ggplot2::ggplot(plot_df,ggplot2::aes(ACME,Metabolite,color=Mediator_for_plot))+
  ggplot2::geom_vline(xintercept=0,linetype="dashed",linewidth=.55,color="grey45")+
  ggplot2::geom_errorbar(ggplot2::aes(xmin=ACME_lower,xmax=ACME_upper),orientation="y",width=.32,linewidth=.62,position=dodge)+
  ggplot2::geom_point(size=2.5,position=dodge)+
  ggplot2::geom_point(data=legend_training,ggplot2::aes(ACME,Metabolite,color=Mediator_for_plot),inherit.aes=FALSE,alpha=0,show.legend=TRUE)+
  ggplot2::facet_wrap(~family,nrow=1,scales="free_y")+
  ggplot2::scale_color_manual(values=mediator_colors,limits=mediator_levels,drop=FALSE)+
  ggplot2::labs(
    title="FDR-significant lifestyle mediation effects across lipoprotein subclasses",
    subtitle="Points show saved average mediated effects; horizontal bars show saved 95% confidence intervals",
    x="Average mediated effect, AME (95% CI)",y=NULL,color="Mediator"
  )+
  ggplot2::guides(color=ggplot2::guide_legend(nrow=3,byrow=TRUE,override.aes=list(alpha=1,size=3)))+
  theme_publication(base_size=13)+
  ggplot2::theme(
    plot.title=ggplot2::element_text(face="bold",size=17,hjust=.5),
    plot.subtitle=ggplot2::element_text(size=12,hjust=.5,margin=ggplot2::margin(b=12)),
    axis.title.x=ggplot2::element_text(face="bold",size=13,margin=ggplot2::margin(t=10)),
    axis.text.x=ggplot2::element_text(size=10),axis.text.y=ggplot2::element_text(size=9),
    strip.background=ggplot2::element_rect(fill="#F3F3F3",color="grey35",linewidth=.7),
    strip.text=ggplot2::element_text(face="bold",size=14,margin=ggplot2::margin(7,7,7,7)),
    panel.spacing.x=grid::unit(1.2,"lines"),legend.position="bottom",
    legend.title=ggplot2::element_text(face="bold"),legend.text=ggplot2::element_text(size=10),
    plot.margin=ggplot2::margin(12,16,12,12)
  )

heatmap <- ggplot2::ggplot(plot_df,ggplot2::aes(Mediator_for_plot,Metabolite))+
  ggplot2::geom_point(ggplot2::aes(color=ACME,size=neglog10_fdr),alpha=.9)+
  ggplot2::facet_wrap(~family,nrow=1,scales="free_y")+
  ggplot2::scale_x_discrete(drop=FALSE,labels=function(x) gsub("_"," ",x))+
  ggplot2::scale_color_gradient2(low="#3B9AB2",mid="#F7F7F7",high="#B40F20",midpoint=0)+
  ggplot2::scale_size_continuous(range=c(1.8,6),breaks=c(2,5,10,25),limits=c(0,max(plot_df$neglog10_fdr)))+
  ggplot2::labs(
    title="Mediation-effect landscape across lipoprotein subclasses",
    subtitle="Only saved FDR-significant associations are shown",
    x="Mediator",y=NULL,color="AME",size=expression(-log[10](FDR))
  )+
  theme_publication(base_size=12)+
  ggplot2::theme(
    plot.title=ggplot2::element_text(face="bold",size=17,hjust=.5),
    plot.subtitle=ggplot2::element_text(size=12,hjust=.5,margin=ggplot2::margin(b=12)),
    axis.text.x=ggplot2::element_text(angle=45,hjust=1,size=12),axis.text.y=ggplot2::element_text(size=10.5),
    strip.background=ggplot2::element_rect(fill="#F3F3F3",color="grey35",linewidth=.7),
    strip.text=ggplot2::element_text(face="bold",size=14,margin=ggplot2::margin(7,7,7,7)),
    panel.spacing.x=grid::unit(1.2,"lines"),legend.position="bottom",
    legend.title=ggplot2::element_text(face="bold"),plot.margin=ggplot2::margin(12,16,12,12)
  )

forest_png <- file.path(.figure_dir,"mediation_saved_results_fdr_significant_faceted_forest_publication.png")
forest_pdf <- file.path(.figure_dir,"mediation_saved_results_fdr_significant_faceted_forest_publication.pdf")
heatmap_png <- file.path(.figure_dir,"mediation_saved_results_fdr_significant_compact_dot_heatmap.png")
heatmap_pdf <- file.path(.figure_dir,"mediation_saved_results_fdr_significant_compact_dot_heatmap.pdf")
ggplot2::ggsave(forest_png,forest,width=20,height=17,dpi=320,bg="white")
ggplot2::ggsave(forest_pdf,forest,width=20,height=17,device=grDevices::cairo_pdf,bg="white")
ggplot2::ggsave(heatmap_png,heatmap,width=22,height=18.5,dpi=320,bg="white")
ggplot2::ggsave(heatmap_pdf,heatmap,width=22,height=18.5,device=grDevices::cairo_pdf,bg="white")
readr::write_csv(plot_df,file.path(.plot_data_dir,"mediation_saved_results_fdr_significant_hdl_ldl_vldl_figure_data.csv"))
writeLines(c(
  paste0("Source results file: ",.input),
  "No mediation models were run or refit.",
  "Filter: existing ACME_p_FDR < 0.05 among the saved QC-filtered stable results.",
  paste0("Rows plotted: ",nrow(plot_df)),
  paste0("Generated: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z"))
),file.path(.figure_dir,"mediation_saved_results_publication_figures_source.txt"))
