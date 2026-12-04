.file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.root_env <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = "")
root <- if (nzchar(.root_env)) normalizePath(.root_env, mustWork = TRUE) else if (length(.file_arg)) {
  dirname(dirname(normalizePath(sub("^--file=", "", .file_arg[1]))))
} else normalizePath(getwd())
source(file.path(root, "R", "project_helpers.R"))
source(file.path(root, "R", "palettes_and_labels.R"))
source(file.path(root, "R", "figure_theme.R"))

pkgs <- c("ggplot2", "dplyr", "tidyr", "stringr", "ggrepel", "patchwork", "scales")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Missing required packages: ", paste(missing, collapse=", "))

out <- file.path(root, "results", "combined_manuscript_figures")
dirs <- file.path(out, c("figures", "tables", "logs", "diagnostics")); names(dirs) <- c("figures", "tables", "logs", "diagnostics")
dir.create(out, recursive=TRUE, showWarnings=FALSE); vapply(dirs, dir.create, logical(1), recursive=TRUE, showWarnings=FALSE)

read_csv <- function(...) utils::read.csv(file.path(root, ...), check.names=FALSE, stringsAsFactors=FALSE)
source_paths <- list(
  f1a="results/lifestyle_volcano/plot_data/lifestyle_volcano_plot_data.csv",
  f1a_labels="results/lifestyle_volcano/plot_data/lifestyle_volcano_selected_labels.csv",
  f1b="results/bootstrap/model_results/bootstrap_all_models_10000_iterations_n700.csv",
  f1c_hdl="results/subclass_abundance/tables/hdl_subclass_composition_summary.csv",
  f1c_hk="results/external_subclass_comparisons/tables/hong_kong_hdl_subclass_summary.csv",
  f1c_ldl="results/subclass_abundance/tables/ldl_subclass_composition_summary.csv",
  f1c_vldl="results/subclass_abundance/tables/vldl_subclass_composition_summary.csv",
  f1d="results/lipoprotein_composition/model_results/{LIPID}_vs_Rest_Logratio_Pairwise_FDR.csv",
  f2a="results/meta_analysis/pairwise_cohens_d/tables/pairwise_cohens_d_vs_framingham_complete.csv",
  f2b="results/meta_analysis/cross_cohort_heritability/plot_data/cross_cohort_heritability_with_lifestyle_estimates.csv",
  f2c="results/meta_analysis/population_clustering/tables/population_cluster_assignments.csv",
  f3a="results/lipoprotein_cargo_enrichment/plot_data/lipoprotein_cargo_enrichment_significant_forest_plot_data.csv",
  f3b_data="data/processed/nmr_analysis_log10_scaled_iqr_filtered.rds",
  f3c="results/subclass_particle_number_lifestyle/plot_data/subclass_particle_number_forest_plot_data.csv",
  f4="results/mediation_marker_to_metabolite/plot_data/mediation_saved_results_fdr_significant_hdl_ldl_vldl_figure_data.csv"
)
requested_figures <- strsplit(Sys.getenv("COMBINED_FIGURE_ONLY", unset=""), ",", fixed=TRUE)[[1]]
if (!all(requested_figures %in% as.character(1:5))) {
  stop("COMBINED_FIGURE_ONLY must be a comma-separated selection from 1 to 5.")
}
figure_2_only <- identical(requested_figures, "2")
figure_4_only <- identical(requested_figures, "4")
build_correlations <- !length(requested_figures) || "4" %in% requested_figures
nmr_path <- file.path(root, source_paths$f3b_data)
expanded <- unlist(source_paths[setdiff(names(source_paths), "f3b_data")])
expanded <- expanded[!grepl("\\{LIPID\\}", expanded)]
if (figure_2_only) expanded <- unlist(source_paths[c("f2a", "f2b", "f2c")])
if (figure_4_only) expanded <- unlist(source_paths[c("f1c_hdl", "f1c_ldl", "f1c_vldl", "f3a", "f3c")])
missing_files <- expanded[!file.exists(file.path(root, expanded))]
if (build_correlations && !file.exists(nmr_path)) missing_files <- c(missing_files, nmr_path)
if (length(missing_files)) stop("Missing saved plotting inputs:\n", paste(missing_files, collapse="\n"))

theme_manuscript <- function(base_size=9) theme_publication(base_size=base_size)

if (!figure_2_only) {
if (!figure_4_only) {
# Figure 1A: saved volcano coordinates and selected labels.
v <- read_csv(source_paths$f1a)
vl_saved <- read_csv(source_paths$f1a_labels)
vl <- dplyr::bind_rows(
  vl_saved |> dplyr::filter(Beta_direction == "Urban", Lipoprotein != "VLDL"),
  v |> dplyr::filter(Beta_direction == "Rural", Lipoprotein == "HDL", SubClass %in% c("L", "XL")) |>
    dplyr::group_by(SubClass) |>
    dplyr::slice_min(order_by = p_value, n = 2, with_ties = FALSE) |>
    dplyr::ungroup()
)
vl_text <- dplyr::filter(vl, Compact_Label %in% c("L_HDL_P", "XL_HDL_CE"))
if (nrow(vl_text) != 2L || !setequal(vl_text$Compact_Label, c("L_HDL_P", "XL_HDL_CE"))) {
  stop("The two requested HDL volcano labels are missing or duplicated.")
}
v_colored_unlabeled <- v |>
  dplyr::filter(Sig_corrected) |>
  dplyr::anti_join(vl, by="Full_Class")
f1a <- ggplot2::ggplot(v, ggplot2::aes(coef, NegLogP)) +
  ggplot2::geom_point(data=dplyr::filter(v, !Sig_corrected), ggplot2::aes(shape=Lipoprotein), color="gray75", size=2.325, alpha=.55, stroke=.5) +
  ggplot2::geom_point(data=v_colored_unlabeled, ggplot2::aes(color=Beta_direction, shape=Lipoprotein), size=3.075, alpha=.30, stroke=.7, show.legend=FALSE) +
  ggplot2::geom_point(data=vl, ggplot2::aes(color=Beta_direction, shape=Lipoprotein), size=4.275, alpha=1, stroke=1.1) +
  ggrepel::geom_text_repel(data=vl_text, ggplot2::aes(label=Compact_Label), size=5.2875, family=publication_font_family(), fontface="bold", color="black", box.padding=.45, point.padding=.35, max.overlaps=Inf, min.segment.length=0) +
  ggplot2::geom_vline(xintercept=0, linewidth=.35) + ggplot2::geom_hline(yintercept=-log10(.05), linetype="dashed", color="blue", linewidth=.4) +
  ggplot2::geom_hline(yintercept=-log10(.05/nrow(v)), linetype="dotted", color="blue", linewidth=.4) +
  ggplot2::scale_color_manual(values=c(Urban=URBAN_COLOR, Rural=RURAL_COLOR, `Not Significant`="gray70"), breaks=c("Urban","Rural"), name="Higher in:") +
  ggplot2::scale_shape_manual(values=LIPOPROTEIN_SHAPES, breaks=c("VLDL","LDL","HDL"), name="Lipoprotein") + ggplot2::labs(x="Adjusted regression coefficient (Urban − Rural)", y=expression(-log[10](p))) +
  ggplot2::guides(color=ggplot2::guide_legend(order=1,override.aes=list(shape=16,size=8.2)),shape=ggplot2::guide_legend(order=2,override.aes=list(color="black",size=8.2))) +
  theme_publication(base_size=12) + ggplot2::theme(legend.position="right",legend.direction="vertical",legend.box="vertical",legend.title=ggplot2::element_text(size=28,family=publication_font_family(),face="bold"),legend.text=ggplot2::element_text(size=28,family=publication_font_family()),legend.key.height=grid::unit(36,"pt"),legend.key.width=grid::unit(40,"pt"),plot.margin=ggplot2::margin(2,3,2,3))

# Figure 1B: exact bootstrap medians, intervals, and saved p-values.
b <- read_csv(source_paths$f1b) |>
  dplyr::filter((ModelTag=="Base" & Term %in% c("Lifestyle","Sex","Age")) | (ModelTag=="LxA" & Term=="Lifestyle×Age") | (ModelTag=="LxS" & Term=="Lifestyle×Sex")) |>
  dplyr::mutate(Biomarker=dplyr::recode(sub("^COLO_", "", Biomarker), "HDL.cholesterol.mg.dL"="HDL Cholesterol", "LDL.cholesterol.mg.dL"="LDL Cholesterol", "Total.cholesterol.mg.dL."="Total Cholesterol", "Triglycerides.mg.dL"="Triglycerides", "APOLIPOPROTEINS_A1_g/L"="ApoA1", "APOLIPOPROTEIN_B_g/L"="ApoB"),
    Biomarker=factor(Biomarker, levels=c("HDL Cholesterol","LDL Cholesterol","Total Cholesterol","Triglycerides","ApoA1","ApoB")), Term=factor(Term, levels=rev(c("Lifestyle","Sex","Age","Lifestyle×Age","Lifestyle×Sex"))), key=Term=="Lifestyle", sig=ifelse(prop_p_lt_0.05>=.95,"*",""))
bp <- dplyr::filter(b, Term=="Lifestyle", ModelTag=="Base") |> dplyr::mutate(label=sprintf("Nom p=%.2g\nBoot p=%.3f", nominal_p, bootstrap_p))
f1b <- ggplot2::ggplot(b, ggplot2::aes(beta_median, Term, color=key)) +
  ggplot2::geom_rect(data=data.frame(ymin=.5,ymax=2.5,xmin=-Inf,xmax=Inf),ggplot2::aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),inherit.aes=FALSE,fill="grey93",alpha=.12) +
  ggplot2::geom_vline(xintercept=0, linetype="dashed", color="grey55",linewidth=.4) +
  ggplot2::geom_errorbar(ggplot2::aes(xmin=beta_L, xmax=beta_U), orientation="y", width=0, linewidth=1.05) + ggplot2::geom_point(size=3.1) +
  ggplot2::geom_text(data=dplyr::filter(b,sig=="*"),ggplot2::aes(x=beta_U,y=Term,label=sig),inherit.aes=FALSE,hjust=-.2,family=publication_font_family(),fontface="bold",color=RURAL_COLOR,size=18.6) +
  ggplot2::geom_text(data=bp, ggplot2::aes(x=Inf, y=Term, label=label), inherit.aes=FALSE, hjust=1.03, vjust=1.1, family=publication_font_family(), size=6.3) +
  ggplot2::facet_wrap(~Biomarker, ncol=2, scales="free_x") + ggplot2::scale_color_manual(values=c(`TRUE`="black", `FALSE`="grey70"), guide="none") +
  ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(.05,.08))) + ggplot2::labs(x="Median bootstrapped regression coefficient (95% CI)", y=NULL) + ggplot2::coord_cartesian(clip="off") +
  theme_publication(base_size=12) + ggplot2::theme(axis.text.y=ggplot2::element_text(size=21.6,family=publication_font_family()),plot.margin=ggplot2::margin(3,7,3,3))
}

order_donut <- function(x, highlight=NULL) {
  if (is.null(highlight)) highlight <- x$SubClass[which.max(x$Percentage)]
  x |>
    dplyr::arrange(Percentage, SubClass) |>
    dplyr::mutate(emphasized=SubClass == highlight,
                  SubClass=factor(SubClass,levels=as.character(SubClass)))
}
donut_data <- function(path, highlight=NULL) {
  x <- read_csv(path) |>
    dplyr::filter(lifestyle_group_MW=="WholePopulation", Particle=="No. of Particles")
  order_donut(x, highlight)
}
donut_palette <- function(x, low, high) {
  stats::setNames(grDevices::colorRampPalette(c(low,high))(nrow(x)),as.character(x$SubClass))
}
donut <- function(x, title, colors) {
  ggplot2::ggplot(x, ggplot2::aes(2, Percentage, fill=SubClass, group=SubClass)) +
    ggplot2::geom_col(ggplot2::aes(colour=emphasized, linewidth=emphasized),
      position=ggplot2::position_stack(reverse=TRUE)) +
    ggplot2::scale_colour_manual(values=c(`FALSE`="white", `TRUE`="grey20"), guide="none") +
    ggplot2::scale_linewidth_manual(values=c(`FALSE`=.3, `TRUE`=.85), guide="none") +
    ggplot2::coord_polar(theta="y") +
    ggplot2::xlim(.6,2.5) + ggplot2::annotate("text", x=.6, y=0, label=title, fontface="bold", size=5.8) + ggplot2::scale_fill_manual(values=colors) + theme_publication() +
    ggplot2::theme(axis.line=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),axis.text=ggplot2::element_blank(),axis.text.x=ggplot2::element_blank(),axis.text.y=ggplot2::element_blank(),axis.title=ggplot2::element_blank(),axis.title.x=ggplot2::element_blank(),axis.title.y=ggplot2::element_blank(),legend.position="none",plot.margin=ggplot2::margin(0,1,0,1))
}
donut_legend <- function(x, colors) {
  x <- x |>
    dplyr::mutate(label=paste0(gsub("_"," ",as.character(SubClass))," ",Label),y=(rev(seq_len(dplyr::n()))-(dplyr::n()+1)/2)*.22)
  ggplot2::ggplot(x,ggplot2::aes(1,y)) + ggplot2::geom_point(ggplot2::aes(fill=SubClass),shape=22,size=5.2,color="white",stroke=.2) +
    ggplot2::geom_text(ggplot2::aes(x=1.08,label=label,fontface=ifelse(emphasized,"bold","plain")),hjust=0,size=5) + ggplot2::scale_fill_manual(values=colors,guide="none") +
    ggplot2::scale_y_continuous(limits=c(-1.05,1.05),expand=ggplot2::expansion(mult=0)) + ggplot2::coord_cartesian(xlim=c(.98,2.72),clip="off") + theme_publication() + ggplot2::theme(axis.line=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),axis.text=ggplot2::element_blank(),axis.text.x=ggplot2::element_blank(),axis.text.y=ggplot2::element_blank(),axis.title=ggplot2::element_blank(),axis.title.x=ggplot2::element_blank(),axis.title.y=ggplot2::element_blank(),legend.position="none",plot.margin=ggplot2::margin(1,0,1,-10))
}
hdl_abundance <- donut_data(source_paths$f1c_hdl,"Small")
ldl_abundance <- donut_data(source_paths$f1c_ldl)
vldl_abundance <- donut_data(source_paths$f1c_vldl)
hdl_pal <- donut_palette(hdl_abundance,"#DDF2E1","#176B3A")
ldl_pal <- donut_palette(ldl_abundance,"#FFF4B8","#C69200")
vldl_pal <- donut_palette(vldl_abundance,"#EAD7C3","#74421F")
panel_c <- donut(hdl_abundance,"HDL",hdl_pal) + donut_legend(hdl_abundance,hdl_pal) +
  donut(ldl_abundance,"LDL",ldl_pal) + donut_legend(ldl_abundance,ldl_pal) +
  donut(vldl_abundance,"VLDL",vldl_pal) + donut_legend(vldl_abundance,vldl_pal) +
  patchwork::plot_layout(widths=c(.90,1.05,.90,1.05,.90,1.25))

if (!figure_4_only) {
# Same subclass means as the existing Finnish comparison (doi:10.1093/ije/dyab156).
finland_hdl <- data.frame(
  SubClass=c("Extra Large","Large","Medium","Small"),
  Mean_Value=(c(3.07e-7,9.65e-7,2.33e-6,5.66e-6) + c(5.32e-7,1.63e-6,2.55e-6,5.45e-6)) / 2
) |>
  dplyr::mutate(Percentage=100 * Mean_Value / sum(Mean_Value),Label=sprintf("%.1f%%",Percentage)) |>
  order_donut("Small")
if (!setequal(as.character(finland_hdl$SubClass), names(hdl_pal)) ||
    abs(sum(finland_hdl$Percentage)-100) > 1e-6) {
  stop("Finnish HDL subclass values do not match the HDL donut categories or total 100%.")
}
finland_donut <- (donut(finland_hdl,"HDL",hdl_pal) | donut_legend(finland_hdl,hdl_pal)) +
  patchwork::plot_layout(widths=c(.9,1.2)) +
  patchwork::plot_annotation(title="Finnish Cohort",theme=theme_publication())
hong_kong_hdl <- read_csv(source_paths$f1c_hk) |>
  dplyr::mutate(Label=sprintf("%.1f%%",Percentage)) |>
  order_donut("Small")
if (!setequal(as.character(hong_kong_hdl$SubClass), names(hdl_pal)) ||
    abs(sum(hong_kong_hdl$Percentage)-100) > 1e-6) {
  stop("Hong Kong HDL subclass values do not match the HDL donut categories or total 100%.")
}
hong_kong_donut <- (donut(hong_kong_hdl,"HDL",hdl_pal) | donut_legend(hong_kong_hdl,hdl_pal)) +
  patchwork::plot_layout(widths=c(.9,1.2)) +
  patchwork::plot_annotation(title="Hong Kong Cohort",theme=theme_publication())
finland_hong_kong_donuts <- patchwork::wrap_elements(full=finland_donut) |
  patchwork::wrap_elements(full=hong_kong_donut)

# Figure 1D: four saved pairwise tables in one native faceted heatmap.
hm <- dplyr::bind_rows(lapply(c("PL","FC","CE","TG"), function(lipid) {
  x <- read_csv(gsub("\\{LIPID\\}", lipid, source_paths$f1d)); parts <- stringr::str_split_fixed(x$contrast, " - ", 2)
  dplyr::mutate(x, lipid=lipid, row=parts[,1], column=parts[,2], label=ifelse(p.value<.001,"***",ifelse(p.value<.01,"**",ifelse(p.value<.05,"*",""))))
}))
ord <- c("XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL","IDL","L_LDL","M_LDL","S_LDL","XL_HDL","L_HDL","M_HDL","S_HDL")
hm <- hm |> dplyr::mutate(row=factor(row, levels=rev(ord)), column=factor(column, levels=ord), lipid=factor(lipid, levels=c("PL","FC","CE","TG")))
f1d <- ggplot2::ggplot(hm, ggplot2::aes(column,row,fill=estimate)) + ggplot2::geom_tile(color="white", linewidth=.12) + ggplot2::geom_text(ggplot2::aes(label=label), size=1.45) +
  ggplot2::facet_wrap(~lipid, nrow=1) + ggplot2::scale_fill_gradient2(low="#163A8A", mid="white", high="#9F2D25", midpoint=0, name="Estimate") +
  ggplot2::labs(x=NULL,y=NULL) + theme_manuscript(5.5) + ggplot2::theme(strip.text=ggplot2::element_text(size=22.8,face="bold"),strip.background=ggplot2::element_rect(fill="grey95",color="grey55",linewidth=.25),axis.text.x=ggplot2::element_text(angle=55,hjust=1,size=9.2),axis.text.y=ggplot2::element_text(size=9.2),legend.position="bottom",legend.text=ggplot2::element_text(size=16.5),legend.title=ggplot2::element_text(size=16.5),legend.key.width=grid::unit(38,"pt"),plot.margin=ggplot2::margin(1,3,1,3))

}
}

# Figure 2.
if (!figure_4_only) {
smd <- read_csv(source_paths$f2a)
forest_panel <- function(trait,title) {
  z <- smd |> dplyr::filter(Trait==trait,cohens_d>=-5,cohens_d<=5) |> dplyr::mutate(Population_ordered=stats::reorder(Population,cohens_d))
  hi <- z |> dplyr::filter(grepl("TURKANA_pastoralist$|UK Biobank - Healthy",Population)) |>
    dplyr::mutate(label=ifelse(grepl("TURKANA",Population),"TURKANA","UK Bio"),point_fill=ifelse(label=="TURKANA" & abs(cohens_d)>=1,"black","white"))
  ggplot2::ggplot(z,ggplot2::aes(cohens_d,Population_ordered)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin=ci_lower,xmax=ci_upper,color=threshold_significant),orientation="y",width=.16,linewidth=.3) +
    ggplot2::geom_point(ggplot2::aes(color=threshold_significant),size=.85,alpha=.85) +
    ggplot2::geom_point(data=hi,ggplot2::aes(fill=point_fill),shape=21,size=2,stroke=.7,color="black") +
    ggrepel::geom_text_repel(data=hi,ggplot2::aes(label=label),size=5.6,fontface="bold",color="black",box.padding=.2,point.padding=.15,segment.color="grey60",min.segment.length=0,max.overlaps=Inf,direction="y",nudge_x=.25) +
    ggplot2::geom_vline(xintercept=0,linetype="dashed",linewidth=.55,color="grey25") + ggplot2::geom_vline(xintercept=c(-1,1),linewidth=.65,color="black") +
    ggplot2::scale_color_manual(values=c(`TRUE`="black",`FALSE`="grey70"),guide="none") + ggplot2::scale_fill_identity() + ggplot2::labs(title=title,x="Cohen’s d",y="~400 different cohorts") + ggplot2::coord_cartesian(clip="off") +
    theme_publication(base_size=11) + ggplot2::theme(axis.text.y=ggplot2::element_text(size=1.65,colour="grey30",margin=ggplot2::margin(r=2)),axis.ticks.y=ggplot2::element_blank(),axis.title.x=ggplot2::element_text(size=18),axis.title.y=ggplot2::element_text(size=18),plot.title=ggplot2::element_text(hjust=.5),plot.margin=ggplot2::margin(3,5,3,3))
}
f2a <- (forest_panel("HDL","HDL") | forest_panel("LDL","LDL") | forest_panel("Total Cholesterol","Total Cholesterol")) +
  patchwork::plot_layout(axis_titles="collect") +
  patchwork::plot_annotation(theme=ggplot2::theme(plot.margin=ggplot2::margin(0,0,8,0)))
f2a <- patchwork::wrap_elements(full=f2a)
h <- read_csv(source_paths$f2b)
twin_studies <- sort(unique(h$Population[grepl("twins?",h$Population,ignore.case=TRUE)]))
other_studies <- c("Turkana", sort(setdiff(unique(h$Population), c("Turkana", twin_studies)), decreasing=TRUE))
h <- h |>
  dplyr::filter(Population != "Turkana" | Estimate_group == "Full population") |>
  dplyr::mutate(
    Trait = factor(Trait, levels = c("HDL", "LDL", "Total Cholesterol")),
    Population = factor(Population, levels = c(other_studies, rev(twin_studies))),
    Estimate_group = ifelse(grepl("twins?", Population, ignore.case = TRUE), "Twins", Estimate_group),
    Estimate_group = factor(Estimate_group, levels = c("Full population", "Twins", "Comparison cohort")),
    PopGroup = ifelse(Population == "Turkana", "Turkana", "Other")
  )
heritability_dodge <- ggplot2::position_dodge(width=.48)
f2b <- ggplot2::ggplot(h, ggplot2::aes(Population,h2,color=Estimate_group,group=Estimate_group)) + ggplot2::geom_hline(yintercept=0,linetype="dashed",color="grey75") +
  ggplot2::geom_errorbar(ggplot2::aes(ymin=pmax(h2-se,0),ymax=pmin(h2+se,1),linewidth=PopGroup),width=.14,position=heritability_dodge,na.rm=TRUE) + ggplot2::geom_point(ggplot2::aes(size=PopGroup),position=heritability_dodge) + ggplot2::facet_grid(.~Trait,scales="free_x",space="free_x") +
  ggplot2::scale_y_continuous(limits=c(0,1),breaks=c(0,.25,.5,.75,1),expand=ggplot2::expansion(mult=c(0,.02))) +
  ggplot2::scale_color_manual(values=c(`Full population`="black",Twins="#8B6BB8",`Comparison cohort`="grey70"),breaks=c("Full population","Twins","Comparison cohort"),labels=c("Turkana Whole Population (h²) estimate","Twin Based Cohort","Others"),name=NULL,drop=FALSE) + ggplot2::scale_linewidth_manual(values=c(Turkana=.75,Other=.5),guide="none") + ggplot2::scale_size_manual(values=c(Turkana=6,Other=4.5),guide="none") +
  ggplot2::guides(color=ggplot2::guide_legend(nrow=2,byrow=TRUE,override.aes=list(shape=16,size=c(6,4.5,4.5),linewidth=.5))) +
  ggplot2::labs(x=NULL,y=expression(Heritability~estimate~(h^2))) + theme_publication(base_size=11) + ggplot2::theme(axis.text.x=ggplot2::element_text(size=9.5,angle=55,hjust=1),legend.position="top",legend.direction="horizontal",legend.text=ggplot2::element_text(size=16.5),legend.title=ggplot2::element_blank(),panel.spacing.x=grid::unit(4,"pt"),plot.margin=ggplot2::margin(3,3,3,3))
cl <- read_csv(source_paths$f2c) |> dplyr::mutate(display=dplyr::case_when(grepl("TURKANA",Population)~"TURKANA",grepl("Framingham",Population)~"Framingham",grepl("UK Biobank - Healthy",Population)~"UK Bio",TRUE~NA_character_)); hi <- dplyr::filter(cl,!is.na(display)) |> dplyr::mutate(highlight=factor(display,levels=c("Framingham","TURKANA","UK Bio")))
f2c <- ggplot2::ggplot(cl,ggplot2::aes(scaled_total_cholesterol,scaled_LDL_HDL_ratio)) +
  ggplot2::annotate("rect", xmin=-Inf, xmax=0, ymin=-Inf, ymax=0, fill="#E4EFB8", alpha=.55) +
  ggplot2::geom_point(color="grey68",alpha=.72,size=1.55) +
  ggplot2::stat_ellipse(ggplot2::aes(group=factor(cluster)),type="t",level=.95,color="grey82",linewidth=.75,alpha=.30) + ggplot2::geom_point(data=hi,ggplot2::aes(color=highlight),size=2.4) +
  ggrepel::geom_text_repel(data=hi,ggplot2::aes(label=display,color=highlight),size=7.5,fontface="bold",box.padding=.25,point.padding=.2,segment.color="grey70",max.overlaps=Inf) + ggplot2::scale_color_manual(values=c(Framingham="royalblue1",TURKANA="black",`UK Bio`="sienna1"),name="Population") +
  ggplot2::labs(x="Cholesterol Level (scaled)",y="LDL/HDL Ratio (scaled)") + theme_publication(base_size=11) + ggplot2::theme(legend.position="none",plot.margin=ggplot2::margin(2,3,4,3))
}

if (figure_2_only) {
  figure2 <- (f2a | (f2b / f2c)) + patchwork::plot_layout(widths=c(.56,.44)) + patchwork::plot_annotation(theme=ggplot2::theme(plot.margin=ggplot2::margin(4,4,14,4)))
  outputs <- unname(save_publication_plot(figure2,file.path(dirs["figures"],"Figure_2_combined"),size="combined_figure_2"))
  manifest_path <- file.path(dirs["tables"],"combined_figure_source_manifest.csv")
  manifest <- data.frame(figure="Figure 2",panel=c("A","B","C"),source_table=unlist(source_paths[c("f2a","f2b","f2c")]),method="native ggplot from saved results/plotting data",stringsAsFactors=FALSE)
  if (file.exists(manifest_path)) {
    previous <- utils::read.csv(manifest_path,stringsAsFactors=FALSE)
    at <- which(previous$figure=="Figure 2")
    if (length(at)==3L && setequal(previous$panel[at],manifest$panel)) {
      previous[at,] <- manifest[match(previous$panel[at],manifest$panel),]
      manifest <- previous
    } else manifest <- rbind(previous[previous$figure!="Figure 2",],manifest)
  }
  utils::write.csv(manifest,manifest_path,row.names=FALSE)
  validation_path <- file.path(dirs["diagnostics"],"combined_figure_output_validation.csv")
  validation <- data.frame(output=sub(paste0("^",root,"/"),"",outputs),bytes=file.info(outputs)$size,md5=unname(tools::md5sum(outputs)),stringsAsFactors=FALSE)
  if (file.exists(validation_path)) {
    previous <- utils::read.csv(validation_path,stringsAsFactors=FALSE)
    at <- match(validation$output,previous$output)
    if (all(!is.na(at))) {
      previous[at,] <- validation
      validation <- previous
    } else validation <- rbind(previous[!previous$output %in% validation$output,],validation)
  }
  utils::write.csv(validation,validation_path,row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(dirs["diagnostics"],"session_info.txt"))
  cat("Created",length(outputs),"Figure 2 manuscript files.\n")
} else {
# Figure 4C: one compact forest plot combining particle number with the two
# retained cargo measures. Cargo rows are the saved FDR-significant results;
# particle-number rows retain the full prespecified subclass comparison.
subclass_order <- c("XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL","IDL","L_LDL","M_LDL","S_LDL","XL_HDL","L_HDL","M_HDL","S_HDL")
subclass_labels <- c(XXL_VLDL="XXL VLDL",XL_VLDL="XL VLDL",L_VLDL="L VLDL",M_VLDL="M VLDL",S_VLDL="S VLDL",XS_VLDL="XS VLDL",IDL="IDL",L_LDL="L LDL",M_LDL="M LDL",S_LDL="S LDL",XL_HDL="XL HDL",L_HDL="L HDL",M_HDL="M HDL",S_HDL="S HDL")
cargo <- read_csv(source_paths$f3a) |>
  dplyr::filter(cargo %in% c("TG","CE")) |>
  dplyr::transmute(component=dplyr::recode(cargo,TG="Triglycerides",CE="Cholesterol esters"),subclass,estimate=beta,conf_low,conf_high,direction)
pn <- read_csv(source_paths$f3c) |>
  dplyr::transmute(component="Particle number",subclass,estimate=beta,conf_low,conf_high,direction=dplyr::case_when(significant_bonferroni & beta > 0 ~ "Urban",significant_bonferroni & beta < 0 ~ "Rural",TRUE ~ "Not significant"))
forest <- dplyr::bind_rows(pn,cargo) |>
  dplyr::mutate(component=factor(component,levels=c("Particle number","Triglycerides","Cholesterol esters")),
    subclass_label=factor(unname(subclass_labels[subclass]),levels=rev(unname(subclass_labels[subclass_order]))),
    family=sub("^.*_", "", subclass))
forest_plot <- function(plot_data,x_label) {
  ggplot2::ggplot(plot_data,ggplot2::aes(estimate,subclass_label,color=direction)) +
    ggplot2::geom_vline(xintercept=0,linetype="dashed",color="grey45",linewidth=.45) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin=conf_low,xmax=conf_high),orientation="y",width=.12,linewidth=.55) +
    ggplot2::geom_point(ggplot2::aes(shape=family),size=4.3) +
    ggplot2::scale_shape_manual(values=c(LIPOPROTEIN_SHAPES,IDL=19),guide="none") +
    ggplot2::facet_grid(component~.,scales="free_y",space="free_y",switch="y") +
    ggplot2::scale_color_manual(values=c(Rural=RURAL_COLOR,Urban=URBAN_COLOR,`Not significant`="grey70"),breaks=c("Rural","Urban"),name="Enriched in") +
    ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(.06,.08))) +
    ggplot2::labs(x=x_label,y=NULL) + theme_manuscript(8) +
    ggplot2::theme(axis.text.x=ggplot2::element_text(size=18),axis.text.y=ggplot2::element_text(face="bold",size=14.25),axis.title.x=ggplot2::element_text(size=19.5),strip.placement="outside",strip.background.y=ggplot2::element_rect(fill="grey96",color="grey60",linewidth=.3),strip.text.y.left=ggplot2::element_text(size=16.5,face="bold",angle=90),legend.position="bottom",legend.direction="horizontal",legend.box="horizontal",legend.text=ggplot2::element_text(size=16.5),legend.title=ggplot2::element_text(size=16.5,face="bold"),panel.spacing.y=grid::unit(3,"pt"),plot.margin=ggplot2::margin(0,4,0,8))
}
f3a_particle <- forest_plot(
  dplyr::filter(forest,component == "Particle number"),
  "Adjusted regression coefficient (Urban − Rural)"
)
f3a_composition <- forest_plot(
  dplyr::filter(forest,component != "Particle number"),
  "Adjusted CLR regression coefficient (Urban − Rural)"
)
f3a <- (f3a_particle / f3a_composition) +
  patchwork::plot_layout(heights=c(14,24),guides="collect")

# Figure 4B: correlation circles and the prespecified subclass scatterplots.
if (build_correlations) {
  dat <- readRDS(nmr_path)
  source(file.path(root, "R", "sclqt_nmr_correlation_overview.R"))
  circles <- build_sclqt_nmr_correlation_overview(dat)
  field_variables <- c(HDL="HDL.cholesterol.mg.dL", LDL="LDL.cholesterol.mg.dL", VLDL="Triglycerides.mg.dL")
  field_labels <- c(HDL="SCLQT HDL-C", LDL="SCLQT LDL-C", VLDL="SCLQT triglycerides")
  missing_field <- setdiff(field_variables, names(dat))
  if (length(missing_field)) stop("Missing SCLQT columns: ", paste(missing_field, collapse=", "))

  corr_data <- dplyr::bind_rows(lapply(names(field_variables), function(family) {
    # Include whole-family measures, particle sizes and all available subclass components.
    pattern <- paste0("^(?:(?:XXL|XL|L|M|S|XS|Clinical)_)?", family, "_")
    traits <- grep(pattern, names(dat), value=TRUE, perl=TRUE)
    field <- as.numeric(dat[[field_variables[[family]]]])
    dplyr::bind_rows(lapply(traits, function(trait) {
      nmr <- as.numeric(dat[[trait]])
      complete <- is.finite(field) & is.finite(nmr)
      n <- sum(complete)
      r <- if (n >= 2L) suppressWarnings(stats::cor(field[complete], nmr[complete])) else NA_real_
      data.frame(family, trait, n, r)
    }))
  }))
  undefined <- corr_data$trait[!is.finite(corr_data$r)]
  if (length(undefined)) warning("Undefined Pearson r for: ", paste(undefined, collapse=", "))
  corr_data <- corr_data |>
    dplyr::filter(is.finite(r)) |>
    dplyr::arrange(r, trait) |>
    dplyr::mutate(family=factor(family,levels=names(field_variables)),
      field_label=factor(field_labels[as.character(family)],levels=unname(field_labels)),
      trait=factor(trait,levels=trait)) |>
    dplyr::group_by(family) |>
    dplyr::mutate(extreme=dplyr::row_number() <= 2L | dplyr::row_number() > dplyr::n() - 2L) |>
    dplyr::ungroup()
  if (any(table(corr_data$family) < 4L)) stop("Fewer than four defined correlations in an NMR family.")
  corr_limits <- c(min(-.2, floor(min(corr_data$r) * 5) / 5),
                   max(.8, ceiling(max(corr_data$r) * 5) / 5))

  correlation_plot <- function(x, axis_size, point_size, label_size) {
    highlighted <- dplyr::filter(x, extreme)
    ggplot2::ggplot(x,ggplot2::aes(r,trait)) +
      ggplot2::geom_vline(xintercept=0,linewidth=.25,color="grey75") +
      ggplot2::geom_point(size=point_size,color="grey60",alpha=.65) +
      ggplot2::geom_point(data=highlighted,size=point_size * 1.45,color="grey15") +
      ggrepel::geom_text_repel(data=highlighted,
        ggplot2::aes(label=sprintf("%s  (%+.2f)",trait,r)),
        nudge_x=ifelse(highlighted$r >= .5,-.07,.07),
        hjust=ifelse(highlighted$r >= .5,1,0), direction="y", seed=34,
        point.padding=.08, box.padding=.09, min.segment.length=0, max.overlaps=Inf,
        segment.color="grey50", segment.size=.17, fontface="bold", size=label_size) +
      ggplot2::scale_x_continuous(limits=corr_limits,breaks=scales::breaks_width(.2)) +
      ggplot2::labs(x="Pearson r",y="NMR trait") + theme_manuscript(10) +
      ggplot2::theme(axis.text.y=ggplot2::element_text(size=axis_size),
        axis.ticks.y=ggplot2::element_blank())
  }
  sizes <- c(S="Small", M="Medium", L="Large")
  scatter_data <- dplyr::bind_rows(lapply(names(field_variables), function(family) {
    dplyr::bind_rows(lapply(names(sizes), function(size) {
      trait <- paste(size, family, "P", sep="_")
      assert_columns(dat, trait, "processed NMR subclass particle numbers")
      field <- as.numeric(dat[[field_variables[[family]]]])
      nmr <- as.numeric(dat[[trait]])
      complete <- is.finite(field) & is.finite(nmr)
      data.frame(family, size, trait, field=field[complete], nmr=nmr[complete])
    }))
  })) |>
    dplyr::mutate(field_label=factor(field_labels[family], levels=unname(field_labels)),
      subclass=factor(sizes[size], levels=unname(sizes)))
  scatter_stats <- scatter_data |>
    dplyr::group_by(field_label, subclass, trait) |>
    dplyr::summarise(n=dplyr::n(), r=stats::cor(nmr, field), .groups="drop")
  if (nrow(scatter_stats) != 9L || any(!is.finite(scatter_stats$r))) {
    stop("Figure 4 requires nine defined SCLQT–NMR subclass correlations.")
  }
  f3b <- ggplot2::ggplot(scatter_data, ggplot2::aes(nmr, field)) +
    ggplot2::geom_point(size=.8, alpha=.34, colour="grey32") +
    ggplot2::geom_smooth(method="lm", formula=y~x, se=FALSE, colour="grey15", linewidth=.55) +
    ggplot2::geom_text(data=scatter_stats, inherit.aes=FALSE, size=3.4, fontface="bold",
      ggplot2::aes(x=-Inf, y=Inf, label=sprintf("r = %.2f, n = %d", r, n)), hjust=-.08, vjust=1.35) +
    ggplot2::facet_grid(field_label~subclass, switch="y") +
    ggplot2::labs(x="NMR particle concentration (scaled)", y="SCLQT lipid concentration (scaled)") +
    theme_manuscript(12) +
    ggplot2::theme(panel.border=ggplot2::element_rect(fill=NA, colour="grey75", linewidth=.35),
      strip.background=ggplot2::element_blank(), strip.placement="outside",
      strip.text=ggplot2::element_text(face="bold", size=10.5), legend.position="none",
      panel.spacing=grid::unit(5,"pt"), plot.margin=ggplot2::margin(4,8,4,4))
}

# Figure 5: saved mediator/outcome order, direction, effect size, FDR significance.
if (!figure_4_only) {
mediator_order <- c("Unsaturation","MUFA","PUFA","DHA","Omega_3","Omega_6","Albumin","GlycA")
m <- read_csv(source_paths$f4) |> dplyr::arrange(factor(family,levels=c("HDL","LDL","VLDL")),subclass_order,component_order) |>
  dplyr::mutate(outcome=factor(Metabolite,levels=rev(unique(Metabolite))), mediator=factor(Mediator_for_plot,levels=mediator_order), family=factor(family,levels=c("HDL","LDL","VLDL")), mediated_pct=100*Prop_Mediated, mediated_pct_plot=pmin(mediated_pct,100), over_100=mediated_pct>100, AME_direction=ifelse(ACME>=0,"+","−"))
f4 <- ggplot2::ggplot(m,ggplot2::aes(mediator,outcome)) +
  ggplot2::geom_tile(ggplot2::aes(fill=mediated_pct_plot),color="white",linewidth=.25) +
  ggplot2::geom_tile(data=dplyr::filter(m,over_100),fill=NA,color="black",linewidth=.8) +
  ggplot2::geom_text(ggplot2::aes(label=AME_direction),size=4.2,fontface="bold",color="black") +
  ggplot2::facet_wrap(~family,nrow=1,scales="free_y") + ggplot2::scale_x_discrete(drop=FALSE) +
  ggplot2::scale_fill_gradient(low="#D9E6F2",high="#234F8C",limits=c(0,100),oob=scales::squish,breaks=c(0,25,50,75,100),labels=c("0","25","50","75","≥100"),name="Proportion mediated (%)") +
  ggplot2::guides(fill=ggplot2::guide_colorbar(title.position="top",title.hjust=.5,barwidth=grid::unit(48,"mm"),barheight=grid::unit(5,"mm"))) +
  ggplot2::labs(x="Mediator",y="Outcome",caption="+/− indicates the direction of the average mediation effect; outlined cells indicate proportions mediated >100%. Only FDR-significant mediation effects are shown.") + theme_manuscript(9) + ggplot2::theme(plot.background=ggplot2::element_rect(fill="white",color=NA),panel.background=ggplot2::element_rect(fill="white",color=NA),strip.background=ggplot2::element_rect(fill="white",color="grey55",linewidth=.35),axis.text=ggplot2::element_text(color="black"),axis.text.x=ggplot2::element_text(angle=35,hjust=1,size=17),axis.text.y=ggplot2::element_text(size=8.5),axis.title=ggplot2::element_text(size=18,color="black"),legend.position="bottom",legend.direction="horizontal",legend.box="horizontal",legend.background=ggplot2::element_rect(fill="white",color=NA),legend.key=ggplot2::element_rect(fill="white",color=NA),legend.title=ggplot2::element_text(face="bold",size=14),legend.text=ggplot2::element_text(size=13),panel.grid=ggplot2::element_blank(),panel.spacing.y=grid::unit(3,"pt"),strip.text=ggplot2::element_text(face="bold",size=17,color="black"),plot.caption=ggplot2::element_text(size=12,hjust=.5,margin=ggplot2::margin(t=8)),plot.caption.position="plot",plot.margin=ggplot2::margin(3,3,3,3))

label_theme <- patchwork::plot_annotation(tag_levels="A", theme=ggplot2::theme(plot.tag=ggplot2::element_text(face="bold",size=24),plot.tag.position=c(.005,.995)))
panel_c <- patchwork::wrap_elements(full=panel_c)
f1d <- patchwork::wrap_elements(full=f1d)
# Figure 1: bootstrap forest beside the lifestyle volcano, without panel tags.
figure1 <- (f1b | patchwork::wrap_elements(full=f1a)) + patchwork::plot_layout(widths=c(.45,.55))
figure2 <- (f2a | (f2b / f2c)) + patchwork::plot_layout(widths=c(.56,.44)) + patchwork::plot_annotation(theme=ggplot2::theme(plot.margin=ggplot2::margin(4,4,14,4)))
# Figure 3: former Figure 1C above former Figure 1D, relabeled A and B.
figure3 <- (panel_c / f1d) + patchwork::plot_layout(heights=c(.28,.72)) + label_theme
figure5 <- f4
} else {
  panel_c <- patchwork::wrap_elements(full=panel_c)
}

# Give the circles a full-width row so the subclass labels remain readable.
if (build_correlations) {
  circle_row <- (circles$positive | circles$negative) +
    patchwork::plot_annotation(caption="Link width shows Pearson |r|. Dashed links are negative.")
  lower_row <- (f3b | f3a) + patchwork::plot_layout(widths=c(.51,.49))
  figure4 <- (panel_c / patchwork::wrap_elements(full=circle_row) / lower_row) +
    patchwork::plot_layout(heights=c(2,6.5,7.5),guides="collect") &
    ggplot2::theme(legend.position="bottom")
}

save_pair <- function(plot,n,width,height) {
  stem <- file.path(dirs["figures"],sprintf("Figure_%d_combined",n))
  unname(save_publication_plot(
    plot, stem, size = paste0("combined_figure_", n)
  ))
}
if (figure_4_only) {
  figures_to_save <- list(`4`=figure4)
} else {
  figures_to_save <- list(`1`=figure1,`2`=figure2,`3`=figure3,`5`=figure5)
  if (build_correlations) figures_to_save <- append(figures_to_save,list(`4`=figure4),after=3)
}
if (length(requested_figures)) figures_to_save <- figures_to_save[requested_figures]
outputs <- unlist(Map(function(plot,n) save_pair(plot,as.integer(n),NA_real_,NA_real_),figures_to_save,names(figures_to_save)),use.names=FALSE)

if (!length(requested_figures) || "3" %in% requested_figures) {
  outputs <- c(outputs,unname(save_publication_plot(finland_donut,
    file.path(root,"results","lipoprotein_composition","figures","HDL_Subclass_Distribution_Finland"),
    size="standard_single", width=6, height=3.5)))
  outputs <- c(outputs,unname(save_publication_plot(hong_kong_donut,
    file.path(root,"results","lipoprotein_composition","figures","HDL_Subclass_Distribution_Hong_Kong"),
    size="standard_single", width=6, height=3.5)))
  outputs <- c(outputs,unname(save_publication_plot(finland_hong_kong_donuts,
    file.path(root,"results","lipoprotein_composition","figures","HDL_Subclass_Distribution_Finland_vs_HongKong"),
    size="standard_single", width=12, height=3.5)))
}
if (build_correlations) {
  for (family in names(field_variables)) {
    points <- dplyr::filter(corr_data, .data$family == .env$family)
    plot <- correlation_plot(points,axis_size=8,point_size=1.75,label_size=3.1) +
      ggplot2::labs(title=paste(field_labels[[family]], "vs. NMR", family))
    outputs <- c(outputs,unname(save_publication_plot(plot,
      file.path(root,"results","field_nmr_correlations","figures",paste0("SCLQT_NMR_",family,"_correlations")),
      size="standard_single",height=max(6,1.4 + .19 * nrow(points)))))
  }
}

manifest <- data.frame(
 figure=c("Figure 1","Figure 1","Figure 2","Figure 2","Figure 2","Figure 3","Figure 3","Figure 4","Figure 4","Figure 4","Figure 5"),
 panel=c("A","B","A","B","C","A","B","A","B","C","Complete"),
 source_table=c(source_paths$f1b,source_paths$f1a,source_paths$f2a,source_paths$f2b,source_paths$f2c,paste(source_paths$f1c_hdl,source_paths$f1c_ldl,source_paths$f1c_vldl,sep="; "),source_paths$f1d,paste(source_paths$f1c_hdl,source_paths$f1c_ldl,source_paths$f1c_vldl,sep="; "),source_paths$f3b_data,paste(source_paths$f3a,source_paths$f3c,sep="; "),source_paths$f4),
 method="native ggplot from saved results/plotting data",stringsAsFactors=FALSE)
manifest$method[manifest$figure=="Figure 4" & manifest$panel=="B"] <-
  "Pearson correlation circles and pairwise-complete SCLQT/NMR particle concentration scatterplots"
manifest_path <- file.path(dirs["tables"],"combined_figure_source_manifest.csv")
if (figure_4_only) {
  manifest <- manifest[manifest$figure=="Figure 4",]
  if (file.exists(manifest_path)) {
    previous <- utils::read.csv(manifest_path,stringsAsFactors=FALSE)
    manifest <- rbind(previous[previous$figure!="Figure 4",],manifest)
  }
} else if (length(requested_figures) && file.exists(manifest_path)) {
  previous <- utils::read.csv(manifest_path,stringsAsFactors=FALSE)
  unchanged <- match(paste(manifest$figure, manifest$panel), paste(previous$figure, previous$panel))
  keep <- which(!is.na(unchanged) & !manifest$figure %in% paste("Figure", requested_figures))
  manifest[keep,] <- previous[unchanged[keep],]
}
utils::write.csv(manifest,manifest_path,row.names=FALSE)
validation <- data.frame(output=sub(paste0("^",root,"/"),"",outputs),bytes=file.info(outputs)$size,md5=unname(tools::md5sum(outputs)),stringsAsFactors=FALSE)
validation_path <- file.path(dirs["diagnostics"],"combined_figure_output_validation.csv")
if (length(requested_figures) && file.exists(validation_path)) {
  previous <- utils::read.csv(validation_path,stringsAsFactors=FALSE)
  validation <- dplyr::rows_upsert(previous, validation, by="output")
}
utils::write.csv(validation,validation_path,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(dirs["diagnostics"],"session_info.txt"))
cat("Created",length(outputs),"native manuscript figure files.\n")
}
