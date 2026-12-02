.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 09_lipoprotein_composition.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

.long_stage <- Sys.getenv("LONG_ANALYSIS_STAGE",unset="all")
if (!.long_stage %in% c("all","statistics","plots")) stop("Invalid LONG_ANALYSIS_STAGE for module 09: ",.long_stage,call.=FALSE)

.build_composition_plot_data <- function() {
  subclass_order <- c("XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL","IDL","L_LDL","M_LDL","S_LDL","XL_HDL","L_HDL","M_HDL","S_HDL")
  lipid_cols <- names(RAW_Data_for_NMR_ANALYSIS)[stringr::str_detect(names(RAW_Data_for_NMR_ANALYSIS),"^(XXL_VLDL|XL_VLDL|L_VLDL|M_VLDL|S_VLDL|XS_VLDL|IDL|L_LDL|M_LDL|S_LDL|XL_HDL|L_HDL|M_HDL|S_HDL)_(CE|FC|PL|TG)$")]
  if (!length(lipid_cols)) stop("No subclass CE/FC/PL/TG columns found for composition plotting",call.=FALSE)
  lipid_long <- RAW_Data_for_NMR_ANALYSIS |>
    dplyr::mutate(.sample_id=dplyr::row_number()) |>
    dplyr::select(.sample_id,dplyr::all_of(lipid_cols)) |>
    tidyr::pivot_longer(cols=-.sample_id,names_to="feature",values_to="value") |>
    dplyr::mutate(subclass=stringr::str_remove(feature,"_(CE|FC|PL|TG)$"),lipid=stringr::str_extract(feature,"(CE|FC|PL|TG)$"),
      family=dplyr::case_when(stringr::str_detect(subclass,"VLDL")~"VLDL",subclass=="IDL"~"IDL/LDL",stringr::str_detect(subclass,"LDL")~"IDL/LDL",stringr::str_detect(subclass,"HDL")~"HDL",TRUE~NA_character_),
      subclass=factor(subclass,levels=subclass_order),family=factor(family,levels=c("VLDL","IDL/LDL","HDL")),lipid=factor(lipid,levels=c("TG","CE","FC","PL"))) |>
    dplyr::filter(!is.na(family),!is.na(lipid),!is.na(subclass))
  comp_long <- lipid_long |> dplyr::group_by(.sample_id,subclass) |> dplyr::mutate(total_subclass_lipid=sum(value,na.rm=TRUE),pct=100*value/total_subclass_lipid) |> dplyr::ungroup()
  dist_long <- lipid_long |> dplyr::group_by(.sample_id,lipid) |> dplyr::mutate(total_lipid_across_subclasses=sum(value,na.rm=TRUE),pct=100*value/total_lipid_across_subclasses) |> dplyr::ungroup()
  list(comp_long=comp_long,dist_long=dist_long)
}

.build_hdl_summary <- function() {
  hdl_columns <- setdiff(grep("_HDL_",names(RAW_Data_for_NMR_ANALYSIS),value=TRUE),"non_HDL_C")
  assert_columns(RAW_Data_for_NMR_ANALYSIS,c("lifestyle_group_MW",hdl_columns),"raw NMR HDL subclass data")
  hdl_long <- RAW_Data_for_NMR_ANALYSIS |>
    dplyr::select(lifestyle_group_MW,dplyr::matches("^(XL|L|M|S)_HDL_")) |>
    tidyr::pivot_longer(cols=-lifestyle_group_MW,names_to="HDL_Type",values_to="Value") |>
    dplyr::mutate(SubClass=dplyr::case_when(stringr::str_starts(HDL_Type,"XL_")~"Extra Large",stringr::str_starts(HDL_Type,"L_")~"Large",stringr::str_starts(HDL_Type,"M_")~"Medium",stringr::str_starts(HDL_Type,"S_")~"Small",TRUE~NA_character_),
      Particle=dplyr::case_when(stringr::str_detect(HDL_Type,"_FC$")~"Free Cholesterol",stringr::str_detect(HDL_Type,"_PL$")~"Phospholipids",stringr::str_detect(HDL_Type,"_CE$")~"Cholesterol Ester",stringr::str_detect(HDL_Type,"_TG$")~"Triglycerides",stringr::str_detect(HDL_Type,"_C$")~"Cholesterol",stringr::str_detect(HDL_Type,"_P$")~"No. of Particles",stringr::str_detect(HDL_Type,"_L$")~"Total Lipids",TRUE~NA_character_)) |>
    dplyr::filter(!is.na(SubClass),!is.na(Particle))
  hdl_summary <- hdl_long |> dplyr::group_by(lifestyle_group_MW,Particle,SubClass) |> dplyr::summarise(Mean_Value=mean(Value,na.rm=TRUE),.groups="drop") |> dplyr::group_by(lifestyle_group_MW,Particle) |> dplyr::mutate(Total_Mean=sum(Mean_Value),Percentage=Mean_Value/Total_Mean*100,Label=paste0(round(Percentage,1),"%")) |> dplyr::ungroup()
  hdl_whole_summary <- hdl_long |> dplyr::group_by(Particle,SubClass) |> dplyr::summarise(Mean_Value=mean(Value,na.rm=TRUE),.groups="drop") |> dplyr::group_by(Particle) |> dplyr::mutate(Total_Mean=sum(Mean_Value),Percentage=Mean_Value/Total_Mean*100,Label=paste0(round(Percentage,1),"%"),lifestyle_group_MW="WholePopulation") |> dplyr::ungroup()
  dplyr::bind_rows(hdl_summary,hdl_whole_summary) |> dplyr::mutate(lifestyle_group_MW=as.character(lifestyle_group_MW)) |> dplyr::filter(!is.na(lifestyle_group_MW))
}

with_analysis_dir("lipoprotein_composition", {
  ensure_dirs(c("figures","tables","plot_data","model_results","diagnostics"))
  if (.long_stage %in% c("all","statistics")) {
    run_archived_lines("NMR_Volcanoes_Apr_2026.R",2074,2618)

    # Preserve the authoritative across-subclass PERMANOVA, but label its
    # question and correction family explicitly.
    pairwise_comp_results <- pairwise_comp_results |>
      dplyr::mutate(
        scientific_question = "Does four-part lipid composition differ between these subclasses?",
        multiplicity_family = "all pairwise subclass PERMANOVA comparisons"
      )
    utils::write.csv(pairwise_comp_results,
      "Compositional_Pairwise_Subclass_PERMANOVA_FDR.csv", row.names=FALSE)

    # Integrate the existing dispersion check into a saved interpretation.
    subclass_dispersion_anova <- as.data.frame(stats::anova(bd))
    subclass_dispersion_perm <- as.data.frame(vegan::permutest(bd, permutations=999)$tab)
    subclass_dispersion <- data.frame(
      comparison="subclass", anova_F=subclass_dispersion_anova$`F value`[1],
      anova_p=subclass_dispersion_anova$`Pr(>F)`[1],
      permutation_F=subclass_dispersion_perm$F[1],
      permutation_p=subclass_dispersion_perm$`Pr(>F)`[1],
      interpretation=ifelse(subclass_dispersion_perm$`Pr(>F)`[1] < .05,
        "CAUTION: subclass dispersions differ; PERMANOVA may reflect centroid and dispersion differences.",
        "No evidence of unequal subclass dispersion at alpha=0.05; interpret PERMANOVA primarily as a centroid difference."))
    utils::write.csv(subclass_dispersion,
      "Compositional_Subclass_Betadisper_Diagnostic.csv", row.names=FALSE)

    # Lifestyle is a between-participant exposure. It cannot be tested by
    # permuting labels within participant, so fit one adjusted PERMANOVA per
    # subclass (one observation per participant in each test).
    participant_covariates <- RAW_Data_for_NMR_ANALYSIS |>
      dplyr::transmute(.sample_id=dplyr::row_number(),
        lifestyle=factor(standardize_lifestyle(lifestyle_group_MW),
                         levels=c("Rural","Urban")),
        Age=suppressWarnings(as.numeric(as.character(Age))), Sex=factor(Sex))
    lifestyle_clr <- clr_df |>
      dplyr::left_join(participant_covariates, by=".sample_id") |>
      tidyr::drop_na(lifestyle, Age, Sex)

    lifestyle_permanova <- purrr::map_dfr(levels(droplevels(lifestyle_clr$subclass)),
      function(sc) {
        d <- lifestyle_clr |> dplyr::filter(subclass==sc) |> droplevels()
        parts <- as.matrix(d[,c("TG","CE","FC","PL")])
        counts <- table(d$lifestyle)
        if (nrow(d)<10 || length(counts)<2 || any(counts<2) || nlevels(d$Sex)<2)
          return(tibble::tibble(subclass=sc, pseudo_F=NA_real_, R2=NA_real_,
            p_value=NA_real_, dispersion_F=NA_real_, dispersion_p=NA_real_, N=nrow(d),
            status="insufficient_data"))
        set.seed(20260715)
        pm <- vegan::adonis2(parts ~ lifestyle + splines::ns(Age,3) + Sex,
          data=d, permutations=999, method="euclidean", by="margin")
        dist_d <- stats::dist(parts)
        disp <- vegan::betadisper(dist_d, d$lifestyle)
        set.seed(20260715)
        disp_tab <- as.data.frame(vegan::permutest(disp, permutations=999)$tab)
        tibble::tibble(subclass=sc, pseudo_F=pm["lifestyle","F"],
          R2=pm["lifestyle","R2"], p_value=pm["lifestyle","Pr(>F)"],
          dispersion_F=disp_tab$F[1], dispersion_p=disp_tab$`Pr(>F)`[1],
          N=nrow(d), status="fitted")
      }) |>
      dplyr::mutate(
        p_fdr_bh=stats::p.adjust(p_value, method="BH"),
        reference_group="Rural", comparison_group="Urban",
        model="CLR composition ~ lifestyle + ns(Age, 3) + Sex",
        multiplicity_family="14 subclass-specific Rural-versus-Urban PERMANOVA tests",
        interpretation_qualifier=dplyr::case_when(
          status!="fitted" ~ "Not interpreted: insufficient data.",
          dispersion_p < .05 ~ "CAUTION: lifestyle-group dispersions differ; PERMANOVA may reflect centroid and dispersion differences.",
          TRUE ~ "No evidence of unequal lifestyle-group dispersion at alpha=0.05; interpret primarily as a centroid difference."))
    utils::write.csv(lifestyle_permanova,
      "Compositional_Lifestyle_Within_Subclass_Adjusted_PERMANOVA_BH_FDR.csv",
      row.names=FALSE)
  }
  if (.long_stage %in% c("all","plots")) {
    hdl_combined_summary <- .build_hdl_summary()
    run_archived_lines("NMR_Volcanoes_Apr_2026.R",2628,2714)
    plot_objects <- .build_composition_plot_data()
    .atomic_csv <- function(x,path) {tmp<-paste0(path,".tmp");utils::write.csv(x,tmp,row.names=FALSE);if(file.info(tmp)$size<=0)stop("Empty temporary output: ",tmp);if(file.exists(path))file.remove(path);if(!file.rename(tmp,path))stop("Could not finalize output: ",path)}
    .atomic_csv(plot_objects$comp_long,file.path("plot_data","lipoprotein_composition_exact_plot_data.csv"))
    .atomic_csv(plot_objects$dist_long,file.path("plot_data","lipoprotein_distribution_exact_plot_data.csv"))
  }
  for (f in list.files(pattern="\\.png$")) {dest<-file.path("figures",f);if(file.exists(dest))file.remove(dest);file.rename(f,dest)}
  for (f in list.files(pattern="\\.csv$")) {dest<-file.path("model_results",f);if(file.exists(dest))file.remove(dest);file.rename(f,dest)}
})
write_analysis_manifest("lipoprotein_composition","NMR_Volcanoes_Apr_2026.R",notes=paste("Completed stage:",.long_stage))
