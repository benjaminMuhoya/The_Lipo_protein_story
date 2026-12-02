.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset=""); if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) { .local_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1]); .local_root <- dirname(dirname(normalizePath(.local_file,mustWork=TRUE))) }
source(file.path(.local_root,"R","standalone_bootstrap.R")); root <- find_pipeline_root(); Sys.setenv(JULY_2026_PIPELINE_ROOT=root); source(file.path(root,"R","project_helpers.R")); source(file.path(root,"R","meta_analysis_helpers.R")); meta_initialize(c("dplyr","ggplot2","ggrepel","gridExtra"))
dirs <- meta_dirs("pairwise_cohens_d")
meta_capture(file.path(dirs["logs"], "run.log"), {
  dat <- meta_read_raw(); ref <- "Framingham_study"
  calc <- function(mean_col, sd_col, trait) {
    x <- data.frame(Population=dat$Population, Mean=dat[[mean_col]], SD=dat[[sd_col]], N=dat$N)
    x <- x[stats::complete.cases(x) & x$N > 30 & x$SD >= 0, ]
    rr <- x[x$Population == ref, ]; if (nrow(rr) != 1) stop("Framingham reference must occur exactly once after N > 30 filtering")
    x <- x[x$Population != ref, ]; psd <- sqrt(((rr$N-1)*rr$SD^2 + (x$N-1)*x$SD^2)/(rr$N+x$N-2))
    d <- (x$Mean-rr$Mean)/psd; se <- sqrt((rr$N+x$N)/(rr$N*x$N)+d^2/(2*(rr$N+x$N-2)))
    data.frame(Trait=trait, Population=x$Population, group_mean=x$Mean, group_sd=x$SD, group_n=x$N,
               reference_mean=rr$Mean, reference_sd=rr$SD, reference_n=rr$N, pooled_sd=psd,
               cohens_d=d, std_error=se, ci_lower=d-1.96*se, ci_upper=d+1.96*se,
               threshold_significant=(d>1 & d-1.96*se>1)|(d< -1 & d+1.96*se< -1),
               model="Pairwise Cohen's d; pooled two-group SD; group minus Framingham", stringsAsFactors=FALSE)
  }
  res <- dplyr::bind_rows(lapply(seq_len(nrow(meta_traits)), function(i) calc(meta_traits$mean_col[i], meta_traits$sd_col[i], meta_traits$trait[i])))
  out_table <- file.path(dirs["tables"], "pairwise_cohens_d_vs_framingham_complete.csv"); utils::write.csv(res,out_table,row.names=FALSE)
  forest_panel <- function(z, title, accent) {
    z <- z[z$cohens_d >= -5 & z$cohens_d <= 5, ]; z$Population_ordered <- reorder(z$Population,z$cohens_d)
    hi <- z[grepl("TURKANA_pastoralist$|UK Biobank - Healthy",z$Population), ]; hi$label <- ifelse(grepl("TURKANA",hi$Population),"TURKANA","UK Bio")
    ggplot2::ggplot(z,ggplot2::aes(cohens_d,Population_ordered))+
      ggplot2::geom_errorbar(ggplot2::aes(xmin=ci_lower,xmax=ci_upper,color=threshold_significant),orientation="y",width=.16,linewidth=.35)+
      ggplot2::geom_point(ggplot2::aes(color=threshold_significant),size=1.15,alpha=.85)+
      ggplot2::geom_point(data=hi,shape=21,size=3.7,stroke=1.2,fill="white",color="black")+
      ggrepel::geom_text_repel(data=hi,ggplot2::aes(label=label),size=6.2,fontface="bold",color="black",box.padding=.25,point.padding=.2,segment.color="grey60",min.segment.length=0,max.overlaps=Inf,direction="y",nudge_x=.3)+
      ggplot2::geom_vline(xintercept=0,linetype="dashed",linewidth=1.25,color="grey25")+ggplot2::geom_vline(xintercept=c(-1,1),linewidth=1.6,color=accent)+
      ggplot2::scale_color_manual(values=c(`TRUE`=accent,`FALSE`="black"),guide="none")+ggplot2::labs(title=title,x=NULL,y=NULL)+ggplot2::coord_cartesian(clip="off")+
      theme_publication(base_size=10)+ggplot2::theme(panel.grid.major.y=ggplot2::element_blank(),panel.grid.minor=ggplot2::element_blank(),panel.grid.major.x=ggplot2::element_line(color="grey92",linewidth=.25),axis.text.y=ggplot2::element_text(size=1.8,color="grey75"),axis.text.x=ggplot2::element_text(size=20,color="black"),plot.title=ggplot2::element_text(face="bold",size=28,hjust=.5),plot.margin=ggplot2::margin(8,20,8,8))
  }
  panels <- lapply(seq_len(nrow(meta_traits)),function(i) forest_panel(res[res$Trait==meta_traits$trait[i],],ifelse(meta_traits$trait[i]=="Total Cholesterol","Chol",meta_traits$trait[i]),meta_traits$color[i]))
  grob <- gridExtra::arrangeGrob(grobs=panels,ncol=3,left=grid::textGrob("Population",rot=90,gp=grid::gpar(fontsize=24)),bottom=grid::textGrob("Cohen's d (population minus Framingham)",gp=grid::gpar(fontsize=24)))
  fig <- file.path(dirs["figures"],"SMD_vs_Framingham_pairwise_shared_axes.png"); ggplot2::ggsave(fig,grob,width=16,height=20,dpi=600,bg="white")
  qc <- data.frame(input_md5=unname(tools::md5sum(meta_input_path())), reference=ref, n_results=nrow(res), formula="(group mean - reference mean) / pooled pairwise SD")
  qcfile <- file.path(dirs["diagnostics"],"reproduction_checks.csv"); utils::write.csv(qc,qcfile,row.names=FALSE)
  meta_write_manifest("pairwise_cohens_d","reproduced",c(out_table,fig,qcfile),"Exact retained pairwise formula and N > 30 filter.")
})
