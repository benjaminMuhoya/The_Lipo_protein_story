.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 20_volcano_trait_boxplots.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=TRUE)

# One distribution plot for every trait tested by the authoritative volcano model.
# This module reuses STAT_data and anova_results; it does not fit or test models.
if (!exists("STAT_data") || !exists("anova_results")) {
  run_archived_lines("NMR_Volcanoes_Apr_2026.R", 236, 385)
}

with_analysis_dir("lifestyle_volcano_boxplots", {
  class_dirs <- c("HDL", "LDL", "VLDL", "IDL", "Other")
  ensure_dirs(class_dirs)

  model_lookup <- anova_results |>
    dplyr::select(Full_Class, coef, p_value, p_adj, N, n_Urban, n_Rural)

  plot_input <- STAT_data |>
    dplyr::left_join(model_lookup, by = "Full_Class") |>
    dplyr::mutate(
      lifestyle_group_MW = factor(as.character(lifestyle_group_MW), levels = c("Rural", "Urban")),
      output_class = dplyr::case_when(
        SubClass == "Whole" ~ "Other",
        Full_Class %in% c("ApoA1", "ApoB") ~ "Other",
        Lipoprotein == "HDL" ~ "HDL",
        Lipoprotein == "LDL" ~ "LDL",
        Lipoprotein == "VLDL" ~ "VLDL",
        Lipoprotein == "IDL" ~ "IDL",
        TRUE ~ "Other"
      )
    )

  format_beta <- function(x) {
    out <- sprintf("%.2f", x)
    sub("^-", "−", out)
  }
  format_model_p <- function(x) {
    if (is.na(x)) return("NA")
    if (x < 0.001) return("< 0.001")
    if (x < 0.01) return(sprintf("%.3f", x))
    sprintf("%.2f", x)
  }
  safe_filename <- function(x) {
    x <- stringr::str_replace_all(x, "[^A-Za-z0-9._-]+", "_")
    stringr::str_replace_all(x, "_+", "_")
  }

  trait_manifest <- purrr::map_dfr(unique(plot_input$Full_Class), function(trait) {
    df <- plot_input |> dplyr::filter(Full_Class == trait, !is.na(Value), !is.na(lifestyle_group_MW))
    result <- model_lookup |> dplyr::filter(Full_Class == trait) |> dplyr::slice_head(n = 1)
    output_class <- unique(df$output_class)[1]
    if (is.na(output_class) || !output_class %in% class_dirs) output_class <- "Other"

    p_text <- format_model_p(result$p_value)
    annotation <- paste0(
      "Lifestyle β = ", format_beta(result$coef),
      if (startsWith(p_text, "<")) ", P " else ", P = ", p_text
    )
    y_range <- range(df$Value, na.rm = TRUE)
    y_position <- y_range[2] + 0.10 * diff(y_range)
    if (!is.finite(y_position)) y_position <- y_range[2]

    p <- ggplot2::ggplot(df, ggplot2::aes(x = lifestyle_group_MW, y = Value, fill = lifestyle_group_MW)) +
      ggplot2::geom_violin(trim = FALSE, alpha = 0.70, color = NA) +
      ggplot2::geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.90, color = "black") +
      ggplot2::geom_jitter(width = 0.12, alpha = 0.20, size = 0.70) +
      ggplot2::annotate("text", x = 1.5, y = y_position, label = annotation,
                        fontface = "bold", size = 4.0) +
      ggplot2::scale_fill_manual(values = c("Rural" = RURAL_COLOR, "Urban" = URBAN_COLOR)) +
      ggplot2::labs(title = trait, x = NULL, y = "Analyzed value", fill = "Lifestyle") +
      theme_publication(base_size = 13) +
      ggplot2::theme(
        panel.grid.major = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.6),
        legend.position = "none",
        plot.title = ggplot2::element_text(face = "bold", hjust = 0.5, size = 13),
        axis.text = ggplot2::element_text(size = 11)
      )

    filename <- paste0(safe_filename(trait), "__rural_vs_urban_volcano_model_boxplot.png")
    ggplot2::ggsave(file.path(output_class, filename), p,
                    width = 6, height = 5, dpi = 300, bg = "white")

    data.frame(
      Full_Class = trait,
      output_class = output_class,
      filename = file.path(output_class, filename),
      beta_Rural_vs_Urban = result$coef,
      p_value = result$p_value,
      p_bonferroni = result$p_adj,
      N = result$N,
      n_Rural = result$n_Rural,
      n_Urban = result$n_Urban,
      annotation = annotation,
      stringsAsFactors = FALSE
    )
  })

  utils::write.csv(trait_manifest, "volcano_trait_boxplot_manifest.csv", row.names = FALSE)
  utils::write.csv(plot_input, "volcano_trait_boxplot_exact_analyzed_data.csv", row.names = FALSE)
})

write_analysis_manifest(
  "lifestyle_volcano_boxplots",
  "NMR_Volcanoes_Apr_2026.R STAT_data and anova_results; no additional statistical tests"
)
