.local_file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
.local_frame_files <- unlist(lapply(sys.frames(),function(x) if(is.null(x$ofile)) NA_character_ else x$ofile),use.names=FALSE)
.local_frame_files <- .local_frame_files[!is.na(.local_frame_files)]
.local_file <- if(length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else if(length(.local_frame_files)) tail(.local_frame_files,1) else ""
.local_root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset="")
if (!file.exists(file.path(.local_root,"R","standalone_bootstrap.R"))) {
  .local_candidates <- c(if(nzchar(.local_file)) dirname(dirname(normalizePath(.local_file,mustWork=FALSE))) else character(),getwd(),dirname(getwd()))
  .local_root <- .local_candidates[file.exists(file.path(.local_candidates,"R","standalone_bootstrap.R"))][1]
}
if (is.na(.local_root)||!nzchar(.local_root)) stop("Cannot locate project root for 21_lipoprotein_cargo_enrichment.R",call.=FALSE)
source(file.path(.local_root,"R","standalone_bootstrap.R"))
standalone_initialize(require_nmr_data=FALSE)

with_analysis_dir("lipoprotein_cargo_enrichment", {
  ensure_dirs(c("figures", "tables", "plot_data", "model_results", "diagnostics"))

  dat <- readRDS(project_path("data", "processed", "nmr_analysis_selected_raw_scale.rds"))
  assert_columns(dat, c("lifestyle_group_MW", "Age", "Sex"), "processed NMR analysis data")
  dat$lifestyle_group_MW <- standardize_lifestyle(dat$lifestyle_group_MW)
  validate_two_groups(dat$lifestyle_group_MW, "cargo-enrichment lifestyle")

  subclass_order <- c(
    "XXL_VLDL", "XL_VLDL", "L_VLDL", "M_VLDL", "S_VLDL", "XS_VLDL",
    "IDL", "L_LDL", "M_LDL", "S_LDL", "XL_HDL", "L_HDL", "M_HDL", "S_HDL"
  )
  cargo_order <- c("TG", "PL", "CE", "FC")
  expected_cols <- as.vector(outer(subclass_order, cargo_order, paste, sep = "_"))
  assert_columns(dat, expected_cols, "processed NMR subclass composition data")

  composition_wide <- dat |>
    dplyr::mutate(
      .sample_id = dplyr::row_number(),
      lifestyle = factor(lifestyle_group_MW, levels = c("Rural", "Urban")),
      Age = suppressWarnings(as.numeric(as.character(Age))),
      Sex = factor(Sex)
    ) |>
    dplyr::select(.sample_id, lifestyle, Age, Sex, dplyr::all_of(expected_cols)) |>
    tidyr::pivot_longer(
      cols = dplyr::all_of(expected_cols), names_to = "feature", values_to = "value"
    ) |>
    dplyr::mutate(
      subclass = stringr::str_remove(feature, "_(TG|PL|CE|FC)$"),
      cargo = stringr::str_extract(feature, "(TG|PL|CE|FC)$"),
      value = suppressWarnings(as.numeric(as.character(value)))
    ) |>
    dplyr::select(-feature) |>
    tidyr::pivot_wider(names_from = cargo, values_from = value) |>
    dplyr::filter(stats::complete.cases(TG, PL, CE, FC))

  composition_parts <- as.matrix(composition_wide[, cargo_order])
  if (any(composition_parts < 0, na.rm = TRUE)) {
    stop("Subclass lipid composition contains negative values; CLR cannot be calculated.")
  }
  zero_count <- sum(composition_parts == 0, na.rm = TRUE)
  if (zero_count > 0) {
    composition_parts <- zCompositions::cmultRepl(
      composition_parts, label = 0, method = "CZM", output = "p-counts"
    )
  }
  colnames(composition_parts) <- cargo_order
  composition_parts <- composition_parts / rowSums(composition_parts)
  clr_parts <- compositions::clr(composition_parts)
  colnames(clr_parts) <- paste0("CLR_", cargo_order)

  clr_wide <- dplyr::bind_cols(
    composition_wide |> dplyr::select(.sample_id, lifestyle, Age, Sex, subclass),
    as.data.frame(composition_parts) |> dplyr::rename_with(~paste0("proportion_", .x)),
    as.data.frame(clr_parts)
  )
  clr_long <- clr_wide |>
    tidyr::pivot_longer(
      cols = dplyr::starts_with("CLR_"), names_to = "cargo", values_to = "CLR_cargo"
    ) |>
    dplyr::mutate(cargo = stringr::str_remove(cargo, "^CLR_"))

  fit_one <- function(subclass_name, cargo_name) {
    model_data <- clr_long |>
      dplyr::filter(subclass == subclass_name, cargo == cargo_name) |>
      dplyr::select(CLR_cargo, lifestyle, Age, Sex) |>
      tidyr::drop_na() |>
      droplevels()
    counts <- table(model_data$lifestyle)
    n_rural <- if ("Rural" %in% names(counts)) unname(counts[["Rural"]]) else 0L
    n_urban <- if ("Urban" %in% names(counts)) unname(counts[["Urban"]]) else 0L
    if (nrow(model_data) < 10 || n_rural < 2 || n_urban < 2 || nlevels(model_data$Sex) < 2) {
      return(tibble::tibble(
        subclass = subclass_name, cargo = cargo_name, beta = NA_real_, std_error = NA_real_,
        conf_low = NA_real_, conf_high = NA_real_, p_value = NA_real_, N = nrow(model_data),
        n_Rural = n_rural, n_Urban = n_urban, model_status = "insufficient_data"
      ))
    }
    fit <- stats::lm(CLR_cargo ~ lifestyle + splines::ns(Age, 3) + Sex, data = model_data)
    robust <- lmtest::coeftest(fit, vcov. = sandwich::vcovHC(fit, type = "HC3"))
    term <- "lifestyleUrban"
    if (!term %in% rownames(robust)) stop("Expected lifestyleUrban coefficient was not fitted for ", subclass_name, " / ", cargo_name)
    beta <- unname(robust[term, "Estimate"])
    se <- unname(robust[term, "Std. Error"])
    p <- unname(robust[term, "Pr(>|t|)"])
    critical <- stats::qt(0.975, df = stats::df.residual(fit))
    tibble::tibble(
      subclass = subclass_name, cargo = cargo_name, beta = beta, std_error = se,
      conf_low = beta - critical * se, conf_high = beta + critical * se, p_value = p,
      N = nrow(model_data), n_Rural = n_rural, n_Urban = n_urban, model_status = "fitted"
    )
  }

  tests <- tidyr::crossing(subclass = subclass_order, cargo = cargo_order)
  results <- purrr::map2_dfr(tests$subclass, tests$cargo, fit_one) |>
    dplyr::mutate(
      p_fdr_bh = stats::p.adjust(p_value, method = "BH"),
      significant_fdr = !is.na(p_fdr_bh) & p_fdr_bh < 0.05,
      enrichment_direction = dplyr::case_when(
        is.na(beta) ~ NA_character_, beta > 0 ~ "Urban", beta < 0 ~ "Rural", TRUE ~ "No difference"
      ),
      reference_group = "Rural",
      model_formula = "CLR_cargo ~ lifestyle + ns(Age, 3) + Sex",
      variance_estimator = "HC3",
      analysis_type = "subclass-specific relative cargo CLR regression",
      multiplicity_family = "all 56 subclass-by-cargo lifestyle tests"
    ) |>
    dplyr::arrange(match(subclass, subclass_order), match(cargo, cargo_order))

  subclass_labels <- c(
    XXL_VLDL = "Extremely large VLDL", XL_VLDL = "Extra-large VLDL",
    L_VLDL = "Large VLDL", M_VLDL = "Medium VLDL", S_VLDL = "Small VLDL",
    XS_VLDL = "Extra-small VLDL", IDL = "IDL", L_LDL = "Large LDL",
    M_LDL = "Medium LDL", S_LDL = "Small LDL", XL_HDL = "Extra-large HDL",
    L_HDL = "Large HDL", M_HDL = "Medium HDL", S_HDL = "Small HDL"
  )
  cargo_labels <- c(TG = "triglycerides", PL = "phospholipids", CE = "cholesterol esters", FC = "free cholesterol")
  family_for <- function(x) dplyr::case_when(
    stringr::str_detect(x, "VLDL$") ~ "VLDL", x == "IDL" ~ "IDL",
    stringr::str_detect(x, "LDL$") ~ "LDL", stringr::str_detect(x, "HDL$") ~ "HDL"
  )
  plot_data <- results |>
    dplyr::filter(significant_fdr) |>
    dplyr::mutate(
      family = factor(family_for(subclass), levels = c("HDL", "LDL", "VLDL", "IDL")),
      trait_label = paste(unname(subclass_labels[subclass]), unname(cargo_labels[cargo]), sep = " — "),
      direction = factor(enrichment_direction, levels = c("Rural", "Urban")),
      fdr_label = paste0("FDR = ", formatC(p_fdr_bh, format = "g", digits = 2))
    )

  utils::write.csv(results, file.path("model_results", "lipoprotein_cargo_enrichment_rural_reference_hc3_bh_fdr_all_tests.csv"), row.names = FALSE)
  utils::write.csv(results |> dplyr::filter(significant_fdr), file.path("tables", "lipoprotein_cargo_enrichment_bh_fdr_significant_results.csv"), row.names = FALSE)
  utils::write.csv(plot_data, file.path("plot_data", "lipoprotein_cargo_enrichment_significant_forest_plot_data.csv"), row.names = FALSE)
  saveRDS(clr_wide, file.path("plot_data", "lipoprotein_cargo_enrichment_exact_clr_analysis_data.rds"))
  utils::write.csv(
    data.frame(total_tests = nrow(results), fitted_tests = sum(results$model_status == "fitted"),
               significant_fdr = sum(results$significant_fdr), zero_values_replaced = zero_count,
               reference_group = "Rural"),
    file.path("diagnostics", "lipoprotein_cargo_enrichment_analysis_summary.csv"), row.names = FALSE
  )

  if (nrow(plot_data) > 0) {
    
    plot_data <- plot_data |>
      dplyr::arrange(family, beta) |>
      dplyr::mutate(
        trait_label = factor(trait_label, levels = unique(trait_label))
      )
    
    y_limit <- 0.60
    cap_inset <- 0.015
    
    plot_data <- plot_data |>
      dplyr::mutate(
        beta_plot = pmax(pmin(beta, y_limit), -y_limit),
        conf_low_plot = pmax(pmin(conf_low, y_limit - cap_inset), -y_limit + cap_inset),
        conf_high_plot = pmax(pmin(conf_high, y_limit - cap_inset), -y_limit + cap_inset),
        clipped = conf_low < -y_limit | conf_high > y_limit
      )
    
    p <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(
        x = trait_label,
        y = beta_plot,
        color = direction
      )
    ) +
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dashed",
        color = "grey55",
        linewidth = 0.6
      ) +
      ggplot2::geom_errorbar(
        ggplot2::aes(
          ymin = conf_low_plot,
          ymax = conf_high_plot
        ),
        width = 0.14,
        linewidth = 0.7
      ) +
      ggplot2::geom_point(size = 3) +
      
      ggplot2::facet_grid(
        . ~ family,
        scales = "free_x",
        space = "free_x"
      ) +
      
      ggplot2::scale_color_manual(
        values = c(
          Rural = RURAL_COLOR,
          Urban = URBAN_COLOR
        ),
        drop = FALSE
      ) +
      
      ggplot2::coord_cartesian(
        ylim = c(-y_limit, y_limit),
        clip = "off"
      ) +
      
      ggplot2::labs(
        title = "Lifestyle differences in relative 
        lipoprotein cargo composition",
        subtitle = paste0(
          "CLR models adjusted for age and sex; 
          Rural is the reference group. ",
          "Only FDR-significant results are shown;\nconfidence intervals ",
          "extending beyond the displayed range are trimmed."
        ),
        x = NULL,
        y = "βeta\nRural enriched  \u2190  0  \u2192  Urban enriched",
        color = "Higher relative cargo balance"
      ) +
      
      theme_publication(base_size = 12) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          face = "bold",
          size = 14
        ),
        plot.subtitle = ggplot2::element_text(
          size = 10,
          margin = ggplot2::margin(b = 12)
        ),
        strip.background = ggplot2::element_rect(
          fill = "grey96",
          color = "grey35",
          linewidth = 0.6
        ),
        strip.text = ggplot2::element_text(
          face = "bold",
          size = 11
        ),
        legend.position = "top",
        legend.title = ggplot2::element_text(face = "bold"),
        axis.text.y = ggplot2::element_text(
          size = 10
        ),
        axis.text.x = ggplot2::element_text(
          size = 10,
          angle = 45,
          hjust = 1,
          vjust = 1
        ),
        axis.title.y = ggplot2::element_text(
          size = 11,
          margin = ggplot2::margin(r = 10)
        ),
        panel.spacing.x = grid::unit(1.1, "lines"),
        plot.margin = ggplot2::margin(10, 20, 115, 110)
      )
    
    ggplot2::ggsave(
      file.path(
        "figures",
        "lipoprotein_cargo_enrichment_rural_vs_urban_hc3_bh_fdr_significant_forest.png"
      ),
      p,
      width = 18,
      height = 8,
      dpi = 300
    )

    ggplot2::ggsave(
      file.path(
        "figures",
        "lipoprotein_cargo_enrichment_rural_vs_urban_hc3_bh_fdr_significant_forest.pdf"
      ),
      p,
      width = 18,
      height = 8,
      device = grDevices::cairo_pdf
    )
  }
})

write_analysis_manifest(
  "lipoprotein_cargo_enrichment",
  "NMR_Volcanoes_Apr_2026.R compositional CLR approach; requested Rural-reference lifestyle cargo models",
  notes = "Subclass-specific relative cargo CLR regression (not category over-representation enrichment). Relative within-particle composition only; beta > 0 indicates Urban and beta < 0 indicates Rural. BH correction family: all 56 subclass-by-cargo tests."
)
