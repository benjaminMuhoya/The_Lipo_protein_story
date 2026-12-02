#!/usr/bin/env Rscript

.local_file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.local_file <- if (length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else ""
.local_candidates <- c(
  if (nzchar(.local_file)) dirname(dirname(normalizePath(.local_file, mustWork = FALSE))) else character(),
  getwd(), dirname(getwd())
)
.local_root <- .local_candidates[
  file.exists(file.path(.local_candidates, "R", "standalone_bootstrap.R"))
][1]
if (is.na(.local_root) || !nzchar(.local_root)) {
  stop("Cannot locate project root for 19_apoe_homozygous_nmr.R", call. = FALSE)
}
source(file.path(.local_root, "R", "standalone_bootstrap.R"))
standalone_initialize(require_nmr_data = FALSE)

required_packages <- c(
  "dplyr", "ggplot2", "ggrepel", "lmtest", "purrr", "rio",
  "sandwich", "splines", "stringr", "tibble", "tidyr"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Missing packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

genotype_file <- project_path(
  "data", "raw", "framingham", "turkana_apoe_19Aug2025.txt"
)
nmr_file <- project_path(
  "data", "processed", "nmr_analysis_log10_scaled_iqr_filtered.rds"
)
raw_nmr_file <- project_path("data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
assert_required_files(c(genotype_file, nmr_file, raw_nmr_file))

genotypes <- rio::import(genotype_file)
nmr <- readRDS(nmr_file)
assert_columns(
  genotypes,
  c("individuals_barcode_number", "date", "rs429358", "rs7412"),
  "APOE genotype input"
)
assert_columns(nmr, c("Unique.ID", "Age", "Sex"), "transformed NMR input")

genotypes <- genotypes |>
  dplyr::transmute(
    barcode = as.character(individuals_barcode_number),
    genotype_date = as.Date(date),
    rs429358 = as.character(rs429358),
    rs7412 = as.character(rs7412),
    apoe_genotype = dplyr::case_when(
      rs429358 == "T/T" & rs7412 == "T/T" ~ "APOE ε2/ε2",
      rs429358 == "T/T" & rs7412 == "C/C" ~ "APOE ε3/ε3",
      rs429358 == "C/C" & rs7412 == "C/C" ~ "APOE ε4/ε4",
      TRUE ~ NA_character_
    )
  )
if (anyDuplicated(genotypes$barcode)) {
  stop("The APOE genotype input has duplicated participant barcodes")
}

nmr <- nmr |>
  dplyr::mutate(
    barcode = stringr::str_match(as.character(Unique.ID), "^[^_]+_([0-9]+)_[^_]+$")[, 2],
    nmr_date = as.Date(substr(as.character(Unique.ID), 1, 10))
  )
if (any(is.na(nmr$barcode))) stop("Could not extract a barcode from every NMR Unique.ID")

joined <- nmr |>
  dplyr::inner_join(genotypes, by = "barcode") |>
  dplyr::filter(!is.na(apoe_genotype)) |>
  dplyr::mutate(
    date_distance_days = abs(as.numeric(nmr_date - genotype_date)),
    exact_date_match = nmr_date == genotype_date
  ) |>
  dplyr::arrange(barcode, date_distance_days, Unique.ID) |>
  dplyr::group_by(barcode) |>
  dplyr::slice_head(n = 1) |>
  dplyr::ungroup()
if (anyDuplicated(joined$barcode)) stop("Participant-level deduplication failed")

group_levels <- c("APOE ε3/ε3", "APOE ε2/ε2", "APOE ε4/ε4")
joined <- joined |>
  dplyr::mutate(
    apoe_genotype = factor(apoe_genotype, levels = group_levels),
    Sex = factor(stringr::str_to_title(as.character(Sex)), levels = c("Female", "Male"))
  )

raw_header <- names(utils::read.csv(raw_nmr_file, nrows = 0, check.names = TRUE))
nmr_features <- raw_header |>
  grep(pattern = "^Nightingale_NMR_", value = TRUE) |>
  stringr::str_remove("^Nightingale_NMR_") |>
  setdiff(stringr::str_remove(
    grep("_pct$", raw_header, value = TRUE), "^Nightingale_NMR_"
  )) |>
  intersect(names(joined)) |>
  unique()
nmr_features <- nmr_features[
  vapply(joined[nmr_features], function(x) is.numeric(x) && any(!is.na(x)), logical(1))
]
if (!length(nmr_features)) stop("No transformed NMR features were identified")

group_counts <- table(joined$apoe_genotype)
cat("Detected genotype columns: rs429358 and rs7412\n")
cat("Included genotype labels:", paste(group_levels, collapse = " | "), "\n")
print(data.frame(genotype = names(group_counts), N = as.integer(group_counts)))
cat("Excluded: all heterozygous or phase-ambiguous APOE combinations\n")
cat("Reference genotype: APOE ε3/ε3\n")
cat("NMR feature count:", length(nmr_features), "\n")
cat("Final model formula: NMR_feature ~ apoe_genotype + ns(Age, 3) + Sex\n")

output_root <- project_path("results", "apoe")
dirs <- file.path(output_root, c(
  "tables", "model_results", "figures", "significant_feature_boxplots", "diagnostics"
))
invisible(vapply(dirs, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
names(dirs) <- c(
  "tables", "model_results", "figures", "significant_feature_boxplots", "diagnostics"
)

coding_table <- tibble::tibble(
  apoe_genotype = group_levels,
  rs429358_genotype = c("T/T", "T/T", "C/C"),
  rs7412_genotype = c("C/C", "T/T", "C/C"),
  included = TRUE,
  interpretation = "Unambiguous homozygous APOE diplotype"
)
utils::write.csv(
  coding_table, file.path(dirs["tables"], "apoe_homozygous_genotype_definitions.csv"),
  row.names = FALSE
)

covariate_summary <- joined |>
  dplyr::group_by(apoe_genotype) |>
  dplyr::summarise(
    N = dplyr::n(),
    exact_date_match_N = sum(exact_date_match),
    Age_mean = mean(Age, na.rm = TRUE),
    Age_sd = stats::sd(Age, na.rm = TRUE),
    Age_median = stats::median(Age, na.rm = TRUE),
    Age_IQR = stats::IQR(Age, na.rm = TRUE),
    Female_N = sum(Sex == "Female", na.rm = TRUE),
    Male_N = sum(Sex == "Male", na.rm = TRUE),
    Age_or_Sex_missing_N = sum(!stats::complete.cases(Age, Sex)),
    .groups = "drop"
  )
utils::write.csv(
  covariate_summary,
  file.path(dirs["tables"], "apoe_homozygous_counts_and_covariate_summary.csv"),
  row.names = FALSE
)

contrast_definitions <- list(
  "APOE ε2/ε2 - APOE ε3/ε3" = c(1, 0),
  "APOE ε4/ε4 - APOE ε3/ε3" = c(0, 1),
  "APOE ε2/ε2 - APOE ε4/ε4" = c(1, -1)
)

robust_omnibus <- function(fit, terms) {
  beta <- stats::coef(fit)[terms]
  v <- sandwich::vcovHC(fit, type = "HC3")[terms, terms, drop = FALSE]
  q <- length(beta)
  f_stat <- as.numeric(crossprod(beta, solve(v, beta)) / q)
  df2 <- stats::df.residual(fit)
  c(F = f_stat, df1 = q, df2 = df2,
    p = stats::pf(f_stat, q, df2, lower.tail = FALSE))
}

fit_one <- function(feature) {
  d <- joined |>
    dplyr::transmute(
      outcome = suppressWarnings(as.numeric(as.character(.data[[feature]]))),
      apoe_genotype, Age = suppressWarnings(as.numeric(as.character(Age))), Sex
    ) |>
    tidyr::drop_na() |>
    droplevels()
  counts <- table(d$apoe_genotype)
  if (length(counts) != 3L || any(counts < 2L) || nrow(d) < 20L ||
      !is.finite(stats::sd(d$outcome)) || stats::sd(d$outcome) == 0) {
    return(list(feature = feature, status = "not_fitted", data = d))
  }

  fit <- stats::lm(
    outcome ~ apoe_genotype + splines::ns(Age, 3) + Sex,
    data = d
  )
  terms <- grep("^apoe_genotype", names(stats::coef(fit)), value = TRUE)
  expected_terms <- paste0("apoe_genotype", group_levels[-1])
  if (!identical(terms, expected_terms)) {
    stop("Coefficient-label validation failed for ", feature)
  }
  beta <- stats::coef(fit)[terms]
  v <- sandwich::vcovHC(fit, type = "HC3")[terms, terms, drop = FALSE]
  df <- stats::df.residual(fit)
  omnibus <- robust_omnibus(fit, terms)

  contrasts <- purrr::imap_dfr(contrast_definitions, function(weights, label) {
    estimate <- sum(weights * beta)
    se <- sqrt(as.numeric(t(weights) %*% v %*% weights))
    statistic <- estimate / se
    p_value <- 2 * stats::pt(abs(statistic), df = df, lower.tail = FALSE)
    tibble::tibble(
      feature = feature,
      contrast = label,
      estimate = estimate,
      robust_se_HC3 = se,
      statistic = statistic,
      conf_low_95 = estimate - stats::qt(0.975, df) * se,
      conf_high_95 = estimate + stats::qt(0.975, df) * se,
      contrast_p_value = p_value,
      N_model = nrow(d),
      N_APOE_e2_e2 = unname(counts["APOE ε2/ε2"]),
      N_APOE_e3_e3 = unname(counts["APOE ε3/ε3"]),
      N_APOE_e4_e4 = unname(counts["APOE ε4/ε4"])
    )
  })
  omnibus_row <- tibble::tibble(
    feature = feature,
    omnibus_F_HC3 = unname(omnibus["F"]),
    omnibus_df1 = unname(omnibus["df1"]),
    omnibus_df2 = unname(omnibus["df2"]),
    omnibus_p_value = unname(omnibus["p"]),
    N_model = nrow(d),
    N_APOE_e2_e2 = unname(counts["APOE ε2/ε2"]),
    N_APOE_e3_e3 = unname(counts["APOE ε3/ε3"]),
    N_APOE_e4_e4 = unname(counts["APOE ε4/ε4"])
  )
  list(
    feature = feature, status = "fitted", data = d, fit = fit,
    omnibus = omnibus_row, contrasts = contrasts
  )
}

fits <- purrr::map(nmr_features, fit_one)
names(fits) <- nmr_features
omnibus <- purrr::map_dfr(fits, "omnibus") |>
  dplyr::mutate(
    omnibus_BH_FDR = stats::p.adjust(omnibus_p_value, method = "BH"),
    omnibus_FDR_significant = omnibus_BH_FDR < 0.05,
    reference_genotype = "APOE ε3/ε3",
    model_formula = "NMR_feature ~ apoe_genotype + ns(Age, 3) + Sex",
    variance_estimator = "HC3",
    outcome_scale = "pipeline log10-transformed, z-standardized, IQR-filtered NMR feature"
  ) |>
  dplyr::arrange(omnibus_p_value)
contrasts <- purrr::map_dfr(fits, "contrasts") |>
  dplyr::mutate(
    contrast_BH_FDR = stats::p.adjust(contrast_p_value, method = "BH"),
    contrast_FDR_significant = contrast_BH_FDR < 0.05,
    model_formula = "NMR_feature ~ apoe_genotype + ns(Age, 3) + Sex",
    variance_estimator = "HC3",
    outcome_scale = "pipeline log10-transformed, z-standardized, IQR-filtered NMR feature"
  ) |>
  dplyr::arrange(contrast_p_value)
significant <- contrasts |>
  dplyr::left_join(
    omnibus |> dplyr::select(
      feature, omnibus_p_value, omnibus_BH_FDR, omnibus_FDR_significant
    ),
    by = "feature"
  ) |>
  dplyr::filter(omnibus_FDR_significant | contrast_FDR_significant) |>
  dplyr::arrange(omnibus_BH_FDR, contrast_BH_FDR)

utils::write.csv(
  omnibus,
  file.path(dirs["model_results"], "apoe_homozygous_complete_omnibus_results.csv"),
  row.names = FALSE
)
utils::write.csv(
  contrasts,
  file.path(dirs["model_results"], "apoe_homozygous_complete_pairwise_contrasts.csv"),
  row.names = FALSE
)
utils::write.csv(
  significant,
  file.path(dirs["tables"], "apoe_homozygous_fdr_significant_associations.csv"),
  row.names = FALSE
)
unfitted <- purrr::map_dfr(fits, function(x) {
  if (x$status == "fitted") return(NULL)
  tibble::tibble(
    feature = x$feature,
    reason = "A genotype group had fewer than two complete observations or outcome variance was zero"
  )
})
utils::write.csv(
  unfitted, file.path(dirs["diagnostics"], "apoe_homozygous_unfitted_features.csv"),
  row.names = FALSE
)

plot_colors <- c(
  "APOE ε2/ε2" = "#009E73",
  "APOE ε3/ε3" = "#3B73B9",
  "APOE ε4/ε4" = "#D55E00"
)
for (contrast_name in names(contrast_definitions)) {
  v <- contrasts |>
    dplyr::filter(contrast == contrast_name) |>
    dplyr::mutate(
      status = ifelse(
        contrast_FDR_significant, "BH-FDR significant", "Not BH-FDR significant"
      ),
      label = ifelse(
        contrast_FDR_significant |
          rank(contrast_p_value, ties.method = "first") <= 10,
        feature, NA_character_
      ),
      neglog10_FDR = -log10(pmax(contrast_BH_FDR, .Machine$double.xmin))
    )
  p <- ggplot2::ggplot(v, ggplot2::aes(estimate, neglog10_FDR, color = status)) +
    ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dotted") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
    ggplot2::geom_point(size = 2.2, alpha = 0.85) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = label), color = "black", seed = 19,
      max.overlaps = Inf, size = 3, na.rm = TRUE
    ) +
    ggplot2::scale_color_manual(values = c(
      "BH-FDR significant" = "#B2182B", "Not BH-FDR significant" = "grey68"
    )) +
    ggplot2::labs(
      title = contrast_name,
      subtitle = paste0(
        sum(v$contrast_FDR_significant),
        " of ", nrow(v), " NMR features passed contrast BH-FDR < 0.05"
      ),
      x = "Adjusted difference in transformed NMR feature",
      y = expression(-log[10]("contrast BH-FDR")),
      color = NULL
    ) +
    theme_publication(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "bottom"
    )
  filename <- paste0(
    "apoe_homozygous_",
    stringr::str_replace_all(contrast_name, c(
      "APOE " = "", "ε" = "epsilon", "/" = "-", " - " = "_vs_", " " = "_"
    )),
    "_coefficient_volcano.png"
  )
  ggplot2::ggsave(
    file.path(dirs["figures"], filename), p,
    width = 9, height = 7, dpi = 300, bg = "white"
  )
}

significant_features <- omnibus |>
  dplyr::filter(omnibus_FDR_significant) |>
  dplyr::pull(feature)
for (feature in significant_features) {
  d <- fits[[feature]]$data
  ymax <- max(d$outcome, na.rm = TRUE)
  yrange <- diff(range(d$outcome, na.rm = TRUE))
  if (!is.finite(yrange) || yrange == 0) yrange <- 1
  counts <- as.data.frame(table(d$apoe_genotype), stringsAsFactors = FALSE)
  names(counts) <- c("apoe_genotype", "N")
  counts$y <- ymax + 0.08 * yrange

  supported <- contrasts |>
    dplyr::filter(feature == !!feature, contrast_FDR_significant) |>
    dplyr::mutate(
      group1 = sub(" - .*", "", contrast),
      group2 = sub(".* - ", "", contrast),
      x1 = match(group1, group_levels),
      x2 = match(group2, group_levels),
      y = ymax + (0.18 + 0.12 * dplyr::row_number()) * yrange,
      label = paste0("BH-FDR=", format.pval(contrast_BH_FDR, digits = 2, eps = 0.001))
    )
  p <- ggplot2::ggplot(
    d, ggplot2::aes(apoe_genotype, outcome, fill = apoe_genotype)
  ) +
    ggplot2::geom_boxplot(
      width = 0.58, outlier.shape = NA, alpha = 0.78, linewidth = 0.55
    ) +
    ggplot2::geom_jitter(
      width = 0.13, alpha = 0.30, size = 1.0, color = "grey25"
    ) +
    ggplot2::geom_text(
      data = counts,
      ggplot2::aes(apoe_genotype, y, label = paste0("n=", N)),
      inherit.aes = FALSE, fontface = "bold", size = 3.5
    ) +
    ggplot2::scale_fill_manual(values = plot_colors) +
    ggplot2::labs(
      title = paste(feature, "by unambiguous homozygous APOE genotype"),
      subtitle = paste0(
        "Robust omnibus BH-FDR = ",
        format.pval(
          omnibus$omnibus_BH_FDR[omnibus$feature == feature],
          digits = 3, eps = 0.001
        )
      ),
      x = NULL,
      y = "Pipeline transformed NMR value",
      fill = "APOE genotype"
    ) +
    theme_publication(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "bottom"
    )
  if (nrow(supported)) {
    p <- p +
      ggplot2::geom_segment(
        data = supported,
        ggplot2::aes(x = x1, xend = x2, y = y, yend = y),
        inherit.aes = FALSE
      ) +
      ggplot2::geom_text(
        data = supported,
        ggplot2::aes(
          x = (x1 + x2) / 2, y = y + 0.025 * yrange, label = label
        ),
        inherit.aes = FALSE, size = 3
      )
  }
  ggplot2::ggsave(
    file.path(
      dirs["significant_feature_boxplots"],
      paste0("apoe_homozygous_", feature, "_boxplot.png")
    ),
    p, width = 8.5, height = 6.5, dpi = 300, bg = "white"
  )
}

overview <- omnibus |>
  dplyr::slice_head(n = min(25, nrow(omnibus))) |>
  dplyr::mutate(
    feature = factor(feature, levels = rev(feature)),
    status = ifelse(
      omnibus_FDR_significant, "BH-FDR significant", "Not BH-FDR significant"
    )
  )
overview_subtitle <- if (any(omnibus$omnibus_FDR_significant)) {
  paste(sum(omnibus$omnibus_FDR_significant), "features passed omnibus BH-FDR < 0.05")
} else {
  "No feature passed omnibus BH-FDR < 0.05; strongest nominal associations shown"
}
po <- ggplot2::ggplot(
  overview, ggplot2::aes(-log10(omnibus_p_value), feature, color = status)
) +
  ggplot2::geom_point(size = 2.7) +
  ggplot2::scale_color_manual(values = c(
    "BH-FDR significant" = "#B2182B", "Not BH-FDR significant" = "grey68"
  )) +
  ggplot2::labs(
    title = "APOE homozygous-genotype omnibus NMR associations",
    subtitle = overview_subtitle,
    x = expression(-log[10]("robust omnibus raw p-value")),
    y = NULL, color = NULL
  ) +
  theme_publication(base_size = 11) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold"),
    legend.position = "bottom"
  )
ggplot2::ggsave(
  file.path(dirs["figures"], "apoe_homozygous_strongest_omnibus_associations.png"),
  po, width = 9, height = 8, dpi = 300, bg = "white"
)

summary_lines <- c(
  "# APOE homozygous-genotype NMR analysis",
  "",
  "Only unambiguous homozygous diplotypes were included:",
  "",
  "- APOE ε2/ε2: rs429358 T/T and rs7412 T/T.",
  "- APOE ε3/ε3: rs429358 T/T and rs7412 C/C.",
  "- APOE ε4/ε4: rs429358 C/C and rs7412 C/C.",
  "",
  "All heterozygous or phase-ambiguous combinations were excluded.",
  "One NMR record per participant barcode was retained: the record nearest the genotype collection date, with exact-date matches preferred.",
  "The reference group was APOE ε3/ε3.",
  "Each transformed NMR feature was modeled as `NMR_feature ~ apoe_genotype + ns(Age, 3) + Sex`.",
  "HC3 robust covariance was used for the two-degree-of-freedom omnibus Wald test and all three pairwise contrasts.",
  "Omnibus p-values were BH-adjusted across NMR features. Pairwise p-values were separately BH-adjusted across the complete feature-by-contrast family.",
  "",
  "## Results",
  "",
  paste0(nrow(omnibus), " NMR features were successfully tested."),
  paste0(
    sum(omnibus$omnibus_FDR_significant),
    " features passed omnibus BH-FDR < 0.05."
  ),
  paste0(
    sum(contrasts$contrast_FDR_significant),
    " feature-by-pairwise-contrast tests passed BH-FDR < 0.05."
  ),
  if (any(omnibus$omnibus_FDR_significant)) {
    paste0(
      "Strongest omnibus signals: ",
      paste(head(omnibus$feature[omnibus$omnibus_FDR_significant], 10), collapse = ", "),
      "."
    )
  } else {
    paste0(
      "Strongest nominal omnibus signals: ",
      paste(head(omnibus$feature, 10), collapse = ", "),
      "."
    )
  },
  "Associations are observational and are not interpreted as causal.",
  "The APOE ε2/ε2 group is small; its estimates and confidence intervals require particular caution."
)
writeLines(summary_lines, file.path(output_root, "METHODS_RESULTS_SUMMARY.md"))
write_analysis_manifest(
  "apoe",
  "Homozygous-only APOE analysis from rs429358 and rs7412; heterozygous combinations excluded",
  notes = "One record per barcode; nearest genotype-date NMR record; HC3 robust inference"
)

cat(
  "Completed:", nrow(omnibus), "omnibus models;",
  sum(omnibus$omnibus_FDR_significant), "omnibus BH-FDR hits;",
  sum(contrasts$contrast_FDR_significant), "pairwise BH-FDR hits\n"
)
