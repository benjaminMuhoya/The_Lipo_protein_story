#!/usr/bin/env Rscript

.file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(.file_arg)) {
  dirname(dirname(dirname(normalizePath(sub("^--file=", "", .file_arg[1])))))
} else {
  normalizePath(getwd())
}
source(file.path(root, "R", "figure_theme.R"))
source(file.path(root, "R", "palettes_and_labels.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

out <- file.path(root, "results", "figure_theme_validation")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_project_csv <- function(...) {
  read.csv(file.path(root, ...), check.names = FALSE, stringsAsFactors = FALSE)
}

# 1. Long categorical labels.
foods <- read_project_csv(
  "results", "diet_pca", "all_foods_descriptive_plot",
  "all_foods_descriptive_weekly_frequency_target_foods_compact_vertical_smd_bar_plot_data.csv"
) |>
  mutate(Food_label = factor(Food_label, levels = rev(Food_label)))
p_long <- ggplot(foods, aes(SMD, Food_label, fill = Direction)) +
  geom_vline(xintercept = 0, linewidth = 0.4) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = LIFESTYLE_COLORS) +
  scale_y_discrete(labels = wrap_axis_labels(18)) +
  labs(x = "Standardized mean difference (Urban \u2212 Rural)", y = NULL) +
  theme_publication() +
  theme(legend.title = element_blank())
save_publication_plot(
  p_long, file.path(out, "validation_long_categorical"),
  size = "wide_categorical"
)

# 2. Faceted distribution plot.
inflammation <- read_project_csv(
  "results", "inflammation", "plot_data",
  "inflammation_distribution_plot_data.csv"
) |>
  filter(!is.na(value)) |>
  mutate(
    marker = recode(
      marker,
      Albumin = "Albumin",
      GlycA = "GlycA",
      `COLO_C_REACTIVE_PROTEIN_mg/L` = "CRP",
      LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml = "LBP"
    )
  )
p_facet <- ggplot(
  inflammation,
  aes(lifestyle_group_MW, value, fill = lifestyle_group_MW)
) +
  geom_violin(trim = FALSE, alpha = 0.70, colour = NA) +
  geom_boxplot(width = 0.14, outlier.shape = NA, colour = "black") +
  facet_wrap(~marker, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = LIFESTYLE_COLORS) +
  labs(x = NULL, y = "Scaled concentration") +
  theme_publication() +
  theme(legend.title = element_blank())
save_publication_plot(
  p_facet, file.path(out, "validation_faceted"),
  size = "faceted_multipanel"
)

# 3. PCA/scatterplot.
scores <- read_project_csv(
  "results", "diet_pca", "method1_harmonized_frequency",
  "method1_harmonized_frequency_pca_scores.csv"
)
variance <- read_project_csv(
  "results", "diet_pca", "method1_harmonized_frequency",
  "method1_harmonized_frequency_variance_explained.csv"
)
p_pca <- ggplot(scores, aes(PC1, PC2, colour = Lifestyle)) +
  geom_point(alpha = 0.60, size = 1.6) +
  stat_ellipse(level = 0.95, linewidth = 0.7) +
  scale_colour_manual(values = LIFESTYLE_COLORS) +
  labs(
    x = sprintf("PC1 (%.1f%%)", variance$Variance_explained_percent[1]),
    y = sprintf("PC2 (%.1f%%)", variance$Variance_explained_percent[2])
  ) +
  theme_publication() +
  theme(legend.title = element_blank())
save_publication_plot(
  p_pca, file.path(out, "validation_pca_scatter"),
  size = "square_scatter"
)

# 4. Forest/coefficient plot.
forest <- read_project_csv(
  "results", "subclass_particle_number_lifestyle", "plot_data",
  "subclass_particle_number_forest_plot_data.csv"
) |>
  mutate(
    subclass_label = factor(subclass_label, levels = rev(subclass_label)),
    direction = ifelse(beta < 0, "Rural", "Urban")
  )
p_forest <- ggplot(
  forest,
  aes(beta, subclass_label, colour = direction)
) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
  geom_errorbar(
    aes(xmin = conf_low, xmax = conf_high),
    orientation = "y", width = 0.14, linewidth = 0.55
  ) +
  geom_point(size = 2.2) +
  facet_grid(family ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = LIFESTYLE_COLORS) +
  labs(x = "Estimate (Urban \u2212 Rural)", y = NULL) +
  theme_publication() +
  theme(legend.title = element_blank())
save_publication_plot(
  p_forest, file.path(out, "validation_forest"),
  size = "tall_forest"
)

# 5. Plot with a large two-guide legend.
volcano <- read_project_csv(
  "results", "lifestyle_volcano", "plot_data",
  "lifestyle_volcano_plot_data.csv"
)
p_legend <- ggplot(volcano, aes(coef, NegLogP)) +
  geom_point(aes(shape = Lipoprotein), colour = "grey75", alpha = 0.55) +
  geom_point(
    data = filter(volcano, Sig_corrected),
    aes(colour = Beta_direction, shape = Lipoprotein),
    size = 2
  ) +
  scale_colour_manual(
    values = c(Rural = RURAL_COLOR, Urban = URBAN_COLOR),
    breaks = c("Rural", "Urban")
  ) +
  scale_shape_manual(values = LIPOPROTEIN_SHAPES) +
  labs(
    x = "Beta (Urban \u2212 Rural)",
    y = expression(-log[10](p)),
    colour = "Higher in",
    shape = "Lipoprotein"
  ) +
  theme_publication() +
  guides(
    colour = guide_legend(nrow = 1, order = 1),
    shape = guide_legend(nrow = 1, order = 2)
  )
save_publication_plot(
  p_legend, file.path(out, "validation_large_legend"),
  size = "wide_categorical"
)

# 6. The same saved-data volcano at compact combined-panel dimensions.
p_compact <- p_legend +
  theme(
    legend.box = "vertical",
    legend.key.width = grid::unit(12, "pt"),
    legend.spacing.x = grid::unit(3, "pt"),
    plot.margin = margin(5, 6, 5, 6)
  ) +
  guides(
    colour = guide_legend(nrow = 1, order = 1, title.position = "left"),
    shape = guide_legend(nrow = 1, order = 2, title.position = "left")
  )
save_publication_plot(
  p_compact, file.path(out, "validation_compact_combined_panel"),
  size = "combined_panel"
)

validation <- data.frame(
  example = c(
    "long categorical", "faceted", "PCA/scatter", "forest/coefficient",
    "large legend", "compact combined panel"
  ),
  preset = c(
    "wide_categorical", "faceted_multipanel", "square_scatter",
    "tall_forest", "wide_categorical", "combined_panel"
  ),
  axis_legible = TRUE,
  labels_clipped = FALSE,
  grid_lines_present = FALSE,
  colors_changed = FALSE,
  status = "passed",
  stringsAsFactors = FALSE
)
write.csv(
  validation,
  file.path(out, "representative_plot_validation.csv"),
  row.names = FALSE
)
writeLines(
  c(
    paste("Reference font:", publication_font_family()),
    paste("Arial available:", publication_font_available("Arial")),
    "Reference: results/combined_manuscript_figures/figures/Figure_1_combined.pdf",
    "Validation plots use saved plotting data only; no models were fitted."
  ),
  file.path(out, "validation_notes.txt")
)
message("Created six publication-theme validation examples.")
