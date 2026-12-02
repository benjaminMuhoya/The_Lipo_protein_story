run_method3_meat_milk_sensitivities <- function(root) {
  source(file.path(root, "R", "figure_theme.R"))
  source(file.path(root, "R", "palettes_and_labels.R"))
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
  })
  if (!exists("run_method3_sparse_plsda", mode = "function")) {
    source(file.path(root, "R", "method3_sparse_plsda.R"))
  }

  run_method3_sparse_plsda(root, "expanded_general_categories")
  run_method3_sparse_plsda(root, "broad_categories_only")

  root_out <- file.path(
    root, "results", "diet_pca", "method3_sparse_plsda_sensitivity"
  )
  expanded_dir <- file.path(
    root_out, "expanded_general_and_specific_categories"
  )
  broad_dir <- file.path(root_out, "broad_meat_and_milk_categories_only")
  expanded_prefix <- "method3_expanded_general_and_specific_"
  broad_prefix <- "method3_broad_meat_and_milk_only_"
  output_prefix <- file.path(root_out, "method3_meat_milk_sensitivity_")

  read_variant <- function(directory, prefix, label) {
    stability <- read.csv(
      file.path(directory, paste0(prefix, "food_selection_frequencies.csv")),
      check.names = FALSE
    ) |>
      mutate(Variant = label)
    performance <- read.csv(
      file.path(
        directory,
        paste0(prefix, "cross_validated_performance_metrics.csv")
      ),
      check.names = FALSE
    ) |>
      mutate(Variant = label)
    panel <- read.csv(
      file.path(directory, paste0(prefix, "candidate_panel_definition.csv")),
      check.names = FALSE
    ) |>
      mutate(Variant_label = label)
    list(stability = stability, performance = performance, panel = panel)
  }

  expanded <- read_variant(
    expanded_dir, expanded_prefix,
    "General plus specific Meat/Milk variables"
  )
  broad <- read_variant(
    broad_dir, broad_prefix,
    "Broad Meat/Milk categories only"
  )
  stability <- bind_rows(expanded$stability, broad$stability)
  performance <- bind_rows(expanded$performance, broad$performance)
  panels <- bind_rows(expanded$panel, broad$panel)

  focus <- stability |>
    filter(Food %in% c(
      "General Meat", "General Milk", "Fresh milk", "Fermented milk",
      "Goat", "Sheep", "Cow", "Camel", "Blood", "Chicken", "Fish"
    )) |>
    arrange(Variant, desc(Selection_frequency), desc(Mean_absolute_loading))
  write.csv(
    focus, paste0(output_prefix, "meat_milk_selection_comparison.csv"),
    row.names = FALSE
  )
  write.csv(
    performance, paste0(output_prefix, "performance_comparison.csv"),
    row.names = FALSE
  )
  write.csv(
    panels, paste0(output_prefix, "candidate_panel_comparison.csv"),
    row.names = FALSE
  )

  broad_answer <- broad$stability |>
    filter(Food %in% c("General Meat", "General Milk")) |>
    arrange(Food)
  write.csv(
    broad_answer,
    paste0(output_prefix, "broad_category_answer.csv"),
    row.names = FALSE
  )

  plot_data <- focus |>
    mutate(
      Food = factor(Food, levels = rev(unique(Food))),
      Stable = Selection_frequency >= 0.70
    )
  p <- ggplot(
    plot_data,
    aes(Selection_frequency, Food, color = Loading_direction, shape = Stable)
  ) +
    geom_vline(xintercept = 0.70, linetype = "dashed", color = "#B2182B") +
    geom_point(size = 3) +
    facet_wrap(~Variant, ncol = 1, scales = "free_y") +
    scale_x_continuous(
      limits = c(0, 1), labels = scales::percent_format(accuracy = 1)
    ) +
    scale_color_manual(
      values = LIFESTYLE_COLORS
    ) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1)) +
    labs(
      title = "Meat and milk representation in Method 3 sensitivity analyses",
      subtitle = "Dashed line is the prespecified 70% stability threshold",
      x = "Selection frequency across outer resampling runs",
      y = NULL, color = "Loading direction", shape = "Stable at 70%"
    ) +
    theme_publication() +
    theme(
      legend.position = "top"
    )
  save_publication_plot(
    p, paste0(output_prefix, "meat_milk_selection_comparison"),
    size = "faceted_multipanel", width = 9, height = 8, dpi = 400
  )

  get_metric <- function(dat, estimate_pattern, metric) {
    value <- dat |>
      filter(grepl(estimate_pattern, Estimate_type), Metric == metric) |>
      pull(Value)
    if (length(value)) value[[1]] else NA_real_
  }
  expanded_ba <- get_metric(
    expanded$performance, "pooled held-out", "Balanced_accuracy"
  )
  broad_ba <- get_metric(
    broad$performance, "pooled held-out", "Balanced_accuracy"
  )
  answer_lines <- broad_answer |>
    transmute(
      Text = sprintf(
        "%s: selection frequency %.0f%%, mean signed loading %.3f (%s), stable at 70%%: %s.",
        Food, 100 * Selection_frequency, Mean_signed_loading,
        Loading_direction, ifelse(Stable_70_percent, "Yes", "No")
      )
    ) |>
    pull(Text)
  summary <- c(
    "# Method 3 Meat/Milk sensitivity analyses",
    "",
    "Two non-overwriting sensitivity variants repeated the original nested cross-validated sparse PLS-DA procedure.",
    "",
    "1. Expanded panel retained general Meat and Milk alongside all original species-specific meats and Fresh/Fermented milk.",
    "2. Broad-category panel used general Meat instead of species-specific meats and general Milk instead of Fresh/Fermented milk.",
    "",
    sprintf(
      "Expanded-panel held-out balanced accuracy: %.3f. Broad-category held-out balanced accuracy: %.3f.",
      expanded_ba, broad_ba
    ),
    "",
    "## Direct answer for the broad-category panel",
    "",
    answer_lines,
    "",
    "Selection stability describes repeated contribution to discrimination after considering the other foods. It is not an individual-food significance test and does not imply causation."
  )
  writeLines(
    summary, paste0(output_prefix, "methods_results_summary.md")
  )
  message(paste(summary, collapse = "\n"))
}
