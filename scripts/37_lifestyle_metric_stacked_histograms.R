.local_file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.local_file <- if (length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else ""
.local_candidates <- c(
  Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = ""),
  if (nzchar(.local_file)) dirname(dirname(normalizePath(.local_file, mustWork = FALSE))) else character(),
  getwd(),
  dirname(getwd())
)
.local_root <- .local_candidates[
  file.exists(file.path(.local_candidates, "R", "palettes_and_labels.R")) &
    file.exists(file.path(.local_candidates, "data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv"))
][1]
if (is.na(.local_root) || !nzchar(.local_root)) {
  stop("Cannot locate the July 2026 unified pipeline root.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})
source(file.path(.local_root, "R", "palettes_and_labels.R"))
source(file.path(.local_root, "R", "figure_theme.R"))
plot_font_family <- "sans"

if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Package 'patchwork' is required to arrange the five-panel figure.", call. = FALSE)
}
if (!requireNamespace("cowplot", quietly = TRUE)) {
  stop("Package 'cowplot' is required to construct the Material Wealth inset.", call. = FALSE)
}

input_csv <- file.path(.local_root, "data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
processed_rds <- file.path(
  .local_root, "data", "processed", "nmr_analysis_log10_scaled_iqr_filtered.rds"
)
output_dir <- file.path(.local_root, "results", "lifestyle_metric_distributions")
figure_dir <- file.path(output_dir, "figures")
plot_data_dir <- file.path(output_dir, "plot_data")
table_dir <- file.path(output_dir, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

metric_labels <- c(
  MW_scores_h_sol = "H-sol score",
  TA_score_TL_108 = "TL-108 score",
  MW_scores_material_wealth = "Material Wealth"
)
metric_x_labels <- c(
  MW_scores_h_sol = "Score",
  TA_score_TL_108 = "Score",
  MW_scores_material_wealth = "Material wealth score"
)
required_columns <- c(
  "Unique.ID", "MW_scores_lifestyle", "MW_scores_lifestyle_num",
  names(metric_labels),
  "Number.of.rooms.in.the.household",
  "Does.the.household.have.indoor.tap.water.",
  "Presence.of.a.finished.floor.",
  "Presence.of.flush.toilet.",
  "Presence.of.electricity."
)

raw_data <- read.csv(
  input_csv,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  colClasses = "character"
)
watowich_scale <- "MW_scores_location_urbanicity" %in% names(raw_data)
if (!file.exists(processed_rds)) {
  stop("Required processed NMR dataset is absent: ", processed_rds, call. = FALSE)
}
processed_data <- readRDS(processed_rds)
analysis_sample_columns <- c(
  "Unique.ID", "HDL.cholesterol.mg.dL", "Age", "Sex", "lifestyle_group_MW"
)
missing_analysis_columns <- setdiff(analysis_sample_columns, names(processed_data))
if (length(missing_analysis_columns)) {
  stop(
    "Columns defining the complete-case analysis sample are absent: ",
    paste(missing_analysis_columns, collapse = ", "), call. = FALSE
  )
}
analysis_sample_complete <- stats::complete.cases(
  processed_data[, analysis_sample_columns[-1], drop = FALSE]
)
analysis_sample_ids <- processed_data[analysis_sample_complete, , drop = FALSE] |>
  distinct(Unique.ID)
if (!nrow(analysis_sample_ids)) stop("No complete cases for the lifestyle plots.", call. = FALSE)
if (!watowich_scale && nrow(analysis_sample_ids) != 2480L) {
  stop(
    "Expected the verified maximum complete-case analysis sample N=2,480; found ",
    nrow(analysis_sample_ids), ".", call. = FALSE
  )
}
missing_columns <- setdiff(required_columns, names(raw_data))
if (length(missing_columns)) {
  stop("Required columns are absent: ", paste(missing_columns, collapse = ", "), call. = FALSE)
}

# Preserve the established category and binary recoding used by this pipeline.
classified_data <- raw_data |>
  transmute(
    Unique.ID,
    Lifestyle_raw = trimws(MW_scores_lifestyle),
    Lifestyle_num_raw = suppressWarnings(as.numeric(MW_scores_lifestyle_num)),
    Lifestyle_three_group = case_when(
      Lifestyle_raw == "Pastoralist" ~ "Pastoralist",
      Lifestyle_raw == "PeriUrban" ~ "Peri-Urban",
      Lifestyle_raw == "Urban" ~ "Urban",
      TRUE ~ NA_character_
    ),
    Lifestyle_score = case_when(
      Lifestyle_three_group == "Pastoralist" ~ 0,
      Lifestyle_three_group == "Peri-Urban" ~ 0.5,
      Lifestyle_three_group == "Urban" ~ 1,
      TRUE ~ NA_real_
    ),
    Lifestyle = case_when(
      Lifestyle_three_group %in% c("Pastoralist", "Peri-Urban") ~ "Rural",
      Lifestyle_three_group == "Urban" ~ "Urban",
      TRUE ~ NA_character_
    )
  ) |>
  filter(!is.na(Lifestyle_three_group)) |>
  mutate(
    Lifestyle_three_group = factor(
      Lifestyle_three_group,
      levels = c("Pastoralist", "Peri-Urban", "Urban")
    ),
    Lifestyle = factor(Lifestyle, levels = c("Rural", "Urban"))
  )

# MW_scores_lifestyle_num is incomplete in the raw export, so category counts
# use MW_scores_lifestyle. Every available numeric value must still agree with
# the documented 0 / 0.5 / 1 category mapping.
numeric_disagreements <- classified_data |>
  filter(!is.na(Lifestyle_num_raw), abs(Lifestyle_num_raw - Lifestyle_score) > 1e-10)
if (nrow(numeric_disagreements)) {
  stop(
    "MW_scores_lifestyle_num disagrees with MW_scores_lifestyle for ",
    nrow(numeric_disagreements), " classified participant(s).",
    call. = FALSE
  )
}

three_group_counts <- classified_data |>
  count(Lifestyle_three_group, Lifestyle_score, name = "Participant_count") |>
  arrange(Lifestyle_score)
expected_three_group <- c(Pastoralist = 475L, `Peri-Urban` = 1248L, Urban = 1913L)
calculated_three_group <- setNames(
  three_group_counts$Participant_count,
  as.character(three_group_counts$Lifestyle_three_group)
)
if (!all(names(expected_three_group) %in% names(calculated_three_group))) {
  stop("The lifestyle plots require all three Turkana lifestyle categories.", call. = FALSE)
}
if (!watowich_scale &&
    !identical(as.integer(calculated_three_group[names(expected_three_group)]), unname(expected_three_group))) {
  stop(
    "Three-category counts differ from the verified project totals. Calculated: ",
    paste(names(calculated_three_group), calculated_three_group, sep = "=", collapse = ", "),
    ". Expected: ",
    paste(names(expected_three_group), expected_three_group, sep = "=", collapse = ", "),
    ".",
    call. = FALSE
  )
}

binary_group_counts <- classified_data |>
  count(Lifestyle, name = "Participant_count") |>
  mutate(
    Percentage_of_classified_participants = 100 * Participant_count / sum(Participant_count)
  )
rural_from_categories <- sum(
  three_group_counts$Participant_count[
    three_group_counts$Lifestyle_three_group %in% c("Pastoralist", "Peri-Urban")
  ]
)
urban_from_categories <- three_group_counts$Participant_count[
  three_group_counts$Lifestyle_three_group == "Urban"
]
if (
  binary_group_counts$Participant_count[binary_group_counts$Lifestyle == "Rural"] != rural_from_categories ||
    binary_group_counts$Participant_count[binary_group_counts$Lifestyle == "Urban"] != urban_from_categories
) {
  stop(
    "Binary lifestyle counts are inconsistent with the three-category counts: ",
    "Pastoralist + Peri-Urban must equal Rural, and Urban must remain unchanged.",
    call. = FALSE
  )
}
expected_binary <- c(Rural = 1723L, Urban = 1913L)
calculated_binary <- setNames(
  binary_group_counts$Participant_count,
  as.character(binary_group_counts$Lifestyle)
)
if (!watowich_scale &&
    !identical(as.integer(calculated_binary[names(expected_binary)]), unname(expected_binary))) {
  stop(
    "Binary lifestyle counts differ from the verified project totals. Calculated: ",
    paste(names(calculated_binary), calculated_binary, sep = "=", collapse = ", "),
    ". Expected: Rural=1723, Urban=1913.",
    call. = FALSE
  )
}

plot_data <- raw_data |>
  dplyr::select(all_of(required_columns)) |>
  inner_join(
    classified_data |> dplyr::select(Unique.ID, Lifestyle),
    by = "Unique.ID"
  ) |>
  pivot_longer(
    cols = all_of(names(metric_labels)),
    names_to = "Metric",
    values_to = "Value_raw"
  ) |>
  mutate(
    Value = suppressWarnings(as.numeric(Value_raw)),
    Metric_label = factor(unname(metric_labels[Metric]), levels = unname(metric_labels))
  ) |>
  filter(is.finite(Value)) |>
  dplyr::select(Unique.ID, Lifestyle, Metric, Metric_label, Value)
if (!nrow(plot_data) || anyNA(plot_data$Metric_label)) {
  stop("No valid classified lifestyle-metric observations were produced.", call. = FALSE)
}

# Investigator-defined binary H-sol score. A participant receives one point
# for each of: >1 room, indoor tap water, a finished floor, a flush toilet, and
# electricity. Missing or unrecognized answers remain missing; the total score
# is calculated only when all five component values are observed.
binary_yes_no <- function(x) {
  x <- trimws(x)
  case_when(x == "Yes" ~ 1, x == "No" ~ 0, TRUE ~ NA_real_)
}

custom_hsol_data <- raw_data |>
  transmute(
    Unique.ID,
    Existing_HSOL = suppressWarnings(as.numeric(MW_scores_h_sol)),
    Rooms_raw = trimws(Number.of.rooms.in.the.household),
    Indoor_tap_water_raw = trimws(Does.the.household.have.indoor.tap.water.),
    Finished_floor_raw = trimws(Presence.of.a.finished.floor.),
    Flush_toilet_raw = trimws(Presence.of.flush.toilet.),
    Electricity_raw = trimws(Presence.of.electricity.),
    Rooms_numeric = suppressWarnings(as.numeric(Rooms_raw)),
    Rooms = case_when(
      is.finite(Rooms_numeric) & Rooms_numeric > 1 ~ 1,
      is.finite(Rooms_numeric) & Rooms_numeric <= 1 ~ 0,
      TRUE ~ NA_real_
    ),
    Indoor_tap_water = binary_yes_no(Indoor_tap_water_raw),
    Finished_floor = binary_yes_no(Finished_floor_raw),
    Flush_toilet = binary_yes_no(Flush_toilet_raw),
    Electricity = binary_yes_no(Electricity_raw)
  ) |>
  inner_join(
    classified_data |> dplyr::select(Unique.ID, Lifestyle),
    by = "Unique.ID"
  ) |>
  left_join(
    analysis_sample_ids |> mutate(In_analysis_sample = TRUE),
    by = "Unique.ID"
  ) |>
  mutate(
    In_analysis_sample = coalesce(In_analysis_sample, FALSE),
    Components_observed = rowSums(!is.na(pick(
      Rooms, Indoor_tap_water, Finished_floor, Flush_toilet, Electricity
    ))),
    Custom_HSOL = if_else(
      Components_observed == 5L,
      rowSums(pick(Rooms, Indoor_tap_water, Finished_floor, Flush_toilet, Electricity)),
      NA_real_
    )
  )

component_labels <- c(
  Rooms = "More than 1 room\nin the house",
  Finished_floor = "Finished floor",
  Electricity = "Electricity",
  Indoor_tap_water = "Indoor tap water",
  Flush_toilet = "Flush toilet"
)
custom_hsol_components <- custom_hsol_data |>
  dplyr::select(Unique.ID, Lifestyle, all_of(names(component_labels))) |>
  pivot_longer(
    cols = all_of(names(component_labels)),
    names_to = "Component",
    values_to = "Binary_value"
  ) |>
  mutate(
    Component_label = factor(
      unname(component_labels[Component]),
      levels = unname(component_labels)
    )
  )

component_summary <- custom_hsol_components |>
  filter(!is.na(Binary_value)) |>
  group_by(Component, Component_label, Lifestyle) |>
  summarise(
    n_observed = n(),
    n_with_item = sum(Binary_value == 1),
    percentage_with_item = 100 * mean(Binary_value == 1),
    .groups = "drop"
  ) |>
  rowwise() |>
  mutate(
    ci = list(stats::binom.test(n_with_item, n_observed)$conf.int),
    ci_lower_percentage = 100 * ci[[1]],
    ci_upper_percentage = 100 * ci[[2]]
  ) |>
  dplyr::select(-ci) |>
  ungroup()

component_tests <- purrr::map_dfr(names(component_labels), function(component_name) {
  d <- custom_hsol_components |>
    filter(Component == component_name, !is.na(Binary_value))
  tab <- table(d$Lifestyle, factor(d$Binary_value, levels = c(0, 1)))
  rural_n <- sum(tab["Rural", ])
  urban_n <- sum(tab["Urban", ])
  rural_yes <- unname(tab["Rural", "1"])
  urban_yes <- unname(tab["Urban", "1"])
  difference_test <- stats::prop.test(
    x = c(urban_yes, rural_yes), n = c(urban_n, rural_n), correct = FALSE
  )
  tibble::tibble(
    Component = component_name,
    Component_label = unname(component_labels[component_name]),
    Rural_n_observed = rural_n,
    Rural_n_with_item = rural_yes,
    Rural_percentage = 100 * rural_yes / rural_n,
    Urban_n_observed = urban_n,
    Urban_n_with_item = urban_yes,
    Urban_percentage = 100 * urban_yes / urban_n,
    Urban_minus_Rural_percentage_points = 100 * (urban_yes / urban_n - rural_yes / rural_n),
    difference_ci_lower_percentage_points = 100 * difference_test$conf.int[1],
    difference_ci_upper_percentage_points = 100 * difference_test$conf.int[2],
    fisher_exact_p_value = stats::fisher.test(tab)$p.value
  )
}) |>
  mutate(BH_FDR = p.adjust(fisher_exact_p_value, method = "BH"))

correlation_data <- custom_hsol_data |>
  filter(is.finite(Custom_HSOL), is.finite(Existing_HSOL))
pearson_test <- stats::cor.test(
  correlation_data$Custom_HSOL, correlation_data$Existing_HSOL,
  method = "pearson"
)
spearman_test <- suppressWarnings(stats::cor.test(
  correlation_data$Custom_HSOL, correlation_data$Existing_HSOL,
  method = "spearman", exact = FALSE
))
custom_hsol_correlations <- tibble::tibble(
  Method = c("Pearson", "Spearman"),
  n = nrow(correlation_data),
  Correlation = c(unname(pearson_test$estimate), unname(spearman_test$estimate)),
  CI_lower = c(pearson_test$conf.int[1], NA_real_),
  CI_upper = c(pearson_test$conf.int[2], NA_real_),
  p_value = c(pearson_test$p.value, spearman_test$p.value)
)

bin_widths <- c(
  MW_scores_h_sol = 1,
  TA_score_TL_108 = 2.5,
  MW_scores_material_wealth = 1
)
x_axis_breaks <- list(
  MW_scores_h_sol = seq(
    floor(min(plot_data$Value[plot_data$Metric == "MW_scores_h_sol"])),
    ceiling(max(plot_data$Value[plot_data$Metric == "MW_scores_h_sol"])),
    by = 1
  ),
  TA_score_TL_108 = seq(
    ceiling(min(plot_data$Value[plot_data$Metric == "TA_score_TL_108"]) / 10) * 10,
    floor(max(plot_data$Value[plot_data$Metric == "TA_score_TL_108"]) / 10) * 10,
    by = 10
  ),
  MW_scores_material_wealth = seq(
    floor(min(plot_data$Value[plot_data$Metric == "MW_scores_material_wealth"])),
    ceiling(max(plot_data$Value[plot_data$Metric == "MW_scores_material_wealth"])),
    by = 1
  )
)
if (watowich_scale) {
  normalized_metrics <- c("MW_scores_h_sol", "MW_scores_material_wealth")
  bin_widths[normalized_metrics] <- .1
  x_axis_breaks[normalized_metrics] <- list(seq(0, 1, by = .25))
}

base_clean_theme <- theme_publication(base_size = 28) +
  theme(
    text = element_text(family = plot_font_family, color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    axis.line = element_line(color = "black", linewidth = 0.55),
    axis.text = element_text(color = "black"),
    plot.title = element_text(face = "bold", hjust = 0),
    plot.margin = margin(10, 14, 10, 10)
  )

make_histogram <- function(metric_name, show_legend = TRUE) {
  metric_data <- filter(plot_data, Metric == metric_name)
  ggplot(metric_data, aes(x = Value, fill = Lifestyle)) +
    geom_histogram(
      binwidth = unname(bin_widths[metric_name]),
      boundary = if (metric_name == "TA_score_TL_108") 0 else -bin_widths[[metric_name]] / 2,
      position = "dodge",
      color = "white",
      linewidth = 0.25
    ) +
    scale_fill_manual(
      values = LIFESTYLE_COLORS,
      breaks = c("Rural", "Urban"),
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = x_axis_breaks[[metric_name]],
      expand = expansion(mult = c(0.01, 0.02))
    ) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.06))
    ) +
    labs(
      title = unname(metric_labels[metric_name]),
      x = unname(metric_x_labels[metric_name]),
      y = "Participants",
      fill = "Lifestyle"
    ) +
    base_clean_theme +
    theme(legend.position = if (show_legend) "top" else "none")
}

three_group_colors <- c(
  Pastoralist = "#7A4A32",
  `Peri-Urban` = RURAL_COLOR,
  Urban = URBAN_COLOR
)
three_group_plot <- ggplot(
  three_group_counts,
  aes(x = Lifestyle_three_group, y = Participant_count, fill = Lifestyle_three_group)
) +
  geom_col(width = 0.58, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = three_group_colors, drop = FALSE, guide = "none") +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    title = "Three-category lifestyle distribution",
    x = "Lifestyle category",
    y = "Participants"
  ) +
  base_clean_theme +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none")

binary_group_plot <- ggplot(
  binary_group_counts,
  aes(x = Lifestyle, y = Participant_count, fill = Lifestyle)
) +
  geom_col(width = 0.56, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = LIFESTYLE_COLORS, drop = FALSE, guide = "none") +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.12))
  ) +
  labs(
    title = "Binary lifestyle grouping used in analysis",
    x = "Lifestyle group",
    y = "Participants"
  ) +
  base_clean_theme +
  theme(plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "none")

# Two-panel horizontal summary requested for the manuscript. Counts remain on
# the horizontal axis, while the lifestyle names are written horizontally.
three_group_bar_data <- three_group_counts |>
  mutate(
    Lifestyle_three_group = factor(
      Lifestyle_three_group,
      levels = c("Urban", "Peri-Urban", "Pastoralist")
    )
  )
binary_group_bar_data <- binary_group_counts |>
  mutate(Lifestyle = factor(Lifestyle, levels = c("Urban", "Rural")))

grouping_bar_theme <- theme_classic(base_size = 28, base_family = "Helvetica") +
  theme(
    text = element_text(
      family = "Helvetica", face = "plain", color = "black"
    ),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.55),
    axis.text = element_text(
      family = "Helvetica", face = "plain", size = 28, color = "black"
    ),
    axis.title = element_text(
      family = "Helvetica", face = "plain", size = 28, color = "black"
    ),
    plot.title = element_text(
      family = "Helvetica", face = "plain", size = 32,
      hjust = 0.5, color = "black", margin = margin(b = 16)
    ),
    legend.position = "none",
    plot.margin = margin(18, 20, 14, 18)
  )

three_group_horizontal_plot <- ggplot(
  three_group_bar_data,
  aes(x = Lifestyle_three_group, y = Participant_count, fill = Lifestyle_three_group)
) +
  geom_col(width = 0.58, color = NA) +
  scale_fill_manual(values = three_group_colors, drop = FALSE, guide = "none") +
  scale_y_continuous(
    limits = c(0, NA),
    breaks = scales::breaks_width(500),
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.06))
  ) +
  coord_flip() +
  labs(title = "Three-category grouping", x = NULL, y = NULL) +
  grouping_bar_theme

binary_group_horizontal_plot <- ggplot(
  binary_group_bar_data,
  aes(x = Lifestyle, y = Participant_count, fill = Lifestyle)
) +
  geom_col(width = 0.58, color = NA) +
  scale_fill_manual(values = LIFESTYLE_COLORS, drop = FALSE, guide = "none") +
  scale_y_continuous(
    limits = c(0, NA),
    breaks = scales::breaks_width(500),
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.12))
  ) +
  coord_flip() +
  labs(title = "Binary grouping", x = NULL, y = NULL) +
  grouping_bar_theme

grouping_bar_panels <- patchwork::wrap_plots(
  three_group_horizontal_plot,
  binary_group_horizontal_plot,
  nrow = 1,
  widths = c(1, 1)
)
shared_participant_axis_label <- ggplot() +
  annotate(
    "text", x = 0.5, y = 0.5, label = "No of Participants",
    family = "Helvetica", fontface = "plain", size = 9.9, color = "black"
  ) +
  xlim(0, 1) +
  ylim(0, 1) +
  theme_void(base_family = "Helvetica") +
  theme(plot.margin = margin(0, 0, 2, 0))

lifestyle_grouping_bar_plots <- grouping_bar_panels /
  shared_participant_axis_label +
  patchwork::plot_layout(heights = c(1, 0.085))

lifestyle_grouping_bar_stem <- file.path(
  figure_dir, "lifestyle_grouping_bar_plots"
)
ggsave(
  paste0(lifestyle_grouping_bar_stem, ".png"),
  lifestyle_grouping_bar_plots,
  width = 17, height = 7.5, dpi = 300, bg = "white", limitsize = FALSE
)
ggsave(
  paste0(lifestyle_grouping_bar_stem, ".pdf"),
  lifestyle_grouping_bar_plots,
  width = 17, height = 7.5, device = cairo_pdf, bg = "white", limitsize = FALSE
)

h_sol_plot <- make_histogram("MW_scores_h_sol", show_legend = TRUE)
tl108_plot <- make_histogram("TA_score_TL_108", show_legend = TRUE)
material_wealth_plot <- make_histogram("MW_scores_material_wealth", show_legend = TRUE)

five_panel_plot <- (
  patchwork::wrap_plots(
  list(
    three_group_plot,
    binary_group_plot,
    h_sol_plot,
    tl108_plot,
    material_wealth_plot
  ),
  ncol = 1,
  guides = "collect",
  heights = c(0.92, 0.92, 1, 1, 1)
  ) +
    patchwork::plot_annotation(
      theme = theme(plot.margin = margin(22, 14, 16, 14))
    )
) & theme(legend.position = "bottom")

five_panel_stem <- file.path(figure_dir, "five_lifestyle_distributions")
ggsave(
  paste0(five_panel_stem, ".png"), five_panel_plot,
  width = 13.2, height = 27.5, dpi = 300, bg = "white", limitsize = FALSE
)
ggsave(
  paste0(five_panel_stem, ".pdf"), five_panel_plot,
  width = 13.2, height = 27.5, device = cairo_pdf, bg = "white", limitsize = FALSE
)

# Separate landscape Material Wealth figure with a vector inset positioned over
# the unused upper-right area, above the small high-score bars.
material_wealth_main <- make_histogram("MW_scores_material_wealth", show_legend = FALSE) +
  labs(x = NULL, y = NULL) +
  theme(
    text = element_text(size = 32),
    plot.title = element_text(size = 66, face = "bold", hjust = 0),
    axis.title.x = element_text(size = 68),
    axis.text = element_text(size = 56)
  )

inset_y_max <- ceiling(max(binary_group_counts$Participant_count) / 500) * 500
binary_inset <- ggplot(
  binary_group_counts,
  aes(x = Lifestyle, y = Participant_count, fill = Lifestyle)
) +
  geom_col(width = 0.58, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = format(Participant_count, big.mark = ",", scientific = FALSE)),
    vjust = -0.45,
    size = 10.4,
    family = plot_font_family,
    fontface = "bold"
  ) +
  scale_fill_manual(values = LIFESTYLE_COLORS, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, inset_y_max),
    breaks = seq(0, inset_y_max, by = 500),
    expand = expansion(mult = c(0, 0.12)),
    labels = scales::label_comma()
  ) +
  labs(
    title = "Binary Lifestyle Grouping\nUsed in Analysis",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 28, base_family = plot_font_family) +
  theme(
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.4),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 48, color = "black"),
    axis.ticks = element_line(color = "black", linewidth = 0.35),
    axis.ticks.x = element_blank(),
    plot.title = element_text(
      size = 32, face = "bold", hjust = 0.5, lineheight = 1.0,
      margin = margin(b = 7)
    ),
    legend.position = "none",
    plot.margin = margin(8, 10, 8, 10)
  )

inset_x <- 0.555
inset_y <- 0.41
inset_width <- 0.42
inset_height <- 0.56
rounded_inset_background <- grid::roundrectGrob(
  x = grid::unit(0.5, "npc"),
  y = grid::unit(0.5, "npc"),
  width = grid::unit(1, "npc"),
  height = grid::unit(1, "npc"),
  r = grid::unit(8, "pt"),
  gp = grid::gpar(fill = "white", col = "#C8C8C8", lwd = 1.1)
)
material_wealth_with_inset <- cowplot::ggdraw(material_wealth_main) +
  cowplot::draw_grob(
    rounded_inset_background,
    x = inset_x,
    y = inset_y,
    width = inset_width,
    height = inset_height
  ) +
  cowplot::draw_plot(
    binary_inset,
    x = inset_x + 0.008,
    y = inset_y + 0.008,
    width = inset_width - 0.016,
    height = inset_height - 0.016
  )

material_inset_stem <- file.path(figure_dir, "material_wealth_with_binary_inset")
ggsave(
  paste0(material_inset_stem, ".png"), material_wealth_with_inset,
  width = 18, height = 10.8, dpi = 300, bg = "white", limitsize = FALSE
)
ggsave(
  paste0(material_inset_stem, ".pdf"), material_wealth_with_inset,
  width = 18, height = 10.8, device = cairo_pdf, bg = "white", limitsize = FALSE
)

# Custom binary H-sol distribution, agreement with the imported H-sol score,
# and quantitative component prevalence by analysis lifestyle group.
custom_hsol_distribution_plot <- custom_hsol_data |>
  filter(In_analysis_sample, is.finite(Custom_HSOL)) |>
  ggplot(aes(x = Custom_HSOL, fill = Lifestyle)) +
  geom_histogram(
    binwidth = 1, boundary = -0.5, position = "dodge",
    color = "white", linewidth = 0.3
  ) +
  scale_fill_manual(values = LIFESTYLE_COLORS, drop = FALSE) +
  scale_x_continuous(breaks = 0:5) +
  scale_y_continuous(
    limits = c(0, NA), labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    title = paste0(
      "Household style of life (H-sol) Continuous lifestyle score\n",
      "Color based on binary categorization"
    ),
    x = "H-sol score", y = "Participants", fill = "Lifestyle"
  ) +
  base_clean_theme +
  theme(legend.position = "top")

custom_hsol_component_plot <- ggplot(
  component_summary,
  aes(x = Component_label, y = percentage_with_item, fill = Lifestyle)
) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_errorbar(
    aes(ymin = ci_lower_percentage, ymax = ci_upper_percentage),
    position = position_dodge(width = 0.72), width = 0.18, linewidth = 0.55
  ) +
  scale_fill_manual(values = LIFESTYLE_COLORS, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 100), breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_flip() +
  labs(
    title = NULL,
    x = NULL,
    y = "% of participants with item used for H-sol scoring",
    fill = "Lifestyle",
    caption = NULL
  ) +
  base_clean_theme +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 22),
    plot.caption = element_text(hjust = 0.5, size = 30, face = "bold",
                                margin = margin(t = 18))
  )

correlation_annotation <- paste0(
  "Pearson r = ", sprintf("%.3f", unname(pearson_test$estimate)),
  "\nSpearman ρ = ", sprintf("%.3f", unname(spearman_test$estimate)),
  "\nn = ", scales::comma(nrow(correlation_data))
)
custom_hsol_correlation_plot <- ggplot(
  correlation_data,
  aes(x = Custom_HSOL, y = Existing_HSOL, color = Lifestyle)
) +
  geom_jitter(width = 0.12, height = if (watowich_scale) 0.02 else 0.12, alpha = 0.28, size = 1.8) +
  geom_smooth(
    aes(group = 1), method = "lm", formula = y ~ x,
    se = TRUE, inherit.aes = TRUE, color = "black", fill = "grey75",
    linewidth = 0.8
  ) +
  annotate(
    "label", x = Inf, y = -Inf, label = correlation_annotation,
    hjust = 1.08, vjust = -0.18, size = 5.3, linewidth = 0.25
  ) +
  scale_color_manual(values = LIFESTYLE_COLORS, drop = FALSE) +
  scale_x_continuous(breaks = 0:5) +
  scale_y_continuous(breaks = if (watowich_scale) seq(0, 1, by = .25) else 0:6) +
  labs(
    title = "Custom versus existing H-sol score",
    x = "H-sol continuous score (0–5)",
    y = if (watowich_scale) "Watowich H-sol score (0–1)" else "Existing H-sol score (0–6)",
    color = "Lifestyle"
  ) +
  base_clean_theme +
  theme(legend.position = "top")

# The five-item comparison is inset into the score distribution. Both panels
# are also saved separately below, while correlation remains a separate figure.
custom_hsol_main <- custom_hsol_distribution_plot +
  theme(legend.position = "none")
custom_hsol_inset <- custom_hsol_component_plot +
  labs(
    x = "Items used for H-sol scoring",
    y = "% of people with item"
  ) +
  theme(
    text = element_text(size = 19.5),
    axis.title = element_text(size = 18),
    axis.text.x = element_text(size = 15),
    axis.text.y = element_text(size = 18, lineheight = 0.9),
    legend.position = "none",
    plot.margin = margin(8, 8, 8, 8)
  )
custom_hsol_figure <- cowplot::ggdraw(custom_hsol_main) +
  cowplot::draw_grob(
    grid::roundrectGrob(
      r = grid::unit(7, "pt"),
      gp = grid::gpar(fill = "white", col = "#B8B8B8", lwd = 1)
    ),
    x = 0.505, y = 0.32, width = 0.485, height = 0.52
  ) +
  cowplot::draw_plot(
    custom_hsol_inset,
    x = 0.52, y = 0.335, width = 0.46, height = 0.49
  )
custom_hsol_stem <- file.path(figure_dir, "custom_binary_hsol_analysis")
ggsave(
  paste0(custom_hsol_stem, ".png"), custom_hsol_figure,
  width = 17, height = 11, dpi = 300, bg = "white", limitsize = FALSE
)
ggsave(
  paste0(custom_hsol_stem, ".pdf"), custom_hsol_figure,
  width = 17, height = 11, device = cairo_pdf, bg = "white", limitsize = FALSE
)

ggsave(
  file.path(figure_dir, "custom_binary_hsol_distribution.png"),
  custom_hsol_distribution_plot,
  width = 13, height = 8, dpi = 300, bg = "white", limitsize = FALSE
)
ggsave(
  file.path(figure_dir, "custom_binary_hsol_component_comparison.png"),
  custom_hsol_component_plot,
  width = 15, height = 9, dpi = 300, bg = "white", limitsize = FALSE
)
ggsave(
  file.path(figure_dir, "custom_vs_existing_hsol_correlation.png"),
  custom_hsol_correlation_plot,
  width = 11, height = 9, dpi = 300, bg = "white", limitsize = FALSE
)

# Exact participant-level and summary data used by the figures.
five_panel_plot_data <- bind_rows(
  classified_data |>
    transmute(
      Panel = "Three-category lifestyle distribution",
      Unique.ID,
      Lifestyle_group = as.character(Lifestyle_three_group),
      Metric = "MW_scores_lifestyle_num",
      Value = Lifestyle_score
    ),
  classified_data |>
    transmute(
      Panel = "Binary lifestyle grouping used in analysis",
      Unique.ID,
      Lifestyle_group = as.character(Lifestyle),
      Metric = "MW_scores_lifestyle",
      Value = NA_real_
    ),
  plot_data |>
    transmute(
      Panel = as.character(Metric_label),
      Unique.ID,
      Lifestyle_group = as.character(Lifestyle),
      Metric,
      Value
    )
)
write.csv(
  five_panel_plot_data,
  file.path(plot_data_dir, "five_lifestyle_distributions_plot_data.csv"),
  row.names = FALSE
)
material_wealth_plot_data <- plot_data |>
  filter(Metric == "MW_scores_material_wealth") |>
  dplyr::select(Unique.ID, Lifestyle, Metric, Value)
write.csv(
  material_wealth_plot_data,
  file.path(plot_data_dir, "material_wealth_histogram_plot_data.csv"),
  row.names = FALSE
)
write.csv(
  binary_group_counts,
  file.path(plot_data_dir, "binary_lifestyle_grouping_plot_data.csv"),
  row.names = FALSE
)
write.csv(
  bind_rows(
    three_group_counts |>
      transmute(
        Panel = "Three-category grouping",
        Lifestyle_group = as.character(Lifestyle_three_group),
        Participant_count
      ),
    binary_group_counts |>
      transmute(
        Panel = "Binary grouping used for analysis",
        Lifestyle_group = as.character(Lifestyle),
        Participant_count
      )
  ),
  file.path(plot_data_dir, "lifestyle_grouping_bar_plots_plot_data.csv"),
  row.names = FALSE
)

summary_table <- plot_data |>
  group_by(Metric, Metric_label, Lifestyle) |>
  summarise(
    n = n(),
    mean = mean(Value),
    sd = sd(Value),
    median = median(Value),
    minimum = min(Value),
    maximum = max(Value),
    .groups = "drop"
  )
write.csv(
  summary_table,
  file.path(table_dir, "lifestyle_metric_descriptive_summary.csv"),
  row.names = FALSE
)
write.csv(
  three_group_counts,
  file.path(table_dir, "pastoralist_peri_urban_urban_counts.csv"),
  row.names = FALSE
)
write.csv(
  binary_group_counts,
  file.path(table_dir, "rural_urban_analysis_group_counts.csv"),
  row.names = FALSE
)

custom_hsol_score_summary <- custom_hsol_data |>
  filter(In_analysis_sample, is.finite(Custom_HSOL)) |>
  group_by(Lifestyle) |>
  summarise(
    n = n(),
    mean = mean(Custom_HSOL),
    sd = sd(Custom_HSOL),
    median = median(Custom_HSOL),
    minimum = min(Custom_HSOL),
    maximum = max(Custom_HSOL),
    .groups = "drop"
  )
custom_hsol_availability <- custom_hsol_data |>
  summarise(
    classified_participants = n(),
    all_five_components_observed = sum(Components_observed == 5L),
    custom_hsol_available = sum(is.finite(Custom_HSOL)),
    existing_hsol_available = sum(is.finite(Existing_HSOL)),
    both_hsol_scores_available = sum(is.finite(Custom_HSOL) & is.finite(Existing_HSOL)),
    verified_analysis_sample = sum(In_analysis_sample),
    custom_hsol_available_in_analysis_sample = sum(
      In_analysis_sample & is.finite(Custom_HSOL)
    )
  )

write.csv(
  custom_hsol_data,
  file.path(plot_data_dir, "custom_binary_hsol_participant_scoring.csv"),
  row.names = FALSE
)
write.csv(
  custom_hsol_components,
  file.path(plot_data_dir, "custom_binary_hsol_component_plot_data.csv"),
  row.names = FALSE
)
write.csv(
  component_summary,
  file.path(table_dir, "custom_binary_hsol_component_prevalence.csv"),
  row.names = FALSE
)
write.csv(
  component_tests,
  file.path(table_dir, "custom_binary_hsol_urban_rural_component_tests.csv"),
  row.names = FALSE
)
write.csv(
  custom_hsol_correlations,
  file.path(table_dir, "custom_vs_existing_hsol_correlations.csv"),
  row.names = FALSE
)
write.csv(
  custom_hsol_score_summary,
  file.path(table_dir, "custom_binary_hsol_descriptive_summary.csv"),
  row.names = FALSE
)
write.csv(
  custom_hsol_availability,
  file.path(table_dir, "custom_binary_hsol_availability.csv"),
  row.names = FALSE
)

message(
  "Verified three-category counts: ",
  paste(names(calculated_three_group), calculated_three_group, sep = "=", collapse = ", ")
)
message(
  "Verified binary counts: ",
  paste(names(calculated_binary), calculated_binary, sep = "=", collapse = ", ")
)
message("Saved five-panel figure to: ", paste0(five_panel_stem, ".png"))
message("Saved Material Wealth inset figure to: ", paste0(material_inset_stem, ".png"))
message("Saved two-panel lifestyle grouping figure to: ", paste0(lifestyle_grouping_bar_stem, ".png"))
message(
  "Calculated custom binary H-sol for ",
  custom_hsol_availability$custom_hsol_available,
  " participants with all five components observed."
)
message("Saved custom binary H-sol analysis figure to: ", paste0(custom_hsol_stem, ".png"))
