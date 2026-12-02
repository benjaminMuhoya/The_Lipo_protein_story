.local_file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.local_file <- if (length(.local_file_arg)) sub("^--file=", "", .local_file_arg[1]) else ""
.local_candidates <- c(
  if (nzchar(.local_file)) dirname(dirname(normalizePath(.local_file, mustWork = FALSE))) else character(),
  getwd(),
  dirname(getwd())
)
.local_root <- .local_candidates[
  file.exists(file.path(
    .local_candidates,
    "results", "diet_pca", "all_foods_descriptive_plot",
    "all_foods_descriptive_weekly_frequency_target_foods_ranked_smd_plot_data.csv"
  ))
][1]
if (is.na(.local_root) || !nzchar(.local_root)) {
  stop("Cannot locate the existing target-food plot-data CSV.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source(file.path(.local_root, "R", "palettes_and_labels.R"))
source(file.path(.local_root, "R", "figure_theme.R"))

out_dir <- file.path(
  .local_root, "results", "diet_pca", "all_foods_descriptive_plot"
)
input_csv <- file.path(
  out_dir,
  "all_foods_descriptive_weekly_frequency_target_foods_ranked_smd_plot_data.csv"
)
output_stem <- file.path(
  out_dir,
  "all_foods_descriptive_weekly_frequency_target_foods_compact_vertical_smd_bar_plot"
)

target_foods <- c(
  "Ngibeiyo nuts", "Engol nuts", "Blood", "Goat", "Sheep",
  "Fermented milk", "Camel", "Ugali",
  "Sukuma wiki", "Onions", "Chips", "Soda", "Chapati",
  "Coffee", "Tea", "Added sugar"
)
display_labels <- c(
  "Ngibeiyo nuts" = "Ngibeiyo nuts",
  "Engol nuts" = "Engol Nuts",
  "Blood" = "Blood",
  "Goat" = "Goat",
  "Sheep" = "Sheep",
  "Fermented milk" = "Fermented milk",
  "Camel" = "Camel",
  "Ugali" = "Ugali",
  "Sukuma wiki" = "Sukuma Wiki",
  "Onions" = "Onions",
  "Chips" = "Chips",
  "Soda" = "Soda",
  "Chapati" = "Chapati",
  "Coffee" = "Coffee",
  "Tea" = "Tea",
  "Added sugar" = "Added sugar"
)

source_data <- read.csv(input_csv, check.names = FALSE, stringsAsFactors = FALSE)
required_columns <- c("Food", "Urban_minus_Rural")
missing_columns <- setdiff(required_columns, names(source_data))
if (length(missing_columns)) {
  stop(
    "Existing plot-data CSV is missing: ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}
if (anyDuplicated(source_data$Food)) {
  stop("The existing plot-data CSV has duplicated foods.", call. = FALSE)
}
if (anyDuplicated(target_foods)) {
  stop("The manually selected target-food list contains duplicates.", call. = FALSE)
}
missing_foods <- setdiff(target_foods, source_data$Food)
if (length(missing_foods)) {
  stop(
    "Selected target foods absent from the existing plot-data CSV: ",
    paste(missing_foods, collapse = ", "),
    call. = FALSE
  )
}

plot_data <- source_data |>
  filter(Food %in% target_foods) |>
  mutate(
    SMD = as.numeric(Urban_minus_Rural),
    Direction = ifelse(SMD < 0, "Rural", "Urban"),
    Food_label = unname(display_labels[Food])
  ) |>
  arrange(SMD) |>
  mutate(
    Plot_order = row_number(),
    Food_label = factor(Food_label, levels = Food_label)
  )

stopifnot(
  nrow(plot_data) == length(target_foods),
  !anyNA(plot_data$SMD),
  all(diff(plot_data$SMD) >= 0),
  min(plot_data$SMD) >= -0.85,
  max(plot_data$SMD) <= 1.20
)

direction_colors <- LIFESTYLE_COLORS
compact_plot <- ggplot(
  plot_data,
  aes(x = Food_label, y = SMD, fill = Direction)
) +
  geom_hline(yintercept = 0, color = "#4D4D4D", linewidth = 0.35) +
  geom_col(width = 0.76) +
  scale_fill_manual(
    values = direction_colors,
    breaks = c("Rural", "Urban"),
    labels = c("Rural (negative)", "Urban (positive)")
  ) +
  scale_y_continuous(
    limits = c(-0.85, 1.20),
    breaks = c(-0.8, -0.4, 0, 0.4, 0.8, 1.2),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = NULL,
    y = "SMD (Urban \u2212 Rural)",
    fill = NULL
  ) +
  theme_publication() +
  theme(
    axis.text.x = element_text(
      angle = 45, hjust = 1, vjust = 1,
      margin = margin(t = 2)
    ),
    legend.title = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

save_publication_plot(
  compact_plot,
  output_stem,
  size = "wide_categorical"
)

ordered_output <- plot_data |>
  mutate(Food_label = as.character(Food_label)) |>
  dplyr::select(
    Plot_order, Food, Food_label, SMD, Direction,
    everything(), -Urban_minus_Rural
  )
write.csv(
  ordered_output,
  paste0(output_stem, "_data.csv"),
  row.names = FALSE,
  na = ""
)

verification <- read.csv(
  paste0(output_stem, "_data.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
stopifnot(
  nrow(verification) == length(target_foods),
  identical(verification$Food, as.character(plot_data$Food)),
  isTRUE(all.equal(verification$SMD, plot_data$SMD, tolerance = 0)),
  min(verification$SMD) >= -0.85,
  max(verification$SMD) <= 1.20,
  file.info(paste0(output_stem, ".png"))$size > 0,
  file.info(paste0(output_stem, ".pdf"))$size > 0
)

message("Created compact vertical target-food SMD PNG, PDF, and ordered data CSV.")
