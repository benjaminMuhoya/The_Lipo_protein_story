.local_file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
.local_file <- if (length(.local_file_arg)) {
  sub("^--file=", "", .local_file_arg[1])
} else {
  ""
}
.local_candidates <- c(
  if (nzchar(.local_file)) {
    dirname(dirname(normalizePath(.local_file, mustWork = FALSE)))
  } else {
    character()
  },
  getwd(),
  dirname(getwd())
)
.local_root <- .local_candidates[
  file.exists(file.path(.local_candidates, "R", "figure_theme.R"))
][1]
if (is.na(.local_root) || !nzchar(.local_root)) {
  stop("Cannot locate the project root.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tibble)
})
source(file.path(.local_root, "R", "palettes_and_labels.R"))
source(file.path(.local_root, "R", "figure_theme.R"))

out_dir <- file.path(
  .local_root, "results", "diet_pca", "all_foods_descriptive_plot"
)
input_csv <- file.path(
  out_dir, "all_foods_descriptive_rural_urban_descriptive_summary.csv"
)
output_stem <- file.path(
  out_dir,
  paste0(
    "all_foods_descriptive_weekly_frequency_target_foods_",
    "grouped_compact_vertical_smd_bar_plot"
  )
)
log_file <- paste0(output_stem, ".log")

food_groups <- tribble(
  ~Group, ~Food, ~Within_group_order,
  "Wild fruits/nuts", "Ngibeiyo nuts", 1L,
  "Wild fruits/nuts", "Engol nuts", 2L,
  "Animal products", "Blood", 1L,
  "Animal products", "Camel", 2L,
  "Animal products", "Goat", 3L,
  "Animal products", "Sheep", 4L,
  "Animal products", "Fermented milk", 5L,
  "Perishable vegetables", "Sukuma wiki", 1L,
  "Perishable vegetables", "Onions", 2L,
  "Perishable vegetables", "Tomatoes", 3L,
  "Manufactured beverages", "Coffee", 1L,
  "Manufactured beverages", "Tea", 2L,
  "Manufactured beverages", "Soda", 3L,
  "Factory processed", "Chapati", 1L,
  "Factory processed", "Ugali", 2L,
  "Factory processed", "Added sugar", 3L
)
group_order <- c(
  "Wild fruits/nuts", "Animal products", "Perishable vegetables",
  "Manufactured beverages", "Factory processed"
)
unassigned_foods <- c("Cow", "General Meat", "Chips", "Rice")

source_data <- read.csv(
  input_csv, check.names = FALSE, stringsAsFactors = FALSE
) |>
  filter(Survey_version == "Weekly-frequency questionnaire")

required_columns <- c("Food", "Urban_minus_Rural")
missing_columns <- setdiff(required_columns, names(source_data))
if (length(missing_columns)) {
  stop(
    "Weekly-frequency summary is missing: ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}
if (anyDuplicated(source_data$Food)) {
  stop("Weekly-frequency summary has duplicated food names.", call. = FALSE)
}
tomatoes_available <- "Tomatoes" %in% source_data$Food
if (!tomatoes_available) {
  writeLines(
    c(
      "Grouped target-food plot was not created.",
      "Tomatoes is unavailable in the weekly-frequency data.",
      paste("Unassigned foods:", paste(unassigned_foods, collapse = ", "))
    ),
    log_file
  )
  stop(
    "Tomatoes is unavailable in the weekly-frequency data; no substitute used.",
    call. = FALSE
  )
}

missing_foods <- setdiff(food_groups$Food, source_data$Food)
if (length(missing_foods)) {
  stop(
    "Assigned foods absent from the weekly-frequency summary: ",
    paste(missing_foods, collapse = ", "),
    call. = FALSE
  )
}

group_gap <- 0.65
plot_data <- food_groups |>
  mutate(Group_order = match(Group, group_order)) |>
  arrange(Group_order, Within_group_order) |>
  mutate(
    Overall_plotting_position =
      row_number() + (Group_order - 1) * group_gap
  ) |>
  left_join(source_data, by = "Food") |>
  mutate(
    SMD = as.numeric(Urban_minus_Rural),
    Direction = ifelse(SMD < 0, "Rural", "Urban"),
    Food_label = recode(Food, "Sukuma wiki" = "Sukuma Wiki")
  )

stopifnot(
  nrow(plot_data) == nrow(food_groups),
  !anyNA(plot_data$SMD),
  identical(plot_data$Food, food_groups$Food),
  min(plot_data$SMD) >= -0.85,
  max(plot_data$SMD) <= 1.20,
  identical(names(LIFESTYLE_COLORS), c("Rural", "Urban"))
)

brackets <- plot_data |>
  group_by(Group, Group_order) |>
  summarise(
    xmin = min(Overall_plotting_position) - 0.38,
    xmax = max(Overall_plotting_position) + 0.38,
    xmid = (xmin + xmax) / 2,
    .groups = "drop"
  ) |>
  mutate(
    Group_label = recode(
      Group,
      "Wild fruits/nuts" = "Wild fruits/\nnuts",
      "Animal products" = "Animal\nproducts",
      "Perishable vegetables" = "Perishable\nvegetables",
      "Manufactured beverages" = "Manufactured\nbeverages",
      "Factory processed" = "Factory\nprocessed"
    )
  )

bracket_y <- 1.225
bracket_tick_y <- 1.19
group_label_y <- 1.285

grouped_plot <- ggplot(
  plot_data,
  aes(x = Overall_plotting_position, y = SMD, fill = Direction)
) +
  geom_hline(yintercept = 0, color = "#4D4D4D", linewidth = 0.35) +
  geom_col(width = 0.76) +
  geom_segment(
    data = brackets,
    aes(x = xmin, xend = xmax, y = bracket_y, yend = bracket_y),
    inherit.aes = FALSE, color = "#666666", linewidth = 0.38
  ) +
  geom_segment(
    data = brackets,
    aes(x = xmin, xend = xmin, y = bracket_y, yend = bracket_tick_y),
    inherit.aes = FALSE, color = "#666666", linewidth = 0.38
  ) +
  geom_segment(
    data = brackets,
    aes(x = xmax, xend = xmax, y = bracket_y, yend = bracket_tick_y),
    inherit.aes = FALSE, color = "#666666", linewidth = 0.38
  ) +
  geom_text(
    data = brackets,
    aes(x = xmid, y = group_label_y, label = Group_label),
    inherit.aes = FALSE, fontface = "bold", size = 6.5,
    lineheight = 0.92, vjust = 0
  ) +
  scale_fill_manual(
    values = LIFESTYLE_COLORS,
    breaks = c("Rural", "Urban"),
    labels = c("Rural (negative)", "Urban (positive)")
  ) +
  scale_x_continuous(
    breaks = plot_data$Overall_plotting_position,
    labels = plot_data$Food_label,
    expand = expansion(add = c(0.55, 0.55))
  ) +
  scale_y_continuous(
    breaks = c(-0.8, -0.4, 0, 0.4, 0.8, 1.2),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(ylim = c(-0.85, 1.20), clip = "off") +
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
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.margin = margin(76, 9, 7, 9)
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

save_publication_plot(
  grouped_plot,
  output_stem,
  size = "wide_categorical"
)

plot_csv <- plot_data |>
  transmute(
    Food = Food_label,
    SMD,
    Group,
    Within_group_order,
    Overall_plotting_position
  )
write.csv(
  plot_csv,
  paste0(output_stem, "_data.csv"),
  row.names = FALSE,
  na = ""
)

writeLines(
  c(
    "Grouped compact vertical weekly-frequency SMD plot",
    paste("Tomatoes present in weekly-frequency data:", tomatoes_available),
    paste("Assigned foods plotted:", nrow(plot_data)),
    paste("Unassigned foods excluded from grouped version:",
          paste(unassigned_foods, collapse = ", ")),
    "Original 19-food ranked figure and compact figure were not modified.",
    paste("Rural color preserved:", unname(LIFESTYLE_COLORS[["Rural"]])),
    paste("Urban color preserved:", unname(LIFESTYLE_COLORS[["Urban"]])),
    paste("PNG:", paste0(output_stem, ".png")),
    paste("PDF:", paste0(output_stem, ".pdf")),
    paste("Plot data:", paste0(output_stem, "_data.csv"))
  ),
  log_file
)

verification <- read.csv(
  paste0(output_stem, "_data.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
stopifnot(
  nrow(verification) == nrow(food_groups),
  identical(verification$Food, plot_data$Food_label),
  isTRUE(all.equal(verification$SMD, plot_data$SMD, tolerance = 0)),
  all(file.info(c(
    paste0(output_stem, ".png"),
    paste0(output_stem, ".pdf"),
    paste0(output_stem, "_data.csv"),
    log_file
  ))$size > 0)
)

message(
  "Created grouped compact vertical target-food SMD PNG, PDF, data CSV, and log."
)
