run_all_foods_descriptive_plot <- function(root) {
  source(file.path(root, "R", "figure_theme.R"))
  source(file.path(root, "R", "palettes_and_labels.R"))
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
  })

  out_dir <- file.path(
    root, "results", "diet_pca", "all_foods_descriptive_plot"
  )
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  prefix <- file.path(out_dir, "all_foods_descriptive_")

  raw_path <- file.path(root, "data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
  harmonized_path <- file.path(
    root, "results", "diet_pca", "method1_harmonized_frequency",
    "method1_harmonized_frequency_cleaned_harmonized_matrix.csv"
  )
  provenance_path <- file.path(
    root, "results", "diet_pca", "shared_audit",
    "shared_method1_method2_harmonized_food_source_provenance.csv"
  )
  version_path <- file.path(
    root, "results", "diet_pca", "shared_audit",
    "shared_method1_method2_survey_version_classification.csv"
  )
  selection_path <- file.path(
    root, "results", "diet_pca", "method1_harmonized_frequency",
    "method1_harmonized_frequency_missingness_variable_selection.csv"
  )
  required <- c(
    raw_path, harmonized_path, provenance_path, version_path, selection_path
  )
  if (!all(file.exists(required))) {
    stop("The all-food descriptive plot requires the saved dietary workflow files.")
  }

  raw <- read.csv(
    raw_path, check.names = FALSE, colClasses = "character", na.strings = NULL
  )
  harmonized <- read.csv(
    harmonized_path, check.names = FALSE, na.strings = ""
  )
  provenance <- read.csv(
    provenance_path, check.names = FALSE, na.strings = ""
  )
  versions <- read.csv(version_path, check.names = FALSE)
  selection <- read.csv(selection_path, check.names = FALSE)

  original_foods <- setdiff(
    names(harmonized), c("Unique.ID", "Survey_version", "Lifestyle")
  )
  expected_blood_sources <- c(
    "Blood.diet.frequency", "Blood.diet.yes.no", "Blood.diet.type",
    "Blood.diet.frequency.change"
  )
  stopifnot("Blood" %in% original_foods)
  stopifnot(all(expected_blood_sources %in% names(raw)))

  weekly_score <- function(x) {
    cleaned <- tolower(trimws(gsub("–|—", "-", ifelse(is.na(x), "", x))))
    cleaned <- gsub("[[:space:]]+", " ", cleaned)
    score_map <- c(
      "never" = 0, "rarely" = 0.5,
      "1-2 times per week" = 1.5,
      "1 - 2 times per week" = 1.5,
      ">2 times per week" = 4, "> 2 times per week" = 4,
      "everyday" = 7, "every day" = 7,
      "once daily" = 7, "more than once daily" = 14
    )
    score <- unname(score_map[cleaned])
    score[grepl("\\|", cleaned)] <- NA_real_
    as.numeric(score)
  }
  general <- raw |>
    transmute(
      Unique.ID,
      `General Meat` = weekly_score(Meat.frequency),
      `General Milk` = weekly_score(Milk.frequency)
    )
  food_matrix <- harmonized |>
    dplyr::select(Unique.ID, all_of(original_foods)) |>
    left_join(general, by = "Unique.ID")
  foods <- setdiff(names(food_matrix), "Unique.ID")
  if (length(foods) != 38L || anyDuplicated(foods) || !"Blood" %in% foods) {
    stop("Expected 38 unique foods including Blood; detected ", length(foods), ".")
  }

  meta <- raw |>
    transmute(
      Unique.ID,
      Lifestyle = case_when(
        MW_scores_lifestyle %in% c("Pastoralist", "PeriUrban") ~ "Rural",
        MW_scores_lifestyle == "Urban" ~ "Urban",
        TRUE ~ NA_character_
      )
    ) |>
    left_join(
      versions |> dplyr::select(Unique.ID, Survey_version),
      by = "Unique.ID"
    )
  analysis <- meta |>
    inner_join(food_matrix, by = "Unique.ID") |>
    filter(
      Lifestyle %in% c("Rural", "Urban"),
      Survey_version %in% c(
        "Weekly-frequency questionnaire", "Daily-frequency questionnaire"
      )
    )

  food_category <- tibble(
    Food = foods,
    Food_category = ifelse(
      Food %in% c(
        "General Meat", "Goat", "Sheep", "Cow", "Camel", "Blood",
        "General Milk", "Fresh milk", "Fermented milk", "Maize", "Githeri",
        "Engol nuts", "Ngibeiyo nuts", "Other nuts"
      ),
      "Rural foods", "Urban foods"
    )
  )
  stopifnot(food_category$Food_category[food_category$Food == "Ugali"] == "Urban foods")

  provenance_crosswalk <- provenance |>
    filter(Food %in% original_foods) |>
    left_join(
      versions |> dplyr::select(Unique.ID, Survey_version),
      by = "Unique.ID"
    ) |>
    filter(!is.na(Source_variable_used)) |>
    distinct(Food, Survey_version, Source_variable_used) |>
    group_by(Food, Survey_version) |>
    summarise(
      Contributing_raw_columns = paste(
        sort(unique(Source_variable_used)), collapse = "; "
      ),
      .groups = "drop"
    )
  general_crosswalk <- tidyr::crossing(
    Food = c("General Meat", "General Milk"),
    Survey_version = c(
      "Weekly-frequency questionnaire", "Daily-frequency questionnaire"
    )
  ) |>
    mutate(
      Contributing_raw_columns = ifelse(
        Food == "General Meat", "Meat.frequency", "Milk.frequency"
      )
    )
  crosswalk <- bind_rows(provenance_crosswalk, general_crosswalk) |>
    right_join(
      tidyr::crossing(
        Food = foods,
        Survey_version = c(
          "Weekly-frequency questionnaire", "Daily-frequency questionnaire"
        )
      ),
      by = c("Food", "Survey_version")
    ) |>
    left_join(food_category, by = "Food") |>
    mutate(
      Harmonized_variable_used = Food,
      Notes_on_duplicate_resolution = case_when(
        Food == "Blood" &
          Survey_version == "Daily-frequency questionnaire" ~
          paste(
            "Blood.diet.yes.no was administered, but Yes does not establish",
            "frequency and the available No-only scores have zero variance;",
            "daily Blood is unavailable for the descriptive frequency plot."
          ),
        Food %in% c("General Meat", "General Milk") ~
          "Broad general-frequency item retained separately from specific meat or milk foods.",
        grepl("frequency.daily", Contributing_raw_columns, fixed = TRUE) ~
          "Daily-frequency source retained within the daily-questionnaire descriptive plot; not merged with the weekly plot.",
        !is.na(Contributing_raw_columns) ~
          "Compatible frequency sources and permitted No-to-Never fallback were harmonized under one readable food label within this questionnaire version.",
        TRUE ~
          "No usable harmonized frequency score was available in this questionnaire version."
      ),
      Availability = case_when(
        Food == "Blood" &
          Survey_version == "Daily-frequency questionnaire" ~
          "Unavailable: no compatible daily frequency measure",
        is.na(Contributing_raw_columns) ~ "Unavailable",
        TRUE ~ "Available"
      )
    ) |>
    arrange(Food, Survey_version)
  write.csv(
    crosswalk,
    paste0(prefix, "unique_food_crosswalk.csv"),
    row.names = FALSE, na = ""
  )

  blood_audit <- bind_rows(lapply(expected_blood_sources, function(column) {
    bind_rows(lapply(
      c(
        "Weekly-frequency questionnaire", "Daily-frequency questionnaire",
        "Neither/insufficient dietary battery"
      ),
      function(version) {
        idx <- match(
          versions$Unique.ID[versions$Survey_version == version], raw$Unique.ID
        )
        values <- trimws(raw[[column]][idx])
        missing <- tolower(ifelse(is.na(values), "", values)) %in%
          c("", "na", "n/a", "nan", "-", "_", "not answered")
        usable <- values[!missing]
        data.frame(
          Source_column = column,
          Questionnaire_version = version,
          Observed_responses = if (length(usable)) {
            paste(
              names(sort(table(usable), decreasing = TRUE)),
              as.integer(sort(table(usable), decreasing = TRUE)),
              sep = " (n = ", collapse = "); "
            ) |> paste0(")")
          } else {
            "None"
          },
          Raw_non_missing_N = length(usable),
          Frequency_score_available = column == "Blood.diet.frequency" &&
            length(usable) > 0,
          Harmonized_food = "Blood",
          Notes = case_when(
            column == "Blood.diet.frequency" ~
              "Primary frequency source; coded with the established weekly-frequency scoring.",
            column == "Blood.diet.yes.no" ~
              "No can support Never; Yes does not establish frequency.",
            column == "Blood.diet.type" ~
              "Animal source/type only; not used as a frequency score.",
            TRUE ~ "Dietary-change variable; excluded from harmonized intake."
          ),
          stringsAsFactors = FALSE
        )
      }
    ))
  }))
  blood_method_status <- data.frame(
    Source_column = "Harmonized Blood status",
    Questionnaire_version = "Workflow inclusion",
    Observed_responses = paste0(
      "Method 1 retained: ",
      selection$Retained_method1[match("Blood", selection$Food)],
      "; original Method 3: TRUE; expanded Method 3: TRUE; Method 4: FALSE"
    ),
    Raw_non_missing_N = sum(!is.na(food_matrix$Blood)),
    Frequency_score_available = TRUE,
    Harmonized_food = "Blood",
    Notes = paste(
      "Method 4 excluded Blood because no compatible daily-frequency Blood",
      "question existed; no daily measure was invented."
    )
  )
  blood_audit <- bind_rows(blood_audit, blood_method_status)
  write.csv(
    blood_audit, paste0(prefix, "blood_audit.csv"),
    row.names = FALSE, na = ""
  )

  long <- analysis |>
    dplyr::select(Unique.ID, Survey_version, Lifestyle, all_of(foods)) |>
    pivot_longer(
      cols = all_of(foods), names_to = "Food", values_to = "Frequency_score"
    ) |>
    left_join(food_category, by = "Food") |>
    group_by(Survey_version, Food) |>
    mutate(
      Overall_mean = mean(Frequency_score, na.rm = TRUE),
      Overall_SD = sd(Frequency_score, na.rm = TRUE),
      Standardized_value = ifelse(
        is.finite(Overall_SD) & Overall_SD > 0,
        (Frequency_score - Overall_mean) / Overall_SD,
        NA_real_
      )
    ) |>
    ungroup()

  summary <- long |>
    group_by(Survey_version, Food_category, Food) |>
    summarise(
      Rural_mean_standardized = mean(
        Standardized_value[Lifestyle == "Rural"], na.rm = TRUE
      ),
      Urban_mean_standardized = mean(
        Standardized_value[Lifestyle == "Urban"], na.rm = TRUE
      ),
      Rural_non_missing_N = sum(
        Lifestyle == "Rural" & !is.na(Standardized_value)
      ),
      Urban_non_missing_N = sum(
        Lifestyle == "Urban" & !is.na(Standardized_value)
      ),
      Overall_non_missing_N = sum(!is.na(Standardized_value)),
      Overall_mean_raw_score = first(Overall_mean),
      Overall_SD_raw_score = first(Overall_SD),
      .groups = "drop"
    ) |>
    mutate(
      Rural_mean_standardized = ifelse(
        is.nan(Rural_mean_standardized), NA_real_, Rural_mean_standardized
      ),
      Urban_mean_standardized = ifelse(
        is.nan(Urban_mean_standardized), NA_real_, Urban_mean_standardized
      ),
      Urban_minus_Rural = Urban_mean_standardized - Rural_mean_standardized,
      Plot_direction = case_when(
        Urban_minus_Rural < 0 ~ "Rural",
        Urban_minus_Rural > 0 ~ "Urban",
        TRUE ~ NA_character_
      )
    ) |>
    filter(
      Rural_non_missing_N > 0, Urban_non_missing_N > 0,
      !is.na(Urban_minus_Rural)
    )
  write.csv(
    summary,
    paste0(prefix, "rural_urban_descriptive_summary.csv"),
    row.names = FALSE, na = ""
  )

  order_table <- summary |>
    group_by(Survey_version, Food_category) |>
    arrange(
      if_else(Food_category == "Rural foods", Urban_minus_Rural, -Urban_minus_Rural),
      .by_group = TRUE
    ) |>
    mutate(Plot_order = row_number()) |>
    ungroup()
  write.csv(
    order_table,
    paste0(prefix, "plotting_order.csv"),
    row.names = FALSE, na = ""
  )

  colors <- LIFESTYLE_COLORS
  base_theme <- theme_publication() +
    theme(
      strip.placement = "outside",
      strip.text.y.right = element_text(angle = 0, face = "bold")
    )
  save_both <- function(plot, stem, width, height) {
    save_publication_plot(
      plot, paste0(prefix, stem), size = "wide_categorical",
      width = width, height = height, dpi = 400
    )
  }
  short_version <- function(x) ifelse(
    grepl("^Weekly", x), "Weekly-frequency questions", "Daily-frequency questions"
  )
  make_plots <- function(version) {
    dat <- order_table |>
      filter(Survey_version == version) |>
      arrange(Food_category, Plot_order) |>
      mutate(
        Food = factor(Food, levels = rev(unique(Food))),
        Plot_direction = factor(Plot_direction, levels = c("Rural", "Urban"))
      )
    directional <- ggplot(
      dat, aes(Urban_minus_Rural, Food, fill = Plot_direction)
    ) +
      geom_vline(xintercept = 0, color = "#555555", linewidth = 0.6) +
      geom_col(width = 0.72) +
      facet_grid(
        Food_category ~ ., scales = "free_y", space = "free_y"
      ) +
      scale_fill_manual(values = colors) +
      labs(
        title = paste("All-food descriptive comparison:", short_version(version)),
        subtitle = stringr::str_wrap(
          paste(
            "Foods are assigned to cultural Rural/Urban food categories;",
            "bar direction shows the observed mean difference and is not a significance test."
          ),
          width = 105
        ),
        x = "Standardized mean difference (Urban − Rural)",
        y = NULL, fill = "Higher observed mean"
      ) + base_theme

    means <- dat |>
      dplyr::select(
        Food_category, Food, Plot_order,
        Rural = Rural_mean_standardized, Urban = Urban_mean_standardized
      ) |>
      pivot_longer(
        c(Rural, Urban), names_to = "Lifestyle",
        values_to = "Mean_standardized_score"
      )
    side <- ggplot(
      means,
      aes(Mean_standardized_score, Food, fill = Lifestyle)
    ) +
      geom_vline(xintercept = 0, color = "#777777", linewidth = 0.5) +
      geom_col(
        position = position_dodge(width = 0.78), width = 0.70
      ) +
      facet_grid(
        Food_category ~ ., scales = "free_y", space = "free_y"
      ) +
      scale_fill_manual(values = colors) +
      labs(
        title = paste(
          "Rural and Urban mean food-frequency scores:",
          short_version(version)
        ),
        subtitle = "Descriptive standardized means; no statistical tests were performed.",
        x = "Mean standardized food-frequency score",
        y = NULL, fill = "Lifestyle"
      ) + base_theme
    list(directional = directional, side = side, n = nrow(dat))
  }

  weekly <- make_plots("Weekly-frequency questionnaire")
  daily <- make_plots("Daily-frequency questionnaire")
  save_both(
    weekly$directional, "weekly_frequency_directional_bar_plot",
    10, max(10, weekly$n * 0.32 + 4)
  )
  save_both(
    daily$directional, "daily_frequency_directional_bar_plot",
    10, max(10, daily$n * 0.32 + 4)
  )
  save_both(
    weekly$side, "weekly_frequency_group_means_bar_plot",
    10, max(10, weekly$n * 0.32 + 4)
  )
  save_both(
    daily$side, "daily_frequency_group_means_bar_plot",
    10, max(10, daily$n * 0.32 + 4)
  )

  target_foods <- c(
    "Ngibeiyo nuts", "Engol nuts", "Blood", "Goat", "Sheep",
    "Fermented milk", "Cow", "Camel", "General Meat", "Ugali",
    "Sukuma wiki", "Onions", "Chips", "Soda", "Rice", "Chapati",
    "Coffee", "Tea", "Added sugar"
  )
  target_data <- summary |>
    filter(
      Survey_version == "Weekly-frequency questionnaire",
      Food %in% target_foods
    )
  missing_target_foods <- setdiff(target_foods, target_data$Food)
  if (length(missing_target_foods)) {
    stop(
      "Requested target foods missing from the weekly descriptive summary: ",
      paste(missing_target_foods, collapse = ", ")
    )
  }
  target_data <- target_data |>
    arrange(Urban_minus_Rural) |>
    mutate(
      Food = factor(Food, levels = Food),
      Plot_direction = factor(Plot_direction, levels = c("Rural", "Urban")),
      SMD_label = sprintf("%+.2f", Urban_minus_Rural),
      Label_hjust = ifelse(Urban_minus_Rural < 0, 1.08, -0.08)
    )
  target_limit <- max(abs(target_data$Urban_minus_Rural)) * 1.16
  target_plot <- ggplot(
    target_data,
    aes(Urban_minus_Rural, Food, fill = Plot_direction)
  ) +
    geom_vline(xintercept = 0, color = "#555555", linewidth = 0.65) +
    geom_col(width = 0.72) +
    geom_text(
      aes(label = SMD_label, hjust = Label_hjust),
      size = 3.4, color = "#222222"
    ) +
    scale_fill_manual(values = colors) +
    scale_x_continuous(
      limits = c(-target_limit, target_limit),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    labs(
      title = "Target-food descriptive comparison",
      subtitle = stringr::str_wrap(
        paste(
          "Weekly-frequency questions; foods are ranked from the most negative",
          "to the most positive standardized mean difference."
        ),
        width = 100
      ),
      x = "Standardized mean difference (Urban − Rural)",
      y = NULL,
      fill = "Higher observed mean"
    ) +
    base_theme +
    theme(
      panel.grid.major.y = element_blank(),
      plot.margin = margin(10, 24, 10, 10)
    )
  save_both(
    target_plot, "weekly_frequency_target_foods_ranked_smd_bar_plot",
    11, 9
  )
  write.csv(
    target_data |>
      mutate(Food = as.character(Food)) |>
      dplyr::select(
        Food, Food_category, Urban_minus_Rural, Plot_direction,
        Rural_mean_standardized, Urban_mean_standardized,
        Rural_non_missing_N, Urban_non_missing_N
      ),
    paste0(prefix, "weekly_frequency_target_foods_ranked_smd_plot_data.csv"),
    row.names = FALSE, na = ""
  )

  duplicates <- crosswalk |>
    filter(
      Availability == "Available",
      grepl(";", Contributing_raw_columns, fixed = TRUE)
    ) |>
    mutate(
      Source_pair = paste(
        Survey_version, Contributing_raw_columns, sep = ": "
      )
    ) |>
    group_by(Food) |>
    summarise(
      Sources = paste(unique(Source_pair), collapse = " | "),
      .groups = "drop"
    ) |>
    filter(grepl(";|\\|", Sources))
  one_version <- crosswalk |>
    filter(Availability == "Available") |>
    count(Food, name = "Versions_available") |>
    filter(Versions_available == 1) |>
    pull(Food)
  proposed_order <- order_table |>
    arrange(Survey_version, Food_category, Plot_order) |>
    transmute(
      Text = paste(
        short_version(Survey_version), Food_category, Plot_order, Food,
        sep = " | "
      )
    ) |>
    pull(Text)
  console <- c(
    sprintf("Total number of unique foods: %d", length(foods)),
    sprintf("Blood present: %s", "Blood" %in% foods),
    sprintf(
      "Duplicate food measurements resolved within questionnaire version: %s",
      ifelse(nrow(duplicates), paste(duplicates$Food, collapse = "; "), "None")
    ),
    sprintf(
      "Foods available in only one questionnaire version: %s",
      ifelse(length(one_version), paste(one_version, collapse = "; "), "None")
    ),
    "Proposed and confirmed plotting order:",
    proposed_order,
    sprintf("Outputs: %s", out_dir)
  )
  message(paste(console, collapse = "\n"))
  writeLines(
    c(
      "ALL-FOODS DESCRIPTIVE VISUALIZATION",
      sprintf("Run date: %s", Sys.time()),
      console,
      "",
      "No regression models, confidence intervals, p-values, FDR correction, or causal interpretation were used."
    ),
    paste0(prefix, "analysis.log")
  )
}
