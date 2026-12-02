#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "scripts/34_dietary_pca.R"
.root_env <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = "")
root <- if (nzchar(.root_env)) normalizePath(.root_env, mustWork = TRUE) else normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
source(file.path(root, "R", "figure_theme.R"))
source(file.path(root, "R", "palettes_and_labels.R"))
raw_path <- file.path(root, "data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
audit_dir <- file.path(root, "results", "dietary_variable_audit")
audit_xlsx <- file.path(audit_dir, "dietary_variable_audit.xlsx")
audit_csv <- file.path(audit_dir, "dietary_variables_primary.csv")
if (!file.exists(audit_xlsx) && !file.exists(audit_csv)) {
  stop("Missing dietary audit. Run `python3 scripts/33_dietary_variable_audit.py` first.", call. = FALSE)
}
out_root <- file.path(root, "results", "diet_pca")
shared_dir <- file.path(out_root, "shared_audit")
m1_dir <- file.path(out_root, "method1_harmonized_frequency")
m2_dir <- file.path(out_root, "method2_food_group")
for (p in c(out_root, shared_dir, m1_dir, m2_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
font_cache <- file.path(tempdir(), "diet_pca_fontconfig")
dir.create(font_cache, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(XDG_CACHE_HOME = font_cache)

method4_only <- "--method4-only" %in% commandArgs(trailingOnly = TRUE)
if (method4_only) {
  source(file.path(root, "R", "method4_cross_questionnaire.R"))
  run_method4_cross_questionnaire(root)
  quit(save = "no", status = 0)
}

method3_only <- "--method3-only" %in% commandArgs(trailingOnly = TRUE)
all_foods_descriptive_only <-
  "--all-foods-descriptive-only" %in% commandArgs(trailingOnly = TRUE)
if (all_foods_descriptive_only) {
  source(file.path(root, "R", "all_foods_descriptive_plot.R"))
  run_all_foods_descriptive_plot(root)
  quit(save = "no", status = 0)
}
method3_meat_milk_only <-
  "--method3-meat-milk-sensitivity-only" %in% commandArgs(trailingOnly = TRUE)
if (method3_meat_milk_only) {
  source(file.path(root, "R", "method3_sparse_plsda.R"))
  source(file.path(root, "R", "method3_meat_milk_sensitivity.R"))
  run_method3_meat_milk_sensitivities(root)
  quit(save = "no", status = 0)
}
if (method3_only) {
  source(file.path(root, "R", "method3_sparse_plsda.R"))
  run_method3_sparse_plsda(root)
  quit(save = "no", status = 0)
}

raw <- read.csv(raw_path, check.names = FALSE, na.strings = NULL, colClasses = "character")
primary <- if (file.exists(audit_xlsx)) {
  readxl::read_excel(audit_xlsx, sheet = "Primary_Dietary")
} else {
  readr::read_csv(audit_csv, show_col_types = FALSE)
}
stopifnot(all(primary$Original_column_name %in% names(raw)))
stopifnot(!anyDuplicated(names(raw)), !anyDuplicated(raw$Unique.ID))
n_raw <- nrow(raw)

missing_tokens <- c("", "na", "n/a", "nan", "not answered", "other/not answered", "-", "_")
canonical_levels <- c(
  "Never", "Rarely", "1–2 Times Per Week", ">2 Times Per Week",
  "Everyday", "Once Daily", "More Than Once Daily", "Yes", "No"
)
weekly_scores <- c(
  "Never" = 0, "Rarely" = 0.5, "1–2 Times Per Week" = 1.5,
  ">2 Times Per Week" = 4, "Everyday" = 7, "Once Daily" = 7,
  "More Than Once Daily" = 14
)

frequency_candidates <- primary$Original_column_name[
  grepl("frequency", primary$Original_column_name, ignore.case = TRUE) &
    !grepl("frequency\\.change", primary$Original_column_name, ignore.case = TRUE)
]
yesno_candidates <- primary$Original_column_name[
  grepl("\\.yes\\.no$", primary$Original_column_name, ignore.case = TRUE)
]
legacy_frequency <- intersect(
  c("Did.your.household.use.cooking.oil.", "Did.your.household.use.sugar.",
    "Did.your.household.use.salt."), primary$Original_column_name
)
clean_candidates <- unique(c(frequency_candidates, yesno_candidates, legacy_frequency))

is_missing <- function(x) {
  z <- tolower(trimws(ifelse(is.na(x), "", x)))
  z %in% missing_tokens
}

weekly_battery_vars <- intersect(
  frequency_candidates[
    grepl("\\.frequency$", frequency_candidates) &
      !grepl("minimal$", frequency_candidates) &
      frequency_candidates != "Other.foods.frequency"
  ], names(raw)
)
daily_battery_vars <- intersect(
  frequency_candidates[grepl("\\.frequency\\.daily$", frequency_candidates)], names(raw)
)
weekly_answer_count <- rowSums(!vapply(raw[weekly_battery_vars], is_missing, logical(n_raw)))
daily_answer_count <- rowSums(!vapply(raw[daily_battery_vars], is_missing, logical(n_raw)))
survey_version <- ifelse(
  weekly_answer_count >= 10, "Weekly-frequency questionnaire",
  ifelse(daily_answer_count >= 8, "Daily-frequency questionnaire", "Neither/insufficient dietary battery")
)
if (any(weekly_answer_count >= 10 & daily_answer_count >= 8)) {
  stop("Survey-version batteries unexpectedly overlap.")
}

standardize_response <- function(x, variable) {
  original <- ifelse(is.na(x), "", x)
  trimmed <- trimws(original)
  lower <- tolower(trimmed)
  missing <- lower %in% missing_tokens
  pipe <- grepl("\\|", trimmed)
  standardized <- rep(NA_character_, length(x))
  reason <- rep(NA_character_, length(x))
  status <- rep("unstandardized", length(x))

  standardized[missing] <- NA_character_
  reason[missing] <- "Blank or explicit empty-response token converted to missing."
  status[missing] <- "missing"

  simple <- !missing & !pipe
  normalized <- tolower(trimws(gsub("[[:space:]]+", " ", trimmed)))
  normalized <- gsub("–|—", "-", normalized)
  map <- c(
    "never" = "Never", "rarely" = "Rarely",
    "1-2 times per week" = "1–2 Times Per Week",
    "1 - 2 times per week" = "1–2 Times Per Week",
    ">2 times per week" = ">2 Times Per Week",
    "> 2 times per week" = ">2 Times Per Week",
    "everyday" = "Everyday", "every day" = "Everyday",
    "once daily" = "Once Daily",
    "more than once daily" = "More Than Once Daily",
    "yes" = "Yes", "no" = "No",
    "daily" = "Once Daily",
    "weekly" = "1–2 Times Per Week"
  )
  mapped <- unname(map[normalized])
  ok <- simple & !is.na(mapped)
  standardized[ok] <- mapped[ok]
  status[ok] <- "standardized"
  reason[ok] <- ifelse(
    trimmed[ok] == mapped[ok],
    "Already in the common vocabulary.",
    ifelse(
      normalized[ok] == "daily",
      "Daily was standardized to Once Daily.",
      ifelse(
        normalized[ok] == "weekly",
        "Weekly was aligned to the once-per-week range 1–2 Times Per Week.",
        "Formatting, capitalization, spacing, or hyphen style standardized."
      )
    )
  )

  alcohol_occasional <- simple & normalized == "occasionally" &
    variable == "Alcohol.frequency.minimal"
  standardized[alcohol_occasional] <- "Rarely"
  status[alcohol_occasional] <- "standardized"
  reason[alcohol_occasional] <-
    "Occasionally was the lowest non-zero category in the three-level alcohol item and was aligned to Rarely."

  status[pipe] <- "ambiguous"
  reason[pipe] <- "Pipe-delimited response contains multiple selections; no numeric value assigned."
  status[!missing & !pipe & is.na(standardized)] <- "unstandardized"
  reason[!missing & !pipe & is.na(standardized)] <-
    "Response was not equivalent to a supported common-vocabulary category."

  data.frame(
    Original_response = original,
    Standardized_response = standardized,
    Cleaning_status = status,
    Conversion_reason = reason,
    stringsAsFactors = FALSE
  )
}

source_type <- function(variable) {
  if (grepl("\\.frequency\\.daily$", variable)) return("daily_frequency")
  if (grepl("frequency", variable, ignore.case = TRUE) || variable %in% legacy_frequency) {
    return("weekly_frequency")
  }
  if (grepl("\\.yes\\.no$", variable, ignore.case = TRUE)) return("yes_no")
  "other"
}

food_label_from_variable <- setNames(
  primary$Food_keyword[match(clean_candidates, primary$Original_column_name)],
  clean_candidates
)

clean_long_parts <- vector("list", length(clean_candidates))
dictionary_parts <- vector("list", length(clean_candidates))
for (j in seq_along(clean_candidates)) {
  variable <- clean_candidates[j]
  cleaned <- standardize_response(raw[[variable]], variable)
  type <- source_type(variable)
  structural <- cleaned$Cleaning_status == "missing" &
    ((type == "weekly_frequency" & survey_version == "Daily-frequency questionnaire") |
       (type == "daily_frequency" & survey_version == "Weekly-frequency questionnaire"))
  cleaned$Cleaning_status[structural] <- "not_administered"
  cleaned$Conversion_reason[structural] <-
    "Question belongs to the other questionnaire battery and was not administered."
  clean_long_parts[[j]] <- data.frame(
    Unique.ID = raw$Unique.ID,
    Survey_version = survey_version,
    Original_variable_name = variable,
    Food_item = unname(food_label_from_variable[variable]),
    Original_response = cleaned$Original_response,
    Standardized_response = cleaned$Standardized_response,
    Cleaning_status = cleaned$Cleaning_status,
    Conversion_reason = cleaned$Conversion_reason,
    stringsAsFactors = FALSE
  )
  dictionary_parts[[j]] <- clean_long_parts[[j]] |>
    count(
      Original_variable_name, Food_item, Original_response,
      Standardized_response, Cleaning_status, Conversion_reason,
      name = "Number_of_affected_observations", .drop = FALSE
    )
}
clean_long <- bind_rows(clean_long_parts)
cleaning_dictionary <- bind_rows(dictionary_parts) |>
  arrange(Original_variable_name, Cleaning_status, desc(Number_of_affected_observations))
ambiguous <- clean_long |>
  filter(Cleaning_status %in% c("ambiguous", "unstandardized")) |>
  mutate(
    Handling = "Excluded for this participant-variable entry; no frequency score assigned.",
    Pipe_investigation = ifelse(
      grepl("\\|", Original_response),
      "Each participant ID is unique, so this is not duplication of participant rows. Multiple conflicting selections were concatenated within one raw cell, consistent with a multi-select/export artifact; no defensible single choice can be recovered.",
      "Response does not map to the supported frequency/yes-no vocabulary."
    )
  )

write.csv(
  cleaning_dictionary,
  file.path(shared_dir, "shared_method1_method2_response_cleaning_dictionary.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  clean_long,
  file.path(shared_dir, "shared_method1_method2_participant_response_cleaning_audit.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  ambiguous,
  file.path(shared_dir, "shared_method1_method2_ambiguous_responses.csv"),
  row.names = FALSE, na = ""
)
write.csv(
  data.frame(
    Unique.ID = raw$Unique.ID,
    Weekly_battery_nonmissing_answers = weekly_answer_count,
    Daily_battery_nonmissing_answers = daily_answer_count,
    Survey_version = survey_version
  ),
  file.path(shared_dir, "shared_method1_method2_survey_version_classification.csv"),
  row.names = FALSE
)

food_map <- tribble(
  ~Food, ~Group, ~Frequency_sources, ~Yes_no_sources,
  "Fresh milk", "Milk", "Fresh.milk.frequency", "Fresh.milk.yes.no",
  "Fermented milk", "Milk", "Fermented.milk.frequency", "Fermented.milk.yes.no",
  "Goat", "Ruminant foods", "Goat.meat.frequency", "Goat.meat.yes.no",
  "Sheep", "Ruminant foods", "Sheep.meat.frequency", "Sheep.meat.yes.no",
  "Cow", "Ruminant foods", "Cow.meat.frequency", "Cow.meat.yes.no",
  "Camel", "Ruminant foods", "Camel.meat.frequency", "Camel.meat.yes.no",
  "Blood", "Ruminant foods", "Blood.diet.frequency", "Blood.diet.yes.no",
  "Chicken", "Other animal foods", "Chicken.meat.frequency", "Chicken.meat.yes.no",
  "Fish", "Other animal foods", "Fish.frequency", "Fish.yes.no",
  "Eggs", "Other animal foods", "Eggs.frequency|Eggs.frequency.daily", "Eggs.yes.no",
  "Ugali", "Grains and starches", "Ugali.frequency|Ugali.frequency.daily", "Ugali.yes.no",
  "Maize", "Grains and starches", "Maize.frequency", "Maize.yes.no",
  "Rice", "Grains and starches", "Rice.frequency|Rice.frequency.daily", "Rice.yes.no",
  "Bread", "Grains and starches", "Bread.frequency", "Bread.yes.no",
  "Chapati", "Grains and starches", "Chapati.frequency", "Chapati.yes.no",
  "Githeri", "Grains and starches", "Githeri.frequency|Githeri.frequency.daily", "Githeri.yes.no",
  "Potatoes", "Grains and starches", "Potatoes.frequency|Potatoes.frequency.daily", "Potatoes.yes.no",
  "Tomatoes", "Vegetables", "Tomatoes.frequency|Tomatoes.frequency.daily", "Tomatoes.yes.no",
  "Onions", "Vegetables", "Onions.frequency|Onions.frequency.daily", "Onions.yes.no",
  "Cabbage", "Vegetables", "Cabbage.frequency|Cabbage.frequency.daily", "Cabbage.yes.no",
  "Spinach", "Vegetables", "Spinach.frequency|Spinach.frequency.daily", "Spinach.yes.no",
  "Sukuma wiki", "Vegetables", "Sukuma.wiki.frequency|Sukuma.wiki.frequency.daily", "Sukuma.wiki.yes.no",
  "Other vegetables", "Vegetables", "Other.vegetables.other.than.onions.cabbage.spinach.sukuma..frequency", "Other.vegetables.yes.no",
  "Fruits", "Fruits", "Fruits.frequency", "Fruits.yes.no",
  "Engol nuts", "Nuts", "Engol.nuts.frequency", "Engol.nuts.yes.no",
  "Ngibeiyo nuts", "Nuts", "Ngibeiyo.nuts.frequency", "Ngibeiyo.nuts.yes.no",
  "Other nuts", "Nuts", "Other.nuts.other.than.engol.ngibeiyo..frequency", "Other.nuts.yes.no",
  "Soda", "Market or processed foods", "Soda.frequency|Soda.frequency.daily", "Soda.yes.no",
  "Sweets", "Market or processed foods", "Sweets.frequency|Sweets.frequency.daily", "Sweets.yes.no",
  "Chips", "Market or processed foods", "Chips.frequency|Chips.frequency.daily", "Chips.yes.no",
  "Fried foods", "Market or processed foods", "Fried.foods.frequency.daily", "Fried.foods.yes.no",
  "Added sugar", "Added ingredients", "Added.sugar.frequency|Does.your.household.use.added.sugar.frequency|Did.your.household.use.sugar.", "Added.sugar.yes.no|Added.sugar.household.yes.no",
  "Added salt", "Added ingredients", "Added.salt.frequency|Does.your.household.use.salt.frequency|Did.your.household.use.salt.", "Added.salt.yes.no|Added.salt.household.yes.no",
  "Cooking oil", "Added ingredients", "Cooking.oil.frequency|Does.your.household.use.cooking.oil.frequency|Did.your.household.use.cooking.oil.", "Cooking.oil.yes.no|Cooking.oil.household.yes.no",
  "Tea", "Non-alcoholic beverages", "Tea.frequency|Tea.frequency.daily", "Tea.yes.no",
  "Coffee", "Non-alcoholic beverages", "Coffee.frequency", "Coffee.yes.no"
)

all_sources <- unique(c(
  unlist(strsplit(food_map$Frequency_sources, "\\|", fixed = FALSE)),
  unlist(strsplit(food_map$Yes_no_sources, "\\|", fixed = FALSE))
))
stopifnot(all(all_sources %in% names(raw)))

primary_disposition <- primary |>
  transmute(
    Original_column_name,
    Food_keyword,
    PCA_cleaning_disposition = case_when(
      Original_column_name %in% all_sources ~ "Included as a harmonization source",
      grepl("frequency\\.change", Original_column_name, ignore.case = TRUE) ~
        "Excluded: dietary-change variable",
      grepl("quantity|\\.quant|cups|amount", Original_column_name, ignore.case = TRUE) ~
        "Excluded: quantity measure; not compatible with the common ordinal-frequency scale",
      grepl("special\\.diet", Original_column_name, ignore.case = TRUE) ~
        "Excluded: special-diet variable",
      grepl("water", Original_column_name, ignore.case = TRUE) ~
        "Excluded: water amount, source, treatment, or practice",
      grepl("last\\.meal|last\\.drink|breakfast|lunch|dinner|last\\.24\\.hours|not\\.fasting|meals\\.per\\.day",
            Original_column_name, ignore.case = TRUE) ~
        "Excluded: meal/drink timing or recent meal recall",
      grepl("alcohol", Original_column_name, ignore.case = TRUE) ~
        "Excluded: alcohol was not part of the prespecified food-group framework",
      Original_column_name %in% c(
        "Meat.frequency", "Milk.frequency", "Meat.yes.no", "Milk.yes.no",
        "Meat.frequency.daily", "Milk.frequency.daily"
      ) ~ "Excluded: aggregate measure redundant with retained item-specific foods",
      grepl("\\.type$|other\\.foods|foods\\.you\\.eat|what\\.kind",
            Original_column_name, ignore.case = TRUE) ~
        "Excluded: food type or free-text response, not an ordinal frequency",
      grepl("hotel|restaurant|special|refrain|think\\.of\\.food|eat\\.more",
            Original_column_name, ignore.case = TRUE) ~
        "Excluded: dietary practice rather than a specific food-frequency item",
      TRUE ~ "Excluded: not a compatible item-level ordinal food-frequency measure"
    )
  )
write.csv(
  primary_disposition,
  file.path(shared_dir, "shared_method1_method2_primary_variable_disposition.csv"),
  row.names = FALSE
)

cleaned_cache <- lapply(all_sources, function(v) standardize_response(raw[[v]], v))
names(cleaned_cache) <- all_sources

harmonized <- data.frame(Unique.ID = raw$Unique.ID, stringsAsFactors = FALSE)
provenance_parts <- vector("list", nrow(food_map))
for (j in seq_len(nrow(food_map))) {
  food <- food_map$Food[j]
  freq_sources <- strsplit(food_map$Frequency_sources[j], "\\|")[[1]]
  yn_sources <- strsplit(food_map$Yes_no_sources[j], "\\|")[[1]]
  score <- rep(NA_real_, n_raw)
  source_used <- rep(NA_character_, n_raw)
  standardized_used <- rep(NA_character_, n_raw)
  resolution <- rep("No usable frequency; missing or not administered", n_raw)
  ambiguous_frequency <- rep(FALSE, n_raw)

  for (v in freq_sources) {
    cl <- cleaned_cache[[v]]
    ambiguous_frequency <- ambiguous_frequency | cl$Cleaning_status %in% c("ambiguous", "unstandardized")
    usable <- is.na(score) & cl$Standardized_response %in% names(weekly_scores)
    score[usable] <- unname(weekly_scores[cl$Standardized_response[usable]])
    source_used[usable] <- v
    standardized_used[usable] <- cl$Standardized_response[usable]
    resolution[usable] <- "Frequency response used"
  }
  for (v in yn_sources) {
    cl <- cleaned_cache[[v]]
    no_fallback <- is.na(score) & !ambiguous_frequency & cl$Standardized_response == "No"
    score[no_fallback] <- 0
    source_used[no_fallback] <- v
    standardized_used[no_fallback] <- "No"
    resolution[no_fallback] <- "Yes/no fallback: No supports Never"
    yes_unknown <- is.na(score) & !ambiguous_frequency & cl$Standardized_response == "Yes"
    resolution[yes_unknown] <- "Yes confirms consumption but frequency is unknown; left missing"
  }
  resolution[is.na(score) & ambiguous_frequency] <-
    "Ambiguous or unsupported frequency response; left missing and no yes/no backfill used"
  harmonized[[food]] <- score
  provenance_parts[[j]] <- data.frame(
    Unique.ID = raw$Unique.ID, Food = food, Group = food_map$Group[j],
    Weekly_frequency_score = score, Source_variable_used = source_used,
    Standardized_response_used = standardized_used, Resolution = resolution,
    stringsAsFactors = FALSE
  )
}
provenance <- bind_rows(provenance_parts)

lifestyle <- case_when(
  raw$MW_scores_lifestyle %in% c("Pastoralist", "PeriUrban") ~ "Rural",
  raw$MW_scores_lifestyle == "Urban" ~ "Urban",
  TRUE ~ NA_character_
)
participant_meta <- data.frame(
  Unique.ID = raw$Unique.ID,
  Survey_version = survey_version,
  Lifestyle = factor(lifestyle, levels = c("Rural", "Urban")),
  stringsAsFactors = FALSE
)

write.csv(
  provenance,
  file.path(shared_dir, "shared_method1_method2_harmonized_food_source_provenance.csv"),
  row.names = FALSE, na = ""
)

candidate_stats <- lapply(food_map$Food, function(food) {
  x <- harmonized[[food]]
  data.frame(
    Food = food,
    Group = food_map$Group[match(food, food_map$Food)],
    Non_missing_N = sum(!is.na(x)),
    Missing_N = sum(is.na(x)),
    Missing_percent = mean(is.na(x)) * 100,
    Unique_nonmissing_values = length(unique(x[!is.na(x)])),
    Variance = var(x, na.rm = TRUE),
    Near_zero_variance = length(unique(x[!is.na(x)])) < 2 ||
      is.na(var(x, na.rm = TRUE)) || var(x, na.rm = TRUE) < 1e-8,
    stringsAsFactors = FALSE
  )
}) |> bind_rows()

usable_foods <- candidate_stats$Food[!candidate_stats$Near_zero_variance]
select_for_complete_n <- function(matrix, variables, minimum_n = 1000) {
  retained <- variables
  removed <- data.frame(Food = character(), Removal_step = integer(),
                        Complete_N_after_removal = integer(), stringsAsFactors = FALSE)
  complete_n <- sum(complete.cases(matrix[retained]))
  step <- 0L
  while (complete_n < minimum_n && length(retained) > 2) {
    gains <- vapply(retained, function(v) {
      sum(complete.cases(matrix[setdiff(retained, v)]))
    }, integer(1))
    coverage <- vapply(retained, function(v) sum(!is.na(matrix[[v]])), integer(1))
    order_idx <- order(-gains, coverage, retained)
    remove_v <- retained[order_idx[1]]
    retained <- setdiff(retained, remove_v)
    complete_n <- sum(complete.cases(matrix[retained]))
    step <- step + 1L
    removed <- bind_rows(removed, data.frame(
      Food = remove_v, Removal_step = step,
      Complete_N_after_removal = complete_n, stringsAsFactors = FALSE
    ))
  }
  list(retained = retained, removed = removed, complete_n = complete_n)
}

m1_selection <- select_for_complete_n(harmonized, usable_foods, 1000)
m1_foods <- m1_selection$retained
m1_complete <- complete.cases(harmonized[m1_foods])
m1_n <- sum(m1_complete)
if (m1_n < 1000) {
  stop("Method 1 cannot reach 1,000 complete participants under the specified rules.")
}

candidate_stats <- candidate_stats |>
  left_join(m1_selection$removed, by = "Food") |>
  mutate(
    Retained_method1 = Food %in% m1_foods,
    Exclusion_reason_method1 = case_when(
      Near_zero_variance ~ "Excluded before PCA: near-zero variance.",
      Retained_method1 ~ "Retained.",
      !is.na(Removal_step) ~
        "Excluded by deterministic coverage pruning because it caused substantial complete-case loss; removal was independent of lifestyle and PCA results.",
      TRUE ~ "Excluded for redundancy or interpretability."
    )
  )

cat("Pre-PCA validation\n")
cat("Original raw-data sample size:", n_raw, "\n")
cat("Dietary variables audited:", nrow(primary), "\n")
cat("Harmonized food variables created:", nrow(food_map), "\n")
cat("Method 1 foods retained:", length(m1_foods), "\n")
cat("Method 1 complete-case N:", m1_n, "\n")

m1_matrix <- harmonized[m1_complete, m1_foods, drop = FALSE]
m1_pca <- prcomp(m1_matrix, center = TRUE, scale. = TRUE)
m1_scores <- as.data.frame(m1_pca$x) |>
  mutate(Unique.ID = harmonized$Unique.ID[m1_complete], .before = 1) |>
  left_join(participant_meta, by = "Unique.ID")
m1_loadings <- as.data.frame(m1_pca$rotation) |>
  mutate(Food = rownames(m1_pca$rotation), .before = 1)
m1_variance <- data.frame(
  PC = paste0("PC", seq_along(m1_pca$sdev)),
  Eigenvalue = m1_pca$sdev^2,
  Variance_explained_percent = 100 * m1_pca$sdev^2 / sum(m1_pca$sdev^2),
  Cumulative_variance_percent = 100 * cumsum(m1_pca$sdev^2) / sum(m1_pca$sdev^2)
)

top_loadings <- function(loadings, label_col, n = 5) {
  bind_rows(lapply(c("PC1", "PC2"), function(pc) {
    bind_rows(
      loadings |> filter(.data[[pc]] < 0) |> arrange(.data[[pc]]) |> slice_head(n = n) |>
        transmute(PC = pc, Direction = "Negative", Item = .data[[label_col]], Loading = .data[[pc]]),
      loadings |> filter(.data[[pc]] > 0) |> arrange(desc(.data[[pc]])) |> slice_head(n = n) |>
        transmute(PC = pc, Direction = "Positive", Item = .data[[label_col]], Loading = .data[[pc]])
    )
  }))
}
m1_strong <- top_loadings(m1_loadings, "Food")

m1_export_matrix <- harmonized |>
  left_join(participant_meta, by = "Unique.ID") |>
  select(Unique.ID, Survey_version, Lifestyle, all_of(food_map$Food))
write.csv(m1_export_matrix, file.path(m1_dir, "method1_harmonized_frequency_cleaned_harmonized_matrix.csv"), row.names = FALSE, na = "")
write.csv(candidate_stats, file.path(m1_dir, "method1_harmonized_frequency_missingness_variable_selection.csv"), row.names = FALSE, na = "")
write.csv(m1_scores, file.path(m1_dir, "method1_harmonized_frequency_pca_scores.csv"), row.names = FALSE, na = "")
write.csv(m1_loadings, file.path(m1_dir, "method1_harmonized_frequency_pca_loadings.csv"), row.names = FALSE)
write.csv(m1_variance, file.path(m1_dir, "method1_harmonized_frequency_variance_explained.csv"), row.names = FALSE)
write.csv(m1_strong, file.path(m1_dir, "method1_harmonized_frequency_strongest_pc1_pc2_loadings.csv"), row.names = FALSE)

theme_pca <- function() {
  theme_publication()
}
lifestyle_colors <- LIFESTYLE_COLORS
ellipse_ok <- function(scores) {
  counts <- table(droplevels(scores$Lifestyle))
  length(counts) > 1 && all(counts >= 20)
}

plot_scores <- function(scores, variance, caption, title, path) {
  p <- ggplot(scores, aes(PC1, PC2, color = Lifestyle)) +
    geom_point(alpha = 0.62, size = 1.7, na.rm = TRUE) +
    scale_color_manual(values = lifestyle_colors, drop = FALSE, na.translate = FALSE) +
    labs(
      title = title,
      x = sprintf("PC1 (%.1f%%)", variance$Variance_explained_percent[1]),
      y = sprintf("PC2 (%.1f%%)", variance$Variance_explained_percent[2]),
      color = "Lifestyle", caption = stringr::str_wrap(caption, width = 115)
    ) + theme_pca()
  if (ellipse_ok(scores)) {
    p <- p + stat_ellipse(level = 0.95, linewidth = 0.75, na.rm = TRUE)
  }
  save_publication_plot(
    p, path, size = "square_scatter", width = 8.5, height = 7.2, dpi = 400
  )
}

plot_scree <- function(variance, title, path) {
  d <- head(variance, 10)
  p <- ggplot(d, aes(factor(PC, levels = PC), Variance_explained_percent)) +
    geom_col(fill = "#416A8A", width = 0.72) +
    geom_text(aes(label = sprintf("%.1f%%", Variance_explained_percent)), vjust = -0.35, size = 3.2) +
    labs(title = title, x = NULL, y = "Variance explained (%)") +
    expand_limits(y = max(d$Variance_explained_percent) * 1.12) + theme_pca()
  save_publication_plot(p, path, size = "standard_single", dpi = 400)
}

plot_loadings <- function(loadings, label_col, title, path) {
  p <- ggplot(loadings, aes(PC1, PC2, label = .data[[label_col]])) +
    geom_hline(yintercept = 0, color = "#D0D0D0") +
    geom_vline(xintercept = 0, color = "#D0D0D0") +
    geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2),
                 arrow = arrow(length = unit(0.13, "cm")), color = "#416A8A", linewidth = 0.5) +
    geom_text_repel(size = 3.1, max.overlaps = Inf, seed = 20260723) +
    coord_equal() + labs(title = title, x = "PC1 loading", y = "PC2 loading") + theme_pca()
  save_publication_plot(
    p, path, size = "square_scatter", width = 8.5, height = 7.2, dpi = 400
  )
}

m1_caption <- sprintf(
  "Harmonized food-frequency PCA: approximate weekly-frequency scores; complete cases N = %d; foods = %d; variables centered and scaled; lifestyle used only for coloring.",
  m1_n, length(m1_foods)
)
plot_scree(m1_variance, "Method 1: harmonized ordinal food-frequency PCA",
           file.path(m1_dir, "method1_harmonized_frequency_scree_plot.png"))
plot_scores(m1_scores, m1_variance, m1_caption,
            "Method 1: harmonized ordinal food-frequency PCA",
            file.path(m1_dir, "method1_harmonized_frequency_pc1_pc2_scores_by_lifestyle.png"))
plot_loadings(m1_loadings, "Food", "Method 1: PC1 and PC2 food loadings",
              file.path(m1_dir, "method1_harmonized_frequency_pc1_pc2_loading_plot.png"))

# Method 2: standardize each food first, then require at least 75% observed per group.
food_to_group <- candidate_stats |>
  select(Food, Non_missing_N, Variance, Near_zero_variance) |>
  left_join(food_map |> select(Food, Group, Frequency_sources, Yes_no_sources), by = "Food") |>
  mutate(
    Adequately_measured = Non_missing_N >= 1000 & !Near_zero_variance,
    Included_as_group_component = Adequately_measured,
    Component_exclusion_reason = ifelse(
      Adequately_measured, "Retained as a group component.",
      "Excluded as a group component: fewer than 1,000 observed values or near-zero variance."
    )
  )
write.csv(food_to_group, file.path(m2_dir, "method2_food_group_food_to_group_dictionary.csv"), row.names = FALSE)

component_foods <- food_to_group$Food[food_to_group$Included_as_group_component]
zfoods <- as.data.frame(lapply(harmonized[component_foods], function(x) {
  ifelse(is.na(x), NA_real_, (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE))
}), check.names = FALSE)
groups <- unique(food_map$Group)
group_scores <- data.frame(Unique.ID = raw$Unique.ID, stringsAsFactors = FALSE)
group_missingness_parts <- list()
for (group in groups) {
  items <- food_to_group$Food[
    food_to_group$Group == group & food_to_group$Included_as_group_component
  ]
  if (!length(items)) next
  required <- ceiling(0.75 * length(items))
  observed <- rowSums(!is.na(zfoods[items]))
  score <- rowMeans(zfoods[items], na.rm = TRUE)
  score[observed < required] <- NA_real_
  group_scores[[group]] <- score
  group_missingness_parts[[group]] <- data.frame(
    Food_group = group, Component_foods = paste(items, collapse = "; "),
    Number_of_components = length(items), Minimum_observed_required = required,
    Non_missing_N = sum(!is.na(score)), Missing_N = sum(is.na(score)),
    Missing_percent = mean(is.na(score)) * 100,
    Variance = var(score, na.rm = TRUE),
    Near_zero_variance = length(unique(score[!is.na(score)])) < 2 ||
      is.na(var(score, na.rm = TRUE)) || var(score, na.rm = TRUE) < 1e-8,
    stringsAsFactors = FALSE
  )
}
group_missingness <- bind_rows(group_missingness_parts)
usable_groups <- group_missingness$Food_group[!group_missingness$Near_zero_variance]
m2_selection <- select_for_complete_n(group_scores, usable_groups, 1000)
m2_groups <- m2_selection$retained
m2_complete <- complete.cases(group_scores[m2_groups])
m2_n <- sum(m2_complete)
if (m2_n < 1000) {
  stop("Method 2 cannot reach 1,000 complete participants under the specified rules.")
}
group_missingness <- group_missingness |>
  left_join(m2_selection$removed |> rename(Food_group = Food), by = "Food_group") |>
  mutate(
    Retained_method2 = Food_group %in% m2_groups,
    Exclusion_reason_method2 = case_when(
      Near_zero_variance ~ "Excluded before PCA: near-zero variance.",
      Retained_method2 ~ "Retained.",
      !is.na(Removal_step) ~
        "Excluded by deterministic coverage pruning because it caused substantial complete-case loss; removal was independent of lifestyle and PCA results.",
      TRUE ~ "Excluded because the group was inadequately measured."
    )
  )

cat("Method 2 food groups retained:", length(m2_groups), "\n")
cat("Method 2 complete-case N:", m2_n, "\n")
cat("Ambiguous or unstandardized participant-variable responses:", nrow(ambiguous), "\n")

m2_matrix <- group_scores[m2_complete, m2_groups, drop = FALSE]
m2_pca <- prcomp(m2_matrix, center = TRUE, scale. = TRUE)
m2_scores <- as.data.frame(m2_pca$x) |>
  mutate(Unique.ID = group_scores$Unique.ID[m2_complete], .before = 1) |>
  left_join(participant_meta, by = "Unique.ID")
m2_loadings <- as.data.frame(m2_pca$rotation) |>
  mutate(Food_group = rownames(m2_pca$rotation), .before = 1)
m2_variance <- data.frame(
  PC = paste0("PC", seq_along(m2_pca$sdev)),
  Eigenvalue = m2_pca$sdev^2,
  Variance_explained_percent = 100 * m2_pca$sdev^2 / sum(m2_pca$sdev^2),
  Cumulative_variance_percent = 100 * cumsum(m2_pca$sdev^2) / sum(m2_pca$sdev^2)
)
m2_strong <- top_loadings(m2_loadings, "Food_group")
m2_export_scores <- group_scores |>
  left_join(participant_meta, by = "Unique.ID") |>
  select(Unique.ID, Survey_version, Lifestyle, everything())

write.csv(m2_export_scores, file.path(m2_dir, "method2_food_group_participant_score_matrix.csv"), row.names = FALSE, na = "")
write.csv(group_missingness, file.path(m2_dir, "method2_food_group_missingness_selection.csv"), row.names = FALSE, na = "")
write.csv(m2_scores, file.path(m2_dir, "method2_food_group_pca_scores.csv"), row.names = FALSE, na = "")
write.csv(m2_loadings, file.path(m2_dir, "method2_food_group_pca_loadings.csv"), row.names = FALSE)
write.csv(m2_variance, file.path(m2_dir, "method2_food_group_variance_explained.csv"), row.names = FALSE)
write.csv(m2_strong, file.path(m2_dir, "method2_food_group_strongest_pc1_pc2_loadings.csv"), row.names = FALSE)

m2_caption <- sprintf(
  "Food-group PCA: mean standardized intake across %d dietary groups; ≥75%% of items required per group; complete cases N = %d; group scores centered and scaled; lifestyle used only for coloring.",
  length(m2_groups), m2_n
)
plot_scree(m2_variance, "Method 2: food-group score PCA",
           file.path(m2_dir, "method2_food_group_scree_plot.png"))
plot_scores(m2_scores, m2_variance, m2_caption,
            "Method 2: food-group score PCA",
            file.path(m2_dir, "method2_food_group_pc1_pc2_scores_by_lifestyle.png"))
plot_loadings(m2_loadings, "Food_group", "Method 2: PC1 and PC2 food-group loadings",
              file.path(m2_dir, "method2_food_group_pc1_pc2_loading_plot.png"))

exclusion_summary <- bind_rows(
  candidate_stats |>
    filter(!Retained_method1) |>
    transmute(Method = "Method 1", Variable = Food, Reason = Exclusion_reason_method1),
  group_missingness |>
    filter(!Retained_method2) |>
    transmute(Method = "Method 2", Variable = Food_group, Reason = Exclusion_reason_method2)
)
write.csv(
  exclusion_summary,
  file.path(shared_dir, "shared_method1_method2_excluded_variables_and_reasons.csv"),
  row.names = FALSE
)

summary_table <- data.frame(
  Metric = c(
    "Original raw-data sample size", "Dietary variables audited",
    "Harmonized food variables created", "Method 1 variables retained",
    "Method 1 complete-case N", "Method 2 groups retained",
    "Method 2 complete-case N", "Ambiguous or unstandardized entries",
    "Weekly-frequency questionnaire participants",
    "Daily-frequency questionnaire participants",
    "Neither/insufficient dietary battery participants"
  ),
  Value = c(
    n_raw, nrow(primary), nrow(food_map), length(m1_foods), m1_n,
    length(m2_groups), m2_n, nrow(ambiguous),
    sum(survey_version == "Weekly-frequency questionnaire"),
    sum(survey_version == "Daily-frequency questionnaire"),
    sum(survey_version == "Neither/insufficient dietary battery")
  )
)
write.csv(
  summary_table,
  file.path(shared_dir, "shared_method1_method2_analysis_summary.csv"),
  row.names = FALSE
)

writeLines(
  c(
    "METHOD 1 — HARMONIZED ORDINAL FOOD-FREQUENCY PCA",
    sprintf("Run date: %s", Sys.time()),
    sprintf("Raw N: %d", n_raw),
    sprintf("Harmonized foods created: %d", nrow(food_map)),
    sprintf("Foods retained: %d", length(m1_foods)),
    sprintf("Complete-case N: %d", m1_n),
    sprintf("Retained foods: %s", paste(m1_foods, collapse = "; ")),
    "Scoring: Never=0; Rarely=0.5; 1–2/week=1.5; >2/week=4; Everyday=7; Once Daily=7; More Than Once Daily=14.",
    "Scores are ordinal approximations, not exact observed intake.",
    "Variables were centered and scaled. Lifestyle was joined only after PCA for plot coloring.",
    capture.output(sessionInfo())
  ),
  file.path(m1_dir, "method1_harmonized_frequency_analysis.log")
)
writeLines(
  c(
    "METHOD 2 — FOOD-GROUP SCORE PCA",
    sprintf("Run date: %s", Sys.time()),
    sprintf("Raw N: %d", n_raw),
    sprintf("Food groups retained: %d", length(m2_groups)),
    sprintf("Complete-case N: %d", m2_n),
    sprintf("Retained groups: %s", paste(m2_groups, collapse = "; ")),
    "Individual food variables were standardized before group means.",
    "At least 75% of component foods were required for each group score.",
    "Final group scores were centered and scaled. Lifestyle was joined only after PCA for plot coloring.",
    capture.output(sessionInfo())
  ),
  file.path(m2_dir, "method2_food_group_analysis.log")
)

methods_results <- c(
  "# Dietary PCA methods and validation summary",
  "",
  sprintf("The raw dataset contained %d participants and the dietary audit contained %d primary variables.", n_raw, nrow(primary)),
  sprintf("The harmonization created %d food variables. Method 1 retained %d foods and %d complete participants.", nrow(food_map), length(m1_foods), m1_n),
  sprintf("Method 2 retained %d food groups and %d complete participants.", length(m2_groups), m2_n),
  "",
  "Frequency scores are ordinal approximations of weekly consumption and are not exact observed intake.",
  "Pipe-delimited conflicting responses were not numerically resolved. Missing and structurally not-administered responses were never recoded to zero.",
  "Yes/no variables were used only when frequency was absent: No supported Never, while Yes remained missing because it did not establish frequency.",
  "Variable selection used coverage, redundancy, interpretability and variance only; lifestyle and PCA results were not used.",
  "Lifestyle was joined after each PCA solely for visualization. No association tests were performed and no causal inference was made."
)
writeLines(methods_results, file.path(out_root, "diet_pca_methods_and_validation_summary.md"))

cat("Analysis complete. Outputs:", out_root, "\n")

# Method 3 is implemented against the saved Method 1 matrix so its supervised
# validation cannot alter the cleaning or harmonization used above.
source(file.path(root, "R", "method3_sparse_plsda.R"))
run_method3_sparse_plsda(root)

# Method 4 uses the two questionnaire versions as genuinely separate training
# and external-validation cohorts.
source(file.path(root, "R", "method4_cross_questionnaire.R"))
run_method4_cross_questionnaire(root)

source(file.path(root, "R", "all_foods_descriptive_plot.R"))
run_all_foods_descriptive_plot(root)
