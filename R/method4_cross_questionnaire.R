run_method4_cross_questionnaire <- function(root) {
  source(file.path(root, "R", "figure_theme.R"))
  source(file.path(root, "R", "palettes_and_labels.R"))
  suppressPackageStartupMessages({
    library(mixOmics)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(ggrepel)
    library(pROC)
    library(pheatmap)
    library(patchwork)
  })

  out_dir <- file.path(root, "results", "diet_pca", "method4_cross_questionnaire_validation")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  font_cache <- file.path(tempdir(), "method4_fontconfig")
  dir.create(font_cache, recursive = TRUE, showWarnings = FALSE)
  Sys.setenv(XDG_CACHE_HOME = font_cache)

  master_seed <- 3404001L
  cv_repeats <- as.integer(Sys.getenv("METHOD4_CV_REPEATS", "20"))
  n_permutations <- as.integer(Sys.getenv("METHOD4_PERMUTATIONS", "1000"))
  n_cores <- max(1L, as.integer(Sys.getenv("METHOD4_CORES", "4")))
  folds_n <- 5L
  component_grid <- 1:3
  keepx_grid <- c(3L, 5L, 8L, 10L, 12L, 16L)

  raw_path <- file.path(root, "data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
  version_path <- file.path(
    root, "results", "diet_pca", "shared_audit",
    "shared_method1_method2_survey_version_classification.csv"
  )
  if (!file.exists(raw_path) || !file.exists(version_path)) {
    stop("Method 4 requires the raw NMR CSV and the saved questionnaire-version classification.")
  }
  raw <- read.csv(raw_path, check.names = FALSE, colClasses = "character", na.strings = NULL)
  version_table <- read.csv(version_path, check.names = FALSE)
  raw <- raw |> left_join(version_table |> dplyr::select(Unique.ID, Survey_version), by = "Unique.ID")
  raw$Lifestyle <- case_when(
    raw$MW_scores_lifestyle %in% c("Pastoralist", "PeriUrban") ~ "Rural",
    raw$MW_scores_lifestyle == "Urban" ~ "Urban",
    TRUE ~ NA_character_
  )

  crosswalk <- tribble(
    ~Food, ~Weekly_source, ~Daily_source,
    "Cabbage", "Cabbage.frequency", "Cabbage.frequency.daily",
    "Chips", "Chips.frequency", "Chips.frequency.daily",
    "Githeri", "Githeri.frequency", "Githeri.frequency.daily",
    "Potatoes", "Potatoes.frequency", "Potatoes.frequency.daily",
    "Rice", "Rice.frequency", "Rice.frequency.daily",
    "Soda", "Soda.frequency", "Soda.frequency.daily",
    "Spinach", "Spinach.frequency", "Spinach.frequency.daily",
    "Sukuma wiki", "Sukuma.wiki.frequency", "Sukuma.wiki.frequency.daily",
    "Tea", "Tea.frequency", "Tea.frequency.daily",
    "Ugali", "Ugali.frequency", "Ugali.frequency.daily",
    "Eggs", "Eggs.frequency", "Eggs.frequency.daily",
    "Onions", "Onions.frequency", "Onions.frequency.daily",
    "Sweets", "Sweets.frequency", "Sweets.frequency.daily",
    "Tomatoes", "Tomatoes.frequency", "Tomatoes.frequency.daily",
    "Meat", "Meat.frequency", "Meat.frequency",
    "Milk", "Milk.frequency", "Milk.frequency"
  )
  stopifnot(all(crosswalk$Weekly_source %in% names(raw)))
  stopifnot(all(crosswalk$Daily_source %in% names(raw)))

  missing_tokens <- c("", "na", "n/a", "nan", "not answered", "other/not answered", "-", "_")
  is_missing <- function(x) tolower(trimws(ifelse(is.na(x), "", x))) %in% missing_tokens
  standardize <- function(x) {
    original <- ifelse(is.na(x), "", x)
    trimmed <- trimws(original)
    lower <- tolower(gsub("[[:space:]]+", " ", trimmed))
    lower <- gsub("–|—", "-", lower)
    missing <- tolower(trimmed) %in% missing_tokens
    pipe <- grepl("\\|", trimmed)
    standardized <- rep(NA_character_, length(x))
    reason <- rep("Unsupported response; excluded.", length(x))
    status <- rep("unstandardized", length(x))
    standardized[missing] <- NA_character_
    reason[missing] <- "Blank or explicit missing-response token."
    status[missing] <- "missing"
    map <- c(
      "never" = "Never", "rarely" = "Rarely",
      "1-2 times per week" = "1–2 Times Per Week",
      "1 - 2 times per week" = "1–2 Times Per Week",
      ">2 times per week" = ">2 Times Per Week",
      "> 2 times per week" = ">2 Times Per Week",
      "everyday" = "Everyday", "every day" = "Everyday",
      "once daily" = "Once Daily",
      "more than once daily" = "More Than Once Daily",
      "weekly" = "1–2 Times Per Week"
    )
    mapped <- unname(map[lower])
    ok <- !missing & !pipe & !is.na(mapped)
    standardized[ok] <- mapped[ok]
    status[ok] <- "standardized"
    reason[ok] <- ifelse(
      trimmed[ok] == mapped[ok], "Already standardized.",
      "Formatting or an explicit Weekly response standardized to the common vocabulary."
    )
    status[pipe] <- "ambiguous"
    reason[pipe] <- "Pipe-delimited conflicting selections; excluded without resolution."
    primary_map <- c(
      "Never" = 0, "Rarely" = 0.5, "1–2 Times Per Week" = 1.5,
      ">2 Times Per Week" = 4, "Everyday" = 7,
      "Once Daily" = 7, "More Than Once Daily" = 14
    )
    primary <- unname(primary_map[standardized])
    coarse <- case_when(
      standardized == "Never" ~ 0,
      standardized %in% c("Rarely", "1–2 Times Per Week", ">2 Times Per Week") ~ 1,
      standardized %in% c("Everyday", "Once Daily") ~ 2,
      standardized == "More Than Once Daily" ~ 3,
      TRUE ~ NA_real_
    )
    coarse_label <- case_when(
      coarse == 0 ~ "Never",
      coarse == 1 ~ "Less than daily",
      coarse == 2 ~ "Once daily or Everyday",
      coarse == 3 ~ "More than once daily",
      TRUE ~ NA_character_
    )
    data.frame(
      Original_response = original, Standardized_response = standardized,
      Primary_weekly_frequency_score = primary,
      Coarse_ordinal_category = coarse_label, Coarse_ordinal_score = coarse,
      Cleaning_status = status, Cleaning_reason = reason,
      stringsAsFactors = FALSE
    )
  }

  original_levels <- function(source, version) {
    vals <- raw[[source]][raw$Survey_version == version]
    vals <- trimws(vals)
    vals <- vals[!is_missing(vals)]
    if (!length(vals)) "None observed" else paste(sort(unique(vals)), collapse = "; ")
  }
  standard_levels <- "Never=0; Rarely=0.5; 1–2 Times Per Week=1.5; >2 Times Per Week=4; Everyday=7; Once Daily=7; More Than Once Daily=14"
  coarse_levels <- "Never=0; Less than daily=1; Once daily or Everyday=2; More than once daily=3"
  crosswalk <- crosswalk |>
    rowwise() |>
    mutate(
      Weekly_original_response_levels = original_levels(
        Weekly_source, "Weekly-frequency questionnaire"
      ),
      Daily_original_response_levels = original_levels(
        Daily_source, "Daily-frequency questionnaire"
      ),
      Standardized_response_levels = paste(
        "Primary:", standard_levels, "| Coarse:", coarse_levels
      ),
      Numeric_coding = paste("Primary:", standard_levels, "| Coarse:", coarse_levels),
      Inclusion_decision = "Included",
      Inclusion_reason = ifelse(
        Food %in% c("Meat", "Milk"),
        paste0(
          "The identical general column ", Weekly_source,
          " was administered in both questionnaire groups with the weekly response scale. ",
          "The overlapping .frequency.daily field was excluded because it is an additional, discordant measure."
        ),
        "Compatible item-specific weekly and daily frequency variables are available."
      )
    ) |>
    ungroup()
  write.csv(
    crosswalk,
    file.path(out_dir, "method4_cross_questionnaire_shared_food_crosswalk.csv"),
    row.names = FALSE
  )

  build_version_data <- function(version_label, source_column) {
    idx <- which(raw$Survey_version == version_label)
    out <- data.frame(
      Unique.ID = raw$Unique.ID[idx],
      Questionnaire_version = version_label,
      Lifestyle = raw$Lifestyle[idx],
      stringsAsFactors = FALSE
    )
    audits <- vector("list", nrow(crosswalk))
    for (j in seq_len(nrow(crosswalk))) {
      food <- crosswalk$Food[j]
      source <- crosswalk[[source_column]][j]
      cl <- standardize(raw[[source]][idx])
      out[[paste0(food, "__primary")]] <- cl$Primary_weekly_frequency_score
      out[[paste0(food, "__coarse")]] <- cl$Coarse_ordinal_score
      audits[[j]] <- data.frame(
        Unique.ID = raw$Unique.ID[idx], Questionnaire_version = version_label,
        Food = food, Source_variable = source, cl, stringsAsFactors = FALSE
      )
    }
    list(data = out, audit = bind_rows(audits))
  }
  weekly_built <- build_version_data("Weekly-frequency questionnaire", "Weekly_source")
  daily_built <- build_version_data("Daily-frequency questionnaire", "Daily_source")
  cleaning_audit <- bind_rows(weekly_built$audit, daily_built$audit)
  write.csv(
    cleaning_audit,
    file.path(out_dir, "method4_cross_questionnaire_complete_cleaning_response_mapping_audit.csv"),
    row.names = FALSE, na = ""
  )
  cleaning_dictionary <- cleaning_audit |>
    count(
      Questionnaire_version, Food, Source_variable, Original_response,
      Standardized_response, Primary_weekly_frequency_score,
      Coarse_ordinal_category, Coarse_ordinal_score,
      Cleaning_status, Cleaning_reason,
      name = "N", .drop = FALSE
    )
  write.csv(
    cleaning_dictionary,
    file.path(out_dir, "method4_cross_questionnaire_response_mapping_dictionary.csv"),
    row.names = FALSE, na = ""
  )

  foods <- crosswalk$Food
  missingness <- bind_rows(lapply(c("primary", "coarse"), function(approach) {
    bind_rows(lapply(list(Weekly = weekly_built$data, Daily = daily_built$data), function(dat) {
      version <- unique(dat$Questionnaire_version)
      bind_rows(lapply(foods, function(food) {
        x <- dat[[paste0(food, "__", approach)]]
        data.frame(
          Scoring_approach = approach, Questionnaire_version = version,
          Food = food, Total_N = length(x), Non_missing_N = sum(!is.na(x)),
          Missing_N = sum(is.na(x)), Missing_percent = mean(is.na(x)) * 100
        )
      }))
    }))
  }))

  select_complete_panel <- function(weekly, daily, approach) {
    retained <- foods
    history <- list()
    step <- 0L
    complete_counts <- function(panel) c(
      Weekly = sum(complete.cases(weekly[paste0(panel, "__", approach)])),
      Daily = sum(complete.cases(daily[paste0(panel, "__", approach)]))
    )
    counts <- complete_counts(retained)
    while (min(counts) < 1000 && length(retained) > 3) {
      removable <- setdiff(retained, c("Meat", "Milk"))
      candidates <- lapply(removable, function(food) {
        c(food = food, complete_counts(setdiff(retained, food)))
      })
      score <- vapply(candidates, function(z) min(as.numeric(z[c("Weekly", "Daily")])), numeric(1))
      remove_food <- candidates[[which.max(score)]]["food"]
      retained <- setdiff(retained, remove_food)
      counts <- complete_counts(retained)
      step <- step + 1L
      history[[step]] <- data.frame(
        Scoring_approach = approach, Removal_step = step,
        Removed_food = remove_food, Weekly_complete_N = counts["Weekly"],
        Daily_complete_N = counts["Daily"]
      )
    }
    list(retained = retained, counts = counts, history = bind_rows(history))
  }
  primary_panel <- select_complete_panel(weekly_built$data, daily_built$data, "primary")
  coarse_panel <- select_complete_panel(weekly_built$data, daily_built$data, "coarse")
  if (min(primary_panel$counts) < 1000 || min(coarse_panel$counts) < 1000) {
    stop("Method 4 could not retain at least 1,000 complete participants per questionnaire.")
  }
  panel_history <- bind_rows(primary_panel$history, coarse_panel$history)
  write.csv(
    panel_history,
    file.path(out_dir, "method4_cross_questionnaire_panel_coverage_pruning.csv"),
    row.names = FALSE
  )

  meat_milk_loss <- bind_rows(lapply(c("primary", "coarse"), function(approach) {
    panel <- if (approach == "primary") primary_panel$retained else coarse_panel$retained
    bind_rows(lapply(c("Meat", "Milk"), function(food) {
      full_weekly <- sum(complete.cases(weekly_built$data[paste0(panel, "__", approach)]))
      full_daily <- sum(complete.cases(daily_built$data[paste0(panel, "__", approach)]))
      reduced <- setdiff(panel, food)
      no_weekly <- sum(complete.cases(weekly_built$data[paste0(reduced, "__", approach)]))
      no_daily <- sum(complete.cases(daily_built$data[paste0(reduced, "__", approach)]))
      data.frame(
        Scoring_approach = approach, Food = food,
        Complete_N_with_food_weekly = full_weekly,
        Complete_N_without_food_weekly = no_weekly,
        N_lost_by_retaining_food_weekly = no_weekly - full_weekly,
        Complete_N_with_food_daily = full_daily,
        Complete_N_without_food_daily = no_daily,
        N_lost_by_retaining_food_daily = no_daily - full_daily
      )
    }))
  }))
  write.csv(
    meat_milk_loss,
    file.path(out_dir, "method4_cross_questionnaire_meat_milk_sample_retention.csv"),
    row.names = FALSE
  )
  missingness <- missingness |>
    mutate(
      Retained_primary_panel = Food %in% primary_panel$retained,
      Retained_coarse_panel = Food %in% coarse_panel$retained
    )
  write.csv(
    missingness,
    file.path(out_dir, "method4_cross_questionnaire_missingness_by_food_version.csv"),
    row.names = FALSE
  )

  mappings <- data.frame(
    Standardized_response = c(
      "Never", "Rarely", "1–2 Times Per Week", ">2 Times Per Week",
      "Everyday", "Once Daily", "More Than Once Daily"
    ),
    Primary_score = c(0, 0.5, 1.5, 4, 7, 7, 14),
    Coarse_category = c(
      "Never", "Less than daily", "Less than daily", "Less than daily",
      "Once daily or Everyday", "Once daily or Everyday", "More than once daily"
    ),
    Coarse_score = c(0, 1, 1, 1, 2, 2, 3)
  )
  write.csv(
    mappings,
    file.path(out_dir, "method4_cross_questionnaire_response_scale_mappings.csv"),
    row.names = FALSE
  )

  preflight <- bind_rows(lapply(c("primary", "coarse"), function(approach) {
    panel <- if (approach == "primary") primary_panel$retained else coarse_panel$retained
    bind_rows(lapply(list(Weekly = weekly_built$data, Daily = daily_built$data), function(dat) {
      complete <- complete.cases(dat[paste0(panel, "__", approach)])
      data.frame(
        Scoring_approach = approach,
        Questionnaire_version = unique(dat$Questionnaire_version),
        Shared_foods = paste(panel, collapse = "; "),
        Number_of_shared_foods = length(panel),
        Meat_included = "Meat" %in% panel, Milk_included = "Milk" %in% panel,
        Complete_case_N = sum(complete),
        Rural_N = sum(complete & dat$Lifestyle == "Rural", na.rm = TRUE),
        Urban_N = sum(complete & dat$Lifestyle == "Urban", na.rm = TRUE),
        Missing_lifestyle_N = sum(complete & is.na(dat$Lifestyle))
      )
    }))
  }))
  write.csv(
    preflight,
    file.path(out_dir, "method4_cross_questionnaire_pre_model_validation.csv"),
    row.names = FALSE
  )
  message("Method 4 pre-model validation")
  message("Exact shared foods: ", paste(primary_panel$retained, collapse = "; "))
  message("Meat included: ", "Meat" %in% primary_panel$retained,
          "; Milk included: ", "Milk" %in% primary_panel$retained)
  print(preflight)

  smd_stats <- function(x, group) {
    ok <- !is.na(x) & !is.na(group)
    x <- x[ok]
    group <- factor(group[ok], levels = c("Rural", "Urban"))
    xr <- x[group == "Rural"]
    xu <- x[group == "Urban"]
    nr <- length(xr)
    nu <- length(xu)
    pooled <- sqrt(((nr - 1) * var(xr) + (nu - 1) * var(xu)) / (nr + nu - 2))
    d <- ifelse(is.finite(pooled) && pooled > 0, (mean(xu) - mean(xr)) / pooled, NA_real_)
    se <- sqrt((nr + nu) / (nr * nu) + d^2 / (2 * (nr + nu - 2)))
    tt <- tryCatch(t.test(xu, xr), error = function(e) NULL)
    c(
      Rural_N = nr, Urban_N = nu, Rural_mean = mean(xr), Urban_mean = mean(xu),
      Rural_median = median(xr), Urban_median = median(xu),
      Standardized_mean_difference_Urban_minus_Rural = d,
      CI_low = d - 1.96 * se, CI_high = d + 1.96 * se,
      Raw_p_value = if (is.null(tt)) NA_real_ else tt$p.value
    )
  }
  univariate <- bind_rows(lapply(c("primary", "coarse"), function(approach) {
    bind_rows(lapply(list(Weekly = weekly_built$data, Daily = daily_built$data), function(dat) {
      bind_rows(lapply(foods, function(food) {
        stats <- smd_stats(dat[[paste0(food, "__", approach)]], dat$Lifestyle)
        data.frame(
          Scoring_approach = approach,
          Questionnaire_version = unique(dat$Questionnaire_version),
          Food = food, t(stats), check.names = FALSE
        )
      }))
    }))
  })) |>
    group_by(Scoring_approach, Questionnaire_version) |>
    mutate(BH_FDR_p_value = p.adjust(Raw_p_value, method = "BH")) |>
    ungroup() |>
    mutate(
      Direction = case_when(
        Standardized_mean_difference_Urban_minus_Rural > 0 ~ "Urban",
        Standardized_mean_difference_Urban_minus_Rural < 0 ~ "Rural",
        TRUE ~ "No difference"
      )
    )
  direction_agreement <- univariate |>
    dplyr::select(Scoring_approach, Questionnaire_version, Food, Direction) |>
    pivot_wider(names_from = Questionnaire_version, values_from = Direction) |>
    mutate(
      Direction_agrees_across_questionnaires =
        .data[["Weekly-frequency questionnaire"]] ==
        .data[["Daily-frequency questionnaire"]]
    )
  univariate <- univariate |>
    left_join(
      direction_agreement |>
        dplyr::select(Scoring_approach, Food, Direction_agrees_across_questionnaires),
      by = c("Scoring_approach", "Food")
    )
  write.csv(
    univariate,
    file.path(out_dir, "method4_cross_questionnaire_food_level_replication.csv"),
    row.names = FALSE
  )

  make_folds <- function(y, k, seed) {
    set.seed(seed)
    folds <- integer(length(y))
    for (level in levels(y)) {
      idx <- sample(which(y == level))
      folds[idx] <- rep(seq_len(k), length.out = length(idx))
    }
    folds
  }
  scale_training <- function(x) {
    means <- colMeans(x)
    sds <- apply(x, 2, sd)
    sds[!is.finite(sds) | sds == 0] <- 1
    list(x = sweep(sweep(x, 2, means, "-"), 2, sds, "/"), mean = means, sd = sds)
  }
  apply_scaling <- function(x, means, sds) sweep(sweep(x, 2, means, "-"), 2, sds, "/")
  fit_model <- function(x, y, ncomp, keepx) suppressWarnings(
    mixOmics::splsda(
      x, y, ncomp = ncomp, keepX = rep(keepx, ncomp),
      scale = FALSE, near.zero.var = TRUE
    )
  )
  metrics <- function(actual, predicted) {
    actual <- factor(actual, levels = c("Rural", "Urban"))
    predicted <- factor(predicted, levels = c("Rural", "Urban"))
    tab <- table(Actual = actual, Predicted = predicted)
    rs <- tab["Rural", "Rural"] / sum(tab["Rural", ])
    us <- tab["Urban", "Urban"] / sum(tab["Urban", ])
    c(
      Accuracy = sum(diag(tab)) / sum(tab),
      Balanced_accuracy = mean(c(rs, us)),
      Rural_sensitivity = rs, Rural_specificity = us,
      Urban_sensitivity = us, Urban_specificity = rs,
      Rural_error_rate = 1 - rs, Urban_error_rate = 1 - us
    )
  }

  run_transport <- function(train_data, test_data, panel, approach, direction_name, seed) {
    keep_grid_local <- keepx_grid[keepx_grid <= length(panel)]
    cols <- paste0(panel, "__", approach)
    train_ok <- complete.cases(train_data[cols]) & !is.na(train_data$Lifestyle)
    test_ok <- complete.cases(test_data[cols]) & !is.na(test_data$Lifestyle)
    train <- train_data[train_ok, , drop = FALSE]
    test <- test_data[test_ok, , drop = FALSE]
    x_train <- as.matrix(train[cols])
    x_test <- as.matrix(test[cols])
    colnames(x_train) <- colnames(x_test) <- panel
    y_train <- factor(train$Lifestyle, levels = c("Rural", "Urban"))
    y_test <- factor(test$Lifestyle, levels = c("Rural", "Urban"))

    fold_records <- list()
    tuning_records <- list()
    rec <- 0L
    fold_counter <- 0L
    cv_seeds <- seed + seq_len(cv_repeats) * 1000L
    for (repeat_id in seq_len(cv_repeats)) {
      folds <- make_folds(y_train, folds_n, cv_seeds[repeat_id])
      for (fold_id in seq_len(folds_n)) {
        fold_counter <- fold_counter + 1L
        valid_idx <- which(folds == fold_id)
        fit_idx <- setdiff(seq_len(nrow(x_train)), valid_idx)
        scaled <- scale_training(x_train[fit_idx, , drop = FALSE])
        valid_scaled <- apply_scaling(x_train[valid_idx, , drop = FALSE], scaled$mean, scaled$sd)
        for (keepx in keep_grid_local) {
          fit <- fit_model(scaled$x, droplevels(y_train[fit_idx]), max(component_grid), keepx)
          pred <- predict(fit, valid_scaled, dist = "max.dist")
          for (ncomp in component_grid) {
            met <- metrics(y_train[valid_idx], pred$class$max.dist[, ncomp])
            rec <- rec + 1L
            tuning_records[[rec]] <- data.frame(
              Scoring_approach = approach, Direction = direction_name,
              CV_repeat = repeat_id, CV_fold = fold_id,
              N_components = ncomp, KeepX = keepx,
              Balanced_error_rate = 1 - met["Balanced_accuracy"]
            )
          }
        }
        fold_records[[fold_counter]] <- data.frame(
          Scoring_approach = approach, Direction = direction_name,
          Unique.ID = train$Unique.ID, CV_repeat = repeat_id,
          Fold_assignment = folds, Held_out_in_fold = seq_len(nrow(train)) %in% valid_idx,
          Lifestyle = y_train
        )
      }
    }
    tuning_detail <- bind_rows(tuning_records)
    tuning_summary <- tuning_detail |>
      group_by(Scoring_approach, Direction, N_components, KeepX) |>
      summarise(
        Mean_BER = mean(Balanced_error_rate),
        SD_BER = sd(Balanced_error_rate),
        SE_BER = SD_BER / sqrt(n()), .groups = "drop"
      )
    best <- tuning_summary |> arrange(Mean_BER, N_components, KeepX) |> slice(1)
    chosen <- tuning_summary |>
      filter(Mean_BER <= best$Mean_BER + best$SE_BER) |>
      arrange(N_components, KeepX) |> slice(1)
    tuning_summary <- tuning_summary |>
      mutate(
        Best_mean_BER = best$Mean_BER,
        One_SE_threshold = best$Mean_BER + best$SE_BER,
        Eligible_one_SE = Mean_BER <= best$Mean_BER + best$SE_BER,
        Selected_model = N_components == chosen$N_components & KeepX == chosen$KeepX
      )

    stability_parts <- list()
    oof_parts <- list()
    counter <- 0L
    for (repeat_id in seq_len(cv_repeats)) {
      folds <- make_folds(y_train, folds_n, cv_seeds[repeat_id])
      for (fold_id in seq_len(folds_n)) {
        valid_idx <- which(folds == fold_id)
        fit_idx <- setdiff(seq_len(nrow(x_train)), valid_idx)
        scaled <- scale_training(x_train[fit_idx, , drop = FALSE])
        valid_scaled <- apply_scaling(x_train[valid_idx, , drop = FALSE], scaled$mean, scaled$sd)
        fit <- fit_model(
          scaled$x, droplevels(y_train[fit_idx]),
          chosen$N_components, chosen$KeepX
        )
        pred <- predict(fit, valid_scaled, dist = "max.dist")
        decision <- pred$predict[, "Urban", chosen$N_components] -
          pred$predict[, "Rural", chosen$N_components]
        oof_parts[[length(oof_parts) + 1L]] <- data.frame(
          Scoring_approach = approach, Direction = direction_name,
          Unique.ID = train$Unique.ID[valid_idx],
          CV_repeat = repeat_id, CV_fold = fold_id,
          Actual_lifestyle = y_train[valid_idx],
          Predicted_lifestyle = pred$class$max.dist[, chosen$N_components],
          Decision_score = decision
        )
        loadings <- fit$loadings$X
        for (component in seq_len(ncol(loadings))) {
          orient <- suppressWarnings(cor(
            fit$variates$X[, component],
            as.numeric(y_train[fit_idx] == "Urban")
          ))
          mult <- ifelse(is.na(orient) || orient >= 0, 1, -1)
          counter <- counter + 1L
          stability_parts[[counter]] <- data.frame(
            Scoring_approach = approach, Direction = direction_name,
            CV_repeat = repeat_id, CV_fold = fold_id, Component = component,
            Food = rownames(loadings), Signed_loading = loadings[, component] * mult,
            Selected = abs(loadings[, component]) > 1e-12
          )
        }
      }
    }
    stability_raw <- bind_rows(stability_parts)
    selected_any <- stability_raw |> filter(Selected) |> distinct(CV_repeat, CV_fold, Food)
    stability <- selected_any |>
      count(Food, name = "Runs_selected") |>
      right_join(data.frame(Food = panel), by = "Food") |>
      mutate(
        Runs_selected = replace_na(Runs_selected, 0L),
        Selection_frequency = Runs_selected / (cv_repeats * folds_n)
      ) |>
      left_join(
        stability_raw |> filter(Selected) |> group_by(Food) |>
          summarise(
            Mean_signed_loading = mean(Signed_loading),
            Loading_SD = sd(Signed_loading),
            Components_selected = paste(sort(unique(Component)), collapse = ";"),
            .groups = "drop"
          ),
        by = "Food"
      ) |>
      mutate(
        Scoring_approach = approach,
        Direction = direction_name,
        Mean_signed_loading = replace_na(Mean_signed_loading, 0),
        Loading_SD = replace_na(Loading_SD, 0),
        Components_selected = replace_na(Components_selected, "Not selected"),
        Stable_70_percent = Selection_frequency >= 0.70,
        Loading_direction = case_when(
          Mean_signed_loading > 0 ~ "Urban",
          Mean_signed_loading < 0 ~ "Rural",
          TRUE ~ "No direction"
        )
      )

    scaled_full <- scale_training(x_train)
    test_scaled <- apply_scaling(x_test, scaled_full$mean, scaled_full$sd)
    final_fit <- fit_model(
      scaled_full$x, y_train, chosen$N_components, chosen$KeepX
    )
    external_pred <- predict(final_fit, test_scaled, dist = "max.dist")
    external_class <- external_pred$class$max.dist[, chosen$N_components]
    external_decision <- external_pred$predict[, "Urban", chosen$N_components] -
      external_pred$predict[, "Rural", chosen$N_components]
    external_metrics <- metrics(y_test, external_class)
    auc <- as.numeric(pROC::auc(pROC::roc(
      y_test, external_decision, levels = c("Rural", "Urban"),
      direction = "<", quiet = TRUE
    )))

    oof <- bind_rows(oof_parts)
    oof_consensus <- oof |>
      group_by(Unique.ID, Actual_lifestyle) |>
      summarise(Mean_decision_score = mean(Decision_score), .groups = "drop")
    calibration <- glm(
      I(Actual_lifestyle == "Urban") ~ Mean_decision_score,
      data = oof_consensus, family = binomial()
    )
    external_probability <- predict(
      calibration,
      newdata = data.frame(Mean_decision_score = external_decision),
      type = "response"
    )
    external_predictions <- data.frame(
      Scoring_approach = approach, Direction = direction_name,
      Unique.ID = test$Unique.ID, Questionnaire_version = test$Questionnaire_version,
      Actual_lifestyle = y_test, Predicted_lifestyle = external_class,
      Predicted_probability_Urban = external_probability,
      Urban_minus_Rural_decision_score = external_decision,
      External_component_1 = external_pred$variates[, 1],
      External_component_2 = if (chosen$N_components >= 2) external_pred$variates[, 2] else NA_real_
    )
    confusion <- as.data.frame(table(
      Actual_lifestyle = y_test,
      Predicted_lifestyle = factor(external_class, levels = c("Rural", "Urban"))
    )) |>
      group_by(Actual_lifestyle) |>
      mutate(Row_total = sum(Freq), Row_percent = 100 * Freq / Row_total) |>
      ungroup() |>
      mutate(Scoring_approach = approach, Direction = direction_name, .before = 1)

    final_loadings <- final_fit$loadings$X
    oriented_loadings <- lapply(seq_len(ncol(final_loadings)), function(component) {
      orient <- suppressWarnings(cor(
        final_fit$variates$X[, component],
        as.numeric(y_train == "Urban")
      ))
      mult <- ifelse(is.na(orient) || orient >= 0, 1, -1)
      data.frame(
        Scoring_approach = approach, Direction = direction_name,
        Food = rownames(final_loadings), Component = component,
        Signed_loading_toward_Urban = final_loadings[, component] * mult,
        Selected = abs(final_loadings[, component]) > 1e-12
      )
    }) |> bind_rows()

    perm_seed <- seed + 900000L
    set.seed(perm_seed)
    perm_seeds <- sample.int(.Machine$integer.max, n_permutations)
    # mixOmics' sparse iteration is not fork-safe on all macOS builds, so
    # permutations run sequentially for numerical stability and reproducibility.
    perm_values <- unlist(lapply(
      seq_len(n_permutations),
      function(i) {
        set.seed(perm_seeds[i])
        perm_y <- factor(sample(as.character(y_train)), levels = c("Rural", "Urban"))
        fit <- fit_model(
          scaled_full$x, perm_y, chosen$N_components, chosen$KeepX
        )
        pred <- predict(fit, test_scaled, dist = "max.dist")
        unname(metrics(y_test, pred$class$max.dist[, chosen$N_components])["Balanced_accuracy"])
      }
    ))
    observed_ba <- unname(external_metrics["Balanced_accuracy"])
    perm_p <- (1 + sum(perm_values >= observed_ba)) / (n_permutations + 1)
    permutation <- data.frame(
      Scoring_approach = approach, Direction = direction_name,
      Permutation = seq_len(n_permutations), Seed = perm_seeds,
      Permuted_external_balanced_accuracy = perm_values,
      Observed_external_balanced_accuracy = observed_ba,
      Empirical_p_value = perm_p
    )
    performance <- data.frame(
      Scoring_approach = approach, Direction = direction_name,
      Training_questionnaire = unique(train$Questionnaire_version),
      External_test_questionnaire = unique(test$Questionnaire_version),
      Training_N = nrow(train), Test_N = nrow(test),
      Candidate_foods = length(panel),
      Test_Rural_N = sum(y_test == "Rural"), Test_Urban_N = sum(y_test == "Urban"),
      N_components = chosen$N_components, KeepX = chosen$KeepX,
      Accuracy = external_metrics["Accuracy"],
      Balanced_accuracy = external_metrics["Balanced_accuracy"],
      Rural_sensitivity = external_metrics["Rural_sensitivity"],
      Rural_specificity = external_metrics["Rural_specificity"],
      Urban_sensitivity = external_metrics["Urban_sensitivity"],
      Urban_specificity = external_metrics["Urban_specificity"],
      ROC_AUC = auc, Empirical_permutation_p_value = perm_p
    )
    preprocessing <- data.frame(
      Scoring_approach = approach, Direction = direction_name,
      Food = panel, Training_mean = scaled_full$mean,
      Training_SD = scaled_full$sd
    )
    list(
      tuning = tuning_summary, tuning_detail = tuning_detail,
      folds = bind_rows(fold_records), oof = oof,
      stability = stability, stability_raw = stability_raw,
      predictions = external_predictions, confusion = confusion,
      loadings = oriented_loadings, permutation = permutation,
      performance = performance, preprocessing = preprocessing,
      chosen = chosen, final_model = final_fit,
      probability_calibration_model = calibration,
      candidate_panel = panel
    )
  }

  analyses <- list()
  for (approach in c("primary", "coarse")) {
    panel <- if (approach == "primary") primary_panel$retained else coarse_panel$retained
    message("Method 4 ", approach, ": weekly training → daily external test.")
    analyses[[paste0(approach, "_weekly_to_daily")]] <- run_transport(
      weekly_built$data, daily_built$data, panel, approach,
      "Weekly_to_Daily", master_seed + ifelse(approach == "primary", 10000L, 30000L)
    )
    message("Method 4 ", approach, ": daily training → weekly external test.")
    analyses[[paste0(approach, "_daily_to_weekly")]] <- run_transport(
      daily_built$data, weekly_built$data, panel, approach,
      "Daily_to_Weekly", master_seed + ifelse(approach == "primary", 20000L, 40000L)
    )
  }
  for (analysis_name in names(analyses)) {
    saveRDS(
      list(
        model = analyses[[analysis_name]]$final_model,
        probability_calibration_model =
          analyses[[analysis_name]]$probability_calibration_model,
        preprocessing = analyses[[analysis_name]]$preprocessing,
        candidate_panel = analyses[[analysis_name]]$candidate_panel,
        selected_hyperparameters = analyses[[analysis_name]]$chosen
      ),
      file.path(
        out_dir,
        paste0("method4_cross_questionnaire_", analysis_name, "_locked_model.rds")
      )
    )
  }

  combine <- function(name) bind_rows(lapply(analyses, `[[`, name))
  output_tables <- list(
    tuning_grid_results = combine("tuning"),
    internal_cv_fold_assignments = combine("folds"),
    internal_cv_predictions = combine("oof"),
    external_test_predictions = combine("predictions"),
    external_test_performance = combine("performance"),
    external_test_confusion_matrices = combine("confusion"),
    food_selection_stability = combine("stability"),
    resampled_loadings = combine("stability_raw"),
    final_model_loadings = combine("loadings"),
    training_preprocessing_parameters = combine("preprocessing"),
    permutation_results = combine("permutation")
  )
  for (name in names(output_tables)) {
    write.csv(
      output_tables[[name]],
      file.path(out_dir, paste0("method4_cross_questionnaire_", name, ".csv")),
      row.names = FALSE, na = ""
    )
  }

  performance <- output_tables$external_test_performance
  primary_performance <- performance |> filter(Scoring_approach == "primary")
  stability_wide <- output_tables$food_selection_stability |>
    dplyr::select(
      Scoring_approach, Direction, Food, Selection_frequency,
      Mean_signed_loading, Loading_direction, Stable_70_percent
    ) |>
    pivot_wider(
      names_from = Direction,
      values_from = c(
        Selection_frequency, Mean_signed_loading,
        Loading_direction, Stable_70_percent
      )
    )
  univ_agree <- direction_agreement |>
    rename(Univariate_direction_agrees = Direction_agrees_across_questionnaires)
  agreement <- stability_wide |>
    left_join(univ_agree, by = c("Scoring_approach", "Food")) |>
    mutate(
      Loading_directions_agree =
        Loading_direction_Weekly_to_Daily == Loading_direction_Daily_to_Weekly,
      Stable_in_both_models =
        Stable_70_percent_Weekly_to_Daily & Stable_70_percent_Daily_to_Weekly
    )
  write.csv(
    agreement,
    file.path(out_dir, "method4_cross_questionnaire_food_stability_direction_agreement.csv"),
    row.names = FALSE
  )

  seeds <- bind_rows(lapply(analyses, function(x) {
    x$permutation |> dplyr::select(Scoring_approach, Direction, Permutation, Seed)
  }))
  write.csv(
    seeds,
    file.path(out_dir, "method4_cross_questionnaire_random_seeds.csv"),
    row.names = FALSE
  )

  colors <- LIFESTYLE_COLORS
  base_theme <- theme_publication()
  save_both <- function(plot, filename, width, height) {
    path <- file.path(out_dir, filename)
    save_publication_plot(
      plot, path, size = "standard_single",
      width = width, height = height, dpi = 400
    )
  }
  questionnaire_direction_label <- function(direction) {
    dplyr::recode(
      direction,
      Weekly_to_Daily =
        "Trained on weekly-frequency questions\nEvaluated on daily-frequency questions",
      Daily_to_Weekly =
        "Trained on daily-frequency questions\nEvaluated on weekly-frequency questions"
    )
  }

  availability <- missingness |>
    filter(Scoring_approach == "primary") |>
    mutate(
      Version_short = ifelse(
        grepl("^Weekly", Questionnaire_version), "Weekly questionnaire", "Daily questionnaire"
      ),
      Food = factor(Food, levels = rev(foods))
    )
  p_avail <- ggplot(availability, aes(Version_short, Food, fill = Non_missing_N / Total_N)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%d\n%.1f%%", Non_missing_N, 100 * Non_missing_N / Total_N)), size = 2.7) +
    scale_fill_gradient(low = "#F3F6F8", high = "#416A8A", labels = scales::percent) +
    labs(
      title = "Shared-food crosswalk and response availability",
      subtitle = "Meat and Milk use the same general-frequency column in both questionnaire groups",
      x = NULL, y = NULL, fill = "Available"
    ) + base_theme
  save_both(
    p_avail, "method4_cross_questionnaire_shared_food_crosswalk_availability.png",
    8.2, 8.0
  )

  forest <- univariate |>
    filter(Scoring_approach == "primary") |>
    mutate(
      Version = ifelse(grepl("^Weekly", Questionnaire_version), "Weekly", "Daily"),
      Highlight = Food %in% c("Meat", "Milk"),
      Food = factor(Food, levels = rev(foods))
    )
  p_forest <- ggplot(
    forest,
    aes(Standardized_mean_difference_Urban_minus_Rural, Food, color = Version)
  ) +
    geom_vline(xintercept = 0, color = "#777777", linetype = "dashed") +
    geom_errorbar(
      aes(xmin = CI_low, xmax = CI_high),
      orientation = "y", width = 0.18, position = position_dodge(width = 0.45)
    ) +
    geom_point(aes(shape = Highlight), size = 2.7, position = position_dodge(width = 0.45)) +
    scale_color_manual(values = c(Weekly = "#416A8A", Daily = "#C97B43")) +
    scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16), labels = c(`TRUE` = "Meat/Milk", `FALSE` = "Other food")) +
    labs(
      title = "Food-level Rural–Urban replication across questionnaires",
      x = "Standardized mean difference (Urban minus Rural)", y = NULL,
      color = "Questionnaire", shape = NULL
    ) + base_theme
  save_both(
    p_forest, "method4_cross_questionnaire_food_level_replication_forest_plot.png",
    9.0, 8.2
  )

  make_projection <- function(result, direction_label) {
    pred <- result$predictions
    perf <- result$performance[1, ]
    subtitle <- sprintf(
      paste0(
        "Cross-questionnaire sPLS-DA: trained using %s-frequency questions and externally evaluated using %s-frequency questions; ",
        "%d shared foods; test N = %d; balanced accuracy = %.3f; AUC = %.3f."
      ),
      ifelse(direction_label == "Weekly_to_Daily", "weekly", "daily"),
      ifelse(direction_label == "Weekly_to_Daily", "daily", "weekly"),
      perf$Candidate_foods, perf$Test_N, perf$Balanced_accuracy, perf$ROC_AUC
    )
    y_value <- if (all(is.na(pred$External_component_2))) {
      pred$Urban_minus_Rural_decision_score
    } else {
      pred$External_component_2
    }
    y_label <- if (all(is.na(pred$External_component_2))) {
      "External Urban-minus-Rural decision score"
    } else {
      "External-test sPLS-DA component 2"
    }
    plot_data <- pred |> mutate(Plot_y = y_value)
    ggplot(
      plot_data,
      aes(External_component_1, Plot_y, color = Actual_lifestyle)
    ) +
      geom_point(alpha = 0.62, size = 1.7) +
      stat_ellipse(level = 0.95, linewidth = 0.75) +
      scale_color_manual(values = colors) +
      labs(
        title = ifelse(
          direction_label == "Weekly_to_Daily",
          "Model trained on weekly-frequency questions",
          "Model trained on daily-frequency questions"
        ),
        subtitle = stringr::str_wrap(subtitle, 95),
        x = "External-test sPLS-DA component 1", y = y_label,
        color = "Observed lifestyle",
        caption = "External-test projection; test outcomes were not used for tuning, selection, scaling, or model fitting."
      ) + base_theme
  }
  p_wd <- make_projection(analyses$primary_weekly_to_daily, "Weekly_to_Daily")
  p_dw <- make_projection(analyses$primary_daily_to_weekly, "Daily_to_Weekly")
  save_both(
    p_wd, "method4_cross_questionnaire_weekly_trained_daily_external_projection.png",
    9.0, 7.2
  )
  save_both(
    p_dw, "method4_cross_questionnaire_daily_trained_weekly_external_projection.png",
    9.0, 7.2
  )

  confusion_plot <- output_tables$external_test_confusion_matrices |>
    filter(Scoring_approach == "primary") |>
    mutate(
      Direction_label = recode(
        Direction,
        Weekly_to_Daily =
          "Trained on weekly-frequency questions\nEvaluated on daily-frequency questions",
        Daily_to_Weekly =
          "Trained on daily-frequency questions\nEvaluated on weekly-frequency questions"
      )
    )
  p_conf <- ggplot(
    confusion_plot,
    aes(Predicted_lifestyle, Actual_lifestyle, fill = Row_percent)
  ) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = sprintf("%d\n(%.1f%%)", Freq, Row_percent)), size = 4) +
    facet_wrap(~Direction_label) +
    scale_fill_gradient(low = "#F3F6F8", high = "#416A8A", limits = c(0, 100)) +
    coord_equal() +
    labs(
      title = "External-test confusion matrices",
      x = "Predicted lifestyle", y = "Observed lifestyle", fill = "Row %"
    ) + base_theme
  save_both(
    p_conf, "method4_cross_questionnaire_external_confusion_matrices.png",
    9.2, 5.8
  )

  stability_plot <- output_tables$food_selection_stability |>
    filter(Scoring_approach == "primary") |>
    mutate(
      Direction_label = recode(
        Direction,
        Weekly_to_Daily = "Model trained on weekly-frequency questions",
        Daily_to_Weekly = "Model trained on daily-frequency questions"
      ),
      Food = factor(Food, levels = rev(foods))
    )
  p_stab <- ggplot(
    stability_plot,
    aes(Selection_frequency, Food, color = Direction_label)
  ) +
    geom_vline(xintercept = 0.70, color = "#B2182B", linetype = "dashed") +
    geom_point(size = 2.7, position = position_dodge(width = 0.4)) +
    scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
    scale_color_manual(values = c(
      `Model trained on weekly-frequency questions` = "#416A8A",
      `Model trained on daily-frequency questions` = "#C97B43"
    )) +
    labs(
      title = "Food-selection stability across questionnaire-specific training models",
      subtitle = "Dashed line marks the 70% stability threshold",
      x = "Selection frequency", y = NULL, color = "Training model"
    ) + base_theme
  save_both(
    p_stab, "method4_cross_questionnaire_food_selection_stability_comparison.png",
    9.0, 7.6
  )

  # Simple, questionnaire-explicit stable-food plots. These mirror the Method 3
  # presentation while keeping training and external-evaluation samples unambiguous.
  stable_plot_specs <- tidyr::crossing(
    Scoring_approach = c("primary", "coarse"),
    Direction = c("Weekly_to_Daily", "Daily_to_Weekly")
  )
  for (plot_index in seq_len(nrow(stable_plot_specs))) {
    plot_approach <- stable_plot_specs$Scoring_approach[[plot_index]]
    plot_direction <- stable_plot_specs$Direction[[plot_index]]
    stable_foods <- output_tables$food_selection_stability |>
      filter(
        Scoring_approach == plot_approach,
        Direction == plot_direction,
        Selection_frequency >= 0.70
      ) |>
      mutate(
        Food = forcats::fct_reorder(Food, Mean_signed_loading),
        Loading_direction = factor(
          Loading_direction, levels = c("Rural", "Urban")
        )
      )
    training_word <- ifelse(
      plot_direction == "Weekly_to_Daily", "weekly", "daily"
    )
    evaluation_word <- ifelse(
      plot_direction == "Weekly_to_Daily", "daily", "weekly"
    )
    approach_label <- ifelse(
      plot_approach == "primary",
      "Approximate weekly-frequency scoring",
      "Coarse ordinal scoring"
    )
    p_simple <- ggplot(
      stable_foods,
      aes(
        Mean_signed_loading, Food,
        fill = Loading_direction, alpha = Selection_frequency
      )
    ) +
      geom_vline(xintercept = 0, color = "#777777", linewidth = 0.55) +
      geom_col(width = 0.72) +
      geom_text(
        aes(
          label = scales::percent(Selection_frequency, accuracy = 1),
          hjust = ifelse(Mean_signed_loading >= 0, -0.15, 1.15)
        ),
        alpha = 1, size = 3.4
      ) +
      scale_fill_manual(values = colors) +
      scale_alpha_continuous(range = c(0.70, 1), limits = c(0.70, 1)) +
      scale_x_continuous(expand = expansion(mult = c(0.14, 0.14))) +
      labs(
        title = paste0(
          "Stable foods from ", training_word, "-frequency questions"
        ),
        subtitle = stringr::str_wrap(
          paste0(
            approach_label, ". Model trained using ", training_word,
            "-frequency questions and evaluated, without refitting, using ",
            evaluation_word, "-frequency questions. ",
            "Only foods selected in at least 70% of internal resampling runs are shown; ",
            "bar labels give selection frequency."
          ),
          width = 95
        ),
        x = "Mean signed loading (positive points toward Urban)",
        y = NULL, fill = "Loading direction", alpha = "Selection frequency"
      ) +
      base_theme +
      theme(plot.subtitle = element_text(lineheight = 1.1))
    filename <- paste0(
      "method4_cross_questionnaire_", plot_approach,
      "_trained_on_", training_word, "_frequency_questions",
      "_evaluated_on_", evaluation_word, "_frequency_questions",
      "_stable_foods.png"
    )
    save_both(p_simple, filename, 10.0, 7.6)
  }

  loading_compare <- agreement |>
    filter(Scoring_approach == "primary") |>
    mutate(
      Label = Stable_in_both_models | Food %in% c("Meat", "Milk"),
      Highlight = case_when(
        Food == "Meat" ~ "Meat",
        Food == "Milk" ~ "Milk",
        TRUE ~ "Other food"
      )
    )
  loading_cor <- cor(
    loading_compare$Mean_signed_loading_Weekly_to_Daily,
    loading_compare$Mean_signed_loading_Daily_to_Weekly,
    use = "complete.obs"
  )
  p_load <- ggplot(
    loading_compare,
    aes(
      Mean_signed_loading_Weekly_to_Daily,
      Mean_signed_loading_Daily_to_Weekly,
      color = Highlight
    )
  ) +
    geom_hline(yintercept = 0, color = "#777777") +
    geom_vline(xintercept = 0, color = "#777777") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#AAAAAA") +
    geom_point(size = 2.8) +
    geom_text_repel(
      data = loading_compare |> filter(Label),
      aes(label = Food), size = 3.2, max.overlaps = Inf, seed = master_seed
    ) +
    scale_color_manual(values = c(Meat = "#8C510A", Milk = "#01665E", `Other food` = "#416A8A")) +
    labs(
      title = "Loading directions learned from the two questionnaire formats",
      subtitle = sprintf("Pearson correlation across shared foods: r = %.3f", loading_cor),
      x = "Loading from model trained on weekly-frequency questions",
      y = "Loading from model trained on daily-frequency questions", color = NULL
    ) + base_theme
  save_both(
    p_load, "method4_cross_questionnaire_weekly_daily_loading_comparison.png",
    8.2, 7.0
  )

  perm_plot <- output_tables$permutation_results |>
    filter(Scoring_approach == "primary") |>
    mutate(
      Direction_label = recode(
        Direction,
        Weekly_to_Daily =
          "Trained on weekly-frequency questions\nEvaluated on daily-frequency questions",
        Daily_to_Weekly =
          "Trained on daily-frequency questions\nEvaluated on weekly-frequency questions"
      )
    )
  perm_annotations <- primary_performance |>
    mutate(
      Direction_label = recode(
        Direction,
        Weekly_to_Daily =
          "Trained on weekly-frequency questions\nEvaluated on daily-frequency questions",
        Daily_to_Weekly =
          "Trained on daily-frequency questions\nEvaluated on weekly-frequency questions"
      ),
      Label = sprintf(
        "Observed = %.3f\np = %.4f",
        Balanced_accuracy, Empirical_permutation_p_value
      )
    )
  p_perm <- ggplot(perm_plot, aes(Permuted_external_balanced_accuracy)) +
    geom_histogram(bins = 35, fill = "#8FA9BC", color = "white") +
    geom_vline(
      data = perm_annotations,
      aes(xintercept = Balanced_accuracy), color = "#B2182B", linewidth = 1
    ) +
    geom_text(
      data = perm_annotations,
      aes(x = Balanced_accuracy, y = Inf, label = Label),
      hjust = 1.05, vjust = 1.2, color = "#B2182B", fontface = "bold"
    ) +
    facet_wrap(~Direction_label, scales = "free_y") +
    labs(
      title = "External-transport label-permutation tests",
      subtitle = sprintf("%d training-label permutations per transport direction", n_permutations),
      x = "Permuted external-test balanced accuracy", y = "Permutation count"
    ) + base_theme
  save_both(
    p_perm, "method4_cross_questionnaire_external_permutation_distributions.png",
    9.4, 5.8
  )

  stable_union <- agreement |>
    filter(
      Scoring_approach == "primary",
      Stable_70_percent_Weekly_to_Daily | Stable_70_percent_Daily_to_Weekly
    ) |>
    pull(Food)
  if (!length(stable_union)) {
    stable_union <- agreement |>
      filter(Scoring_approach == "primary") |>
      arrange(desc(pmax(
        Selection_frequency_Weekly_to_Daily,
        Selection_frequency_Daily_to_Weekly
      ))) |>
      slice_head(n = 5) |> pull(Food)
  }
  heat_weekly <- weekly_built$data |>
    filter(!is.na(Lifestyle), complete.cases(across(all_of(paste0(stable_union, "__primary")))))
  heat_daily <- daily_built$data |>
    filter(!is.na(Lifestyle), complete.cases(across(all_of(paste0(stable_union, "__primary")))))
  heat_all <- bind_rows(heat_weekly, heat_daily) |>
    arrange(Questionnaire_version, Lifestyle, Unique.ID)
  heat_matrix <- as.matrix(heat_all[paste0(stable_union, "__primary")])
  colnames(heat_matrix) <- stable_union
  heat_matrix <- scale(heat_matrix)
  heat_matrix <- t(heat_matrix)
  colnames(heat_matrix) <- heat_all$Unique.ID
  ann <- data.frame(
    Lifestyle = factor(heat_all$Lifestyle, levels = c("Rural", "Urban")),
    Questionnaire_version = heat_all$Questionnaire_version,
    row.names = heat_all$Unique.ID
  )
  ann_colors <- list(
    Lifestyle = colors,
    Questionnaire_version = c(
      `Weekly-frequency questionnaire` = "#416A8A",
      `Daily-frequency questionnaire` = "#C97B43"
    )
  )
  png(
    file.path(out_dir, "method4_cross_questionnaire_shared_signature_heatmap.png"),
    width = 4600, height = max(1900, length(stable_union) * 190 + 800), res = 400
  )
  pheatmap(
    heat_matrix, cluster_rows = FALSE, cluster_cols = FALSE,
    show_colnames = FALSE, annotation_col = ann, annotation_colors = ann_colors,
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
    breaks = seq(-3, 3, length.out = 102), border_color = NA,
    main = "Shared dietary signature ordered by questionnaire version and lifestyle"
  )
  dev.off()
  cairo_pdf(
    file.path(out_dir, "method4_cross_questionnaire_shared_signature_heatmap.pdf"),
    width = 11, height = max(5.5, length(stable_union) * 0.3 + 2.7)
  )
  pheatmap(
    heat_matrix, cluster_rows = FALSE, cluster_cols = FALSE,
    show_colnames = FALSE, annotation_col = ann, annotation_colors = ann_colors,
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
    breaks = seq(-3, 3, length.out = 102), border_color = NA,
    main = "Shared dietary signature ordered by questionnaire version and lifestyle"
  )
  dev.off()

  both_significant <- all(primary_performance$Empirical_permutation_p_value < 0.05)
  stable_both <- agreement |>
    filter(Scoring_approach == "primary", Stable_in_both_models)
  directions_agree <- if (nrow(stable_both)) {
    mean(stable_both$Loading_directions_agree, na.rm = TRUE)
  } else {
    0
  }
  symmetric_primary_performance <- all(primary_performance$Balanced_accuracy >= 0.60)
  replication_class <- if (
    both_significant && directions_agree >= 0.70 && symmetric_primary_performance
  ) {
    "Strong replication"
  } else if (
    any(primary_performance$Empirical_permutation_p_value < 0.05) ||
      mean(direction_agreement$Direction_agrees_across_questionnaires[
        direction_agreement$Scoring_approach == "primary"
      ], na.rm = TRUE) >= 0.50
  ) {
    "Partial replication"
  } else {
    "No replication"
  }
  meat_milk_results <- agreement |>
    filter(Scoring_approach == "primary", Food %in% c("Meat", "Milk"))
  consistent_foods <- agreement |>
    filter(
      Scoring_approach == "primary",
      Loading_directions_agree, Univariate_direction_agrees
    ) |>
    pull(Food)
  summary_lines <- c(
    "# Method 4: Cross-questionnaire dietary-signature validation",
    "",
    sprintf("Exact shared panel: %s.", paste(primary_panel$retained, collapse = "; ")),
    "Meat and Milk were included using the identical general-frequency columns Meat.frequency and Milk.frequency in both questionnaire groups. Their additional .frequency.daily fields were excluded from the panel.",
    paste(capture.output(print(primary_performance)), collapse = "\n"),
    sprintf("Foods with agreeing multivariable loading and univariate directions: %s.", ifelse(length(consistent_foods), paste(consistent_foods, collapse = "; "), "None")),
    sprintf("Meat/Milk agreement results: %s.", paste(capture.output(print(meat_milk_results)), collapse = " ")),
    sprintf("Replication classification: %s.", replication_class),
    "Primary and coarse-ordinal results are reported separately. Agreement between them assesses sensitivity to the assumed spacing of frequency scores.",
    "External-test outcomes were never used for tuning, feature selection, scaling, or model fitting. Permutations shuffled training labels while preserving the external test labels.",
    "This analysis assesses transportability of dietary discrimination and does not establish a causal effect of lifestyle."
  )
  writeLines(
    summary_lines,
    file.path(out_dir, "method4_cross_questionnaire_methods_results_summary.md")
  )
  writeLines(
    capture.output(sessionInfo()),
    file.path(out_dir, "method4_cross_questionnaire_session_information.txt")
  )
  log_lines <- c(
    "METHOD 4 — CROSS-QUESTIONNAIRE VALIDATION",
    sprintf("Run date: %s", Sys.time()),
    sprintf("CV repeats: %d; folds: %d", cv_repeats, folds_n),
    sprintf("Permutations per approach/direction: %d", n_permutations),
    sprintf("Exact panel: %s", paste(primary_panel$retained, collapse = "; ")),
    sprintf("Replication classification: %s", replication_class),
    capture.output(print(performance))
  )
  writeLines(
    log_lines,
    file.path(out_dir, "method4_cross_questionnaire_analysis.log")
  )
  message("Method 4 complete")
  message("Replication classification: ", replication_class)
  print(performance)
  message("Outputs: ", out_dir)
}
