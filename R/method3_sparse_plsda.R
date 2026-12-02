run_method3_sparse_plsda <- function(root, variant = "original") {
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
  })

  variant <- match.arg(
    variant,
    c("original", "expanded_general_categories", "broad_categories_only")
  )
  variant_config <- switch(
    variant,
    original = list(
      directory = "method3_sparse_plsda",
      prefix = "method3_sparse_plsda_",
      label = "Original 34-food panel",
      seed_offset = 0L
    ),
    expanded_general_categories = list(
      directory = file.path(
        "method3_sparse_plsda_sensitivity",
        "expanded_general_and_specific_categories"
      ),
      prefix = "method3_expanded_general_and_specific_",
      label = paste(
        "Expanded panel: general Meat and Milk retained alongside",
        "species-specific meats and Fresh/Fermented milk"
      ),
      seed_offset = 100000000L
    ),
    broad_categories_only = list(
      directory = file.path(
        "method3_sparse_plsda_sensitivity",
        "broad_meat_and_milk_categories_only"
      ),
      prefix = "method3_broad_meat_and_milk_only_",
      label = paste(
        "Broad-category panel: general Meat replaces species-specific meats;",
        "general Milk replaces Fresh/Fermented milk"
      ),
      seed_offset = 200000000L
    )
  )
  out_dir <- file.path(root, "results", "diet_pca", variant_config$directory)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_file <- function(stem) {
    file.path(out_dir, paste0(variant_config$prefix, stem))
  }
  font_cache <- file.path(tempdir(), "method3_fontconfig")
  dir.create(font_cache, recursive = TRUE, showWarnings = FALSE)
  Sys.setenv(XDG_CACHE_HOME = font_cache)

  master_seed <- 3403001L + variant_config$seed_offset
  outer_repeats <- as.integer(Sys.getenv("METHOD3_OUTER_REPEATS", "20"))
  n_permutations <- as.integer(Sys.getenv("METHOD3_PERMUTATIONS", "1000"))
  n_cores <- max(1L, as.integer(Sys.getenv("METHOD3_CORES", "4")))
  outer_folds <- 5L
  inner_folds <- 5L
  component_grid <- 1:3
  keepx_grid <- c(3L, 5L, 8L, 10L, 15L, 20L, 25L)

  matrix_path <- file.path(
    root, "results", "diet_pca", "method1_harmonized_frequency",
    "method1_harmonized_frequency_cleaned_harmonized_matrix.csv"
  )
  score_path <- file.path(
    root, "results", "diet_pca", "method1_harmonized_frequency",
    "method1_harmonized_frequency_pca_scores.csv"
  )
  selection_path <- file.path(
    root, "results", "diet_pca", "method1_harmonized_frequency",
    "method1_harmonized_frequency_missingness_variable_selection.csv"
  )
  provenance_path <- file.path(
    root, "results", "diet_pca", "shared_audit",
    "shared_method1_method2_harmonized_food_source_provenance.csv"
  )
  required <- c(matrix_path, score_path, selection_path, provenance_path)
  if (!all(file.exists(required))) {
    stop("Method 3 requires the saved Method 1 matrix, scores, selection table, and provenance.")
  }

  harmonized <- read.csv(matrix_path, check.names = FALSE, na.strings = "")
  method1_scores <- read.csv(score_path, check.names = FALSE, na.strings = "")
  method1_selection <- read.csv(selection_path, check.names = FALSE, na.strings = "")
  provenance <- read.csv(provenance_path, check.names = FALSE, na.strings = "")
  original_foods <- method1_selection$Food[method1_selection$Retained_method1]
  if (length(original_foods) != 34L) {
    stop("Expected exactly 34 Method 1 foods; found ", length(original_foods), ".")
  }
  analysis_base <- method1_scores |>
    dplyr::select(Unique.ID, Survey_version, Lifestyle) |>
    inner_join(
      harmonized |> dplyr::select(Unique.ID, all_of(original_foods)),
      by = "Unique.ID"
    )
  if (nrow(analysis_base) != 1304L ||
      !all(complete.cases(analysis_base[original_foods]))) {
    stop("Method 3 input no longer matches the 1,304 complete Method 1 participants.")
  }
  general_source_dictionary <- data.frame(
    Food = c("General Meat", "General Milk"),
    Source_variable = c("Meat.frequency", "Milk.frequency"),
    Scoring = paste(
      "Never=0; Rarely=0.5; 1–2 Times Per Week=1.5;",
      ">2 Times Per Week=4; Everyday/Once Daily=7;",
      "More Than Once Daily=14"
    ),
    stringsAsFactors = FALSE
  )
  if (variant == "original") {
    foods <- original_foods
    analysis_all <- analysis_base
  } else {
    raw_path <- file.path(root, "data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
    raw <- read.csv(
      raw_path, check.names = FALSE, colClasses = "character", na.strings = NULL
    )
    required_general <- c("Unique.ID", "Meat.frequency", "Milk.frequency")
    if (!all(required_general %in% names(raw))) {
      stop("General Meat/Milk source columns are missing from the raw dataset.")
    }
    weekly_score <- function(x) {
      cleaned <- tolower(trimws(gsub("–|—", "-", ifelse(is.na(x), "", x))))
      cleaned <- gsub("[[:space:]]+", " ", cleaned)
      score_map <- c(
        "never" = 0, "rarely" = 0.5,
        "1-2 times per week" = 1.5,
        "1 - 2 times per week" = 1.5,
        ">2 times per week" = 4, "> 2 times per week" = 4,
        "everyday" = 7, "every day" = 7, "once daily" = 7,
        "more than once daily" = 14
      )
      score <- unname(score_map[cleaned])
      score[grepl("\\|", cleaned)] <- NA_real_
      as.numeric(score)
    }
    general <- raw |>
      dplyr::select(all_of(required_general)) |>
      distinct(Unique.ID, .keep_all = TRUE) |>
      transmute(
        Unique.ID,
        `General Meat` = weekly_score(Meat.frequency),
        `General Milk` = weekly_score(Milk.frequency)
      )
    removed_specific <- c(
      "Goat", "Sheep", "Cow", "Camel", "Blood", "Chicken", "Fish",
      "Fresh milk", "Fermented milk"
    )
    foods <- if (variant == "expanded_general_categories") {
      c(original_foods, "General Meat", "General Milk")
    } else {
      c(setdiff(original_foods, removed_specific), "General Meat", "General Milk")
    }
    analysis_all <- analysis_base |>
      left_join(general, by = "Unique.ID") |>
      filter(if_all(all_of(foods), ~ !is.na(.x)))
    write.csv(
      general_source_dictionary,
      out_file("general_meat_milk_source_dictionary.csv"),
      row.names = FALSE
    )
  }
  analysis_all$Lifestyle <- factor(analysis_all$Lifestyle, levels = c("Rural", "Urban"))
  modeling <- analysis_all[!is.na(analysis_all$Lifestyle), , drop = FALSE]
  X <- as.matrix(modeling[foods])
  storage.mode(X) <- "double"
  Y <- droplevels(modeling$Lifestyle)
  versions <- modeling$Survey_version
  participant_ids <- modeling$Unique.ID
  if (nlevels(Y) != 2L) stop("Method 3 currently expects the observed two-group lifestyle outcome.")
  if (anyNA(X)) stop("The supervised input matrix must be complete.")
  write.csv(
    data.frame(
      Variant = variant,
      Panel_definition = variant_config$label,
      Food = foods,
      General_Meat_included = "General Meat" %in% foods,
      General_Milk_included = "General Milk" %in% foods,
      Species_specific_meats_included = paste(
        intersect(
          c("Goat", "Sheep", "Cow", "Camel", "Blood", "Chicken", "Fish"),
          foods
        ),
        collapse = "; "
      ),
      Specific_milks_included = paste(
        intersect(c("Fresh milk", "Fermented milk"), foods),
        collapse = "; "
      ),
      Complete_case_N = nrow(analysis_all),
      Labeled_modeling_N = nrow(modeling),
      stringsAsFactors = FALSE
    ),
    out_file("candidate_panel_definition.csv"),
    row.names = FALSE
  )

  write.csv(
    analysis_all,
    out_file("analysis_dataset.csv"),
    row.names = FALSE, na = ""
  )
  write.csv(
    analysis_all |> dplyr::select(Unique.ID, Lifestyle, Survey_version),
    out_file("participant_metadata.csv"),
    row.names = FALSE, na = ""
  )
  write.csv(
    provenance |> filter(Unique.ID %in% analysis_all$Unique.ID, Food %in% foods),
    out_file("method1_provenance_subset.csv"),
    row.names = FALSE, na = ""
  )

  version_lifestyle <- analysis_all |>
    count(Survey_version, Lifestyle, .drop = FALSE, name = "N") |>
    group_by(Survey_version) |>
    mutate(Version_percent = 100 * N / sum(N)) |>
    ungroup()
  write.csv(
    version_lifestyle,
    out_file("lifestyle_by_questionnaire_version.csv"),
    row.names = FALSE, na = ""
  )

  make_stratified_folds <- function(y, version, k, seed) {
    set.seed(seed)
    strata <- interaction(as.character(y), as.character(version), drop = TRUE, lex.order = TRUE)
    folds <- integer(length(y))
    for (s in levels(strata)) {
      idx <- which(strata == s)
      idx <- sample(idx, length(idx), replace = FALSE)
      folds[idx] <- rep(seq_len(k), length.out = length(idx))
    }
    folds
  }

  binary_metrics <- function(actual, predicted) {
    actual <- factor(actual, levels = c("Rural", "Urban"))
    predicted <- factor(predicted, levels = c("Rural", "Urban"))
    tab <- table(Actual = actual, Predicted = predicted)
    rural_sens <- if (sum(tab["Rural", ]) > 0) tab["Rural", "Rural"] / sum(tab["Rural", ]) else NA_real_
    urban_sens <- if (sum(tab["Urban", ]) > 0) tab["Urban", "Urban"] / sum(tab["Urban", ]) else NA_real_
    rural_spec <- if (sum(tab["Urban", ]) > 0) tab["Urban", "Urban"] / sum(tab["Urban", ]) else NA_real_
    urban_spec <- if (sum(tab["Rural", ]) > 0) tab["Rural", "Rural"] / sum(tab["Rural", ]) else NA_real_
    c(
      Accuracy = sum(diag(tab)) / sum(tab),
      Balanced_accuracy = mean(c(rural_sens, urban_sens), na.rm = TRUE),
      Balanced_error_rate = 1 - mean(c(rural_sens, urban_sens), na.rm = TRUE),
      Rural_error_rate = 1 - rural_sens,
      Urban_error_rate = 1 - urban_sens,
      Rural_sensitivity = rural_sens,
      Rural_specificity = rural_spec,
      Urban_sensitivity = urban_sens,
      Urban_specificity = urban_spec
    )
  }

  fit_splsda <- function(train_x, train_y, ncomp, keepx) {
    suppressWarnings(mixOmics::splsda(
      X = train_x, Y = train_y, ncomp = ncomp,
      keepX = rep(keepx, ncomp), scale = TRUE, near.zero.var = TRUE
    ))
  }

  prediction_parts <- list()
  fold_assignment_parts <- list()
  tuning_parts <- list()
  outer_metric_parts <- list()
  loading_parts <- list()
  choice_parts <- list()
  part_counter <- 0L
  outer_seeds <- master_seed + seq_len(outer_repeats) * 10000L

  message("Method 3 [", variant_config$label, "] outer nested cross-validation: ", outer_repeats,
          " repeats × ", outer_folds, " folds.")
  for (repeat_id in seq_len(outer_repeats)) {
    outer_id <- make_stratified_folds(
      Y, versions, outer_folds, outer_seeds[repeat_id]
    )
    for (fold_id in seq_len(outer_folds)) {
      run_id <- (repeat_id - 1L) * outer_folds + fold_id
      test_idx <- which(outer_id == fold_id)
      train_idx <- setdiff(seq_len(nrow(X)), test_idx)
      inner_seed <- outer_seeds[repeat_id] + fold_id * 101L
      inner_id <- make_stratified_folds(
        Y[train_idx], versions[train_idx], inner_folds, inner_seed
      )

      inner_records <- list()
      rec <- 0L
      for (inner_fold in seq_len(inner_folds)) {
        inner_test_local <- which(inner_id == inner_fold)
        inner_train_local <- setdiff(seq_along(train_idx), inner_test_local)
        x_train <- X[train_idx[inner_train_local], , drop = FALSE]
        y_train <- droplevels(Y[train_idx[inner_train_local]])
        x_test <- X[train_idx[inner_test_local], , drop = FALSE]
        y_test <- Y[train_idx[inner_test_local]]
        for (keepx in keepx_grid) {
          fit <- fit_splsda(x_train, y_train, max(component_grid), keepx)
          pred <- predict(fit, x_test, dist = "max.dist")
          for (ncomp in component_grid) {
            rec <- rec + 1L
            cls <- pred$class$max.dist[, ncomp]
            met <- binary_metrics(y_test, cls)
            inner_records[[rec]] <- data.frame(
              Inner_fold = inner_fold, N_components = ncomp, KeepX = keepx,
              Balanced_error_rate = unname(met["Balanced_error_rate"]),
              stringsAsFactors = FALSE
            )
          }
        }
      }
      inner_grid <- bind_rows(inner_records)
      inner_summary <- inner_grid |>
        group_by(N_components, KeepX) |>
        summarise(
          Mean_BER = mean(Balanced_error_rate),
          SD_BER = sd(Balanced_error_rate),
          SE_BER = SD_BER / sqrt(n()),
          .groups = "drop"
        )
      best <- inner_summary |>
        arrange(Mean_BER, N_components, KeepX) |>
        slice(1)
      eligible <- inner_summary |>
        filter(Mean_BER <= best$Mean_BER + best$SE_BER) |>
        arrange(N_components, KeepX)
      chosen <- eligible |> slice(1)
      inner_summary <- inner_summary |>
        mutate(
          Outer_repeat = repeat_id, Outer_fold = fold_id, Outer_run = run_id,
          Best_mean_BER = best$Mean_BER,
          One_SE_threshold = best$Mean_BER + best$SE_BER,
          Eligible_one_SE = Mean_BER <= best$Mean_BER + best$SE_BER,
          Selected_model = N_components == chosen$N_components & KeepX == chosen$KeepX
        )
      tuning_parts[[run_id]] <- inner_summary
      choice_parts[[run_id]] <- data.frame(
        Outer_repeat = repeat_id, Outer_fold = fold_id, Outer_run = run_id,
        Selected_components = chosen$N_components,
        Selected_keepX = chosen$KeepX,
        Inner_mean_BER = chosen$Mean_BER,
        Inner_one_SE_threshold = best$Mean_BER + best$SE_BER
      )

      outer_fit <- fit_splsda(
        X[train_idx, , drop = FALSE], droplevels(Y[train_idx]),
        chosen$N_components, chosen$KeepX
      )
      orientation_multipliers <- vapply(seq_len(chosen$N_components), function(component) {
        orientation <- suppressWarnings(cor(
          outer_fit$variates$X[, component],
          as.numeric(Y[train_idx] == "Urban")
        ))
        ifelse(is.na(orientation) || orientation >= 0, 1, -1)
      }, numeric(1))
      outer_pred <- predict(outer_fit, X[test_idx, , drop = FALSE], dist = "max.dist")
      predicted <- outer_pred$class$max.dist[, chosen$N_components]
      decision <- outer_pred$predict[, "Urban", chosen$N_components] -
        outer_pred$predict[, "Rural", chosen$N_components]
      comp1 <- outer_pred$variates[, 1] * orientation_multipliers[1]
      comp2 <- if (chosen$N_components >= 2L) {
        outer_pred$variates[, 2] * orientation_multipliers[2]
      } else {
        NA_real_
      }
      met <- binary_metrics(Y[test_idx], predicted)
      outer_metric_parts[[run_id]] <- data.frame(
        Outer_repeat = repeat_id, Outer_fold = fold_id, Outer_run = run_id,
        N_test = length(test_idx), Selected_components = chosen$N_components,
        Selected_keepX = chosen$KeepX,
        t(met), check.names = FALSE
      )
      prediction_parts[[run_id]] <- data.frame(
        Unique.ID = participant_ids[test_idx],
        Outer_repeat = repeat_id, Outer_fold = fold_id, Outer_run = run_id,
        Actual_lifestyle = as.character(Y[test_idx]),
        Predicted_lifestyle = as.character(predicted),
        Urban_minus_Rural_decision_score = as.numeric(decision),
        Out_of_fold_component_1 = as.numeric(comp1),
        Out_of_fold_component_2 = as.numeric(comp2),
        Selected_components = chosen$N_components,
        Selected_keepX = chosen$KeepX,
        Questionnaire_version = versions[test_idx],
        stringsAsFactors = FALSE
      )
      fold_assignment_parts[[run_id]] <- data.frame(
        Unique.ID = participant_ids,
        Outer_repeat = repeat_id,
        Outer_fold_assignment = outer_id,
        Held_out_in_this_run = seq_len(nrow(X)) %in% test_idx,
        Lifestyle = as.character(Y),
        Questionnaire_version = versions,
        stringsAsFactors = FALSE
      )

      loadings <- outer_fit$loadings$X
      for (component in seq_len(ncol(loadings))) {
        signed <- loadings[, component] * orientation_multipliers[component]
        part_counter <- part_counter + 1L
        loading_parts[[part_counter]] <- data.frame(
          Outer_repeat = repeat_id, Outer_fold = fold_id, Outer_run = run_id,
          Component = component, Food = rownames(loadings),
          Signed_loading_toward_Urban = signed,
          Absolute_loading = abs(signed),
          Selected = abs(signed) > 1e-12,
          stringsAsFactors = FALSE
        )
      }
    }
    message("Completed outer repeat ", repeat_id, " of ", outer_repeats, ".")
  }

  tuning_results <- bind_rows(tuning_parts)
  choices <- bind_rows(choice_parts)
  outer_predictions <- bind_rows(prediction_parts)
  fold_assignments <- bind_rows(fold_assignment_parts)
  outer_metrics <- bind_rows(outer_metric_parts)
  resampled_loadings <- bind_rows(loading_parts)
  write.csv(tuning_results, out_file("tuning_grid_results.csv"), row.names = FALSE)
  write.csv(choices, out_file("outer_selected_hyperparameters.csv"), row.names = FALSE)
  write.csv(outer_predictions, out_file("outer_cv_predictions.csv"), row.names = FALSE)
  write.csv(fold_assignments, out_file("fold_assignments.csv"), row.names = FALSE)
  write.csv(outer_metrics, out_file("outer_fold_performance.csv"), row.names = FALSE)
  write.csv(resampled_loadings, out_file("outer_resampled_loadings.csv"), row.names = FALSE)

  pooled_metrics <- binary_metrics(
    outer_predictions$Actual_lifestyle, outer_predictions$Predicted_lifestyle
  )
  participant_cv <- outer_predictions |>
    group_by(Unique.ID, Actual_lifestyle, Questionnaire_version) |>
    summarise(
      Mean_Urban_minus_Rural_decision_score = mean(Urban_minus_Rural_decision_score),
      Predicted_lifestyle = ifelse(
        Mean_Urban_minus_Rural_decision_score > 0, "Urban", "Rural"
      ),
      Number_of_outer_predictions = n(),
      .groups = "drop"
    )
  participant_oof_coordinates <- outer_predictions |>
    group_by(Unique.ID, Actual_lifestyle, Questionnaire_version) |>
    summarise(
      Mean_out_of_fold_component_1 = mean(Out_of_fold_component_1, na.rm = TRUE),
      Mean_out_of_fold_component_2 = ifelse(
        all(is.na(Out_of_fold_component_2)), NA_real_,
        mean(Out_of_fold_component_2, na.rm = TRUE)
      ),
      Number_of_outer_predictions = n(),
      Number_with_two_components = sum(!is.na(Out_of_fold_component_2)),
      .groups = "drop"
    )
  write.csv(
    participant_oof_coordinates,
    out_file("cross_validated_oof_latent_coordinates.csv"),
    row.names = FALSE
  )
  consensus_metrics <- binary_metrics(
    participant_cv$Actual_lifestyle, participant_cv$Predicted_lifestyle
  )
  auc_obj <- pROC::roc(
    response = participant_cv$Actual_lifestyle,
    predictor = participant_cv$Mean_Urban_minus_Rural_decision_score,
    levels = c("Rural", "Urban"), direction = "<", quiet = TRUE
  )
  cv_auc <- as.numeric(pROC::auc(auc_obj))

  confusion <- as.data.frame(table(
    Actual_lifestyle = factor(participant_cv$Actual_lifestyle, levels = c("Rural", "Urban")),
    Predicted_lifestyle = factor(participant_cv$Predicted_lifestyle, levels = c("Rural", "Urban"))
  ))
  confusion <- confusion |>
    group_by(Actual_lifestyle) |>
    mutate(Row_total = sum(Freq), Row_percent = 100 * Freq / Row_total) |>
    ungroup()
  write.csv(confusion, out_file("confusion_matrix.csv"), row.names = FALSE)
  write.csv(participant_cv, out_file("participant_consensus_predictions.csv"), row.names = FALSE)

  choice_frequency <- choices |>
    count(Selected_components, Selected_keepX, name = "Outer_selection_count") |>
    arrange(desc(Outer_selection_count), Selected_components, Selected_keepX)
  final_choice <- choice_frequency |> slice(1)
  final_ncomp <- final_choice$Selected_components
  final_keepx <- final_choice$Selected_keepX
  viz_ncomp <- max(2L, final_ncomp)

  final_fit <- fit_splsda(X, Y, viz_ncomp, final_keepx)
  apparent_pred <- predict(final_fit, X, dist = "max.dist")
  apparent_class <- apparent_pred$class$max.dist[, final_ncomp]
  apparent_metrics <- binary_metrics(Y, apparent_class)

  selected_any <- resampled_loadings |>
    filter(Selected) |>
    distinct(Outer_run, Food)
  selection_frequency <- selected_any |>
    count(Food, name = "Outer_runs_selected") |>
    right_join(data.frame(Food = foods), by = "Food") |>
    mutate(
      Outer_runs_selected = replace_na(Outer_runs_selected, 0L),
      Selection_frequency = Outer_runs_selected / (outer_repeats * outer_folds)
    )
  loading_summary <- resampled_loadings |>
    filter(Selected) |>
    group_by(Food) |>
    summarise(
      Mean_signed_loading = mean(Signed_loading_toward_Urban),
      Mean_absolute_loading = mean(Absolute_loading),
      Loading_SD = sd(Signed_loading_toward_Urban),
      Components_selected = paste(sort(unique(Component)), collapse = ";"),
      .groups = "drop"
    )
  group_means <- data.frame(Food = foods) |>
    rowwise() |>
    mutate(
      Rural_mean_weekly_score = mean(X[Y == "Rural", Food], na.rm = TRUE),
      Urban_mean_weekly_score = mean(X[Y == "Urban", Food], na.rm = TRUE),
      Urban_minus_Rural_mean = Urban_mean_weekly_score - Rural_mean_weekly_score
    ) |>
    ungroup()
  food_stability <- selection_frequency |>
    left_join(loading_summary, by = "Food") |>
    left_join(group_means, by = "Food") |>
    mutate(
      Mean_signed_loading = replace_na(Mean_signed_loading, 0),
      Mean_absolute_loading = replace_na(Mean_absolute_loading, 0),
      Loading_SD = replace_na(Loading_SD, 0),
      Components_selected = replace_na(Components_selected, "Not selected"),
      Loading_direction = case_when(
        Mean_signed_loading > 0 ~ "Urban",
        Mean_signed_loading < 0 ~ "Rural",
        TRUE ~ "No stable loading direction"
      ),
      Higher_mean_lifestyle = case_when(
        Urban_minus_Rural_mean > 0 ~ "Urban",
        Urban_minus_Rural_mean < 0 ~ "Rural",
        TRUE ~ "Equal means"
      ),
      Rural_association_direction = case_when(
        Urban_minus_Rural_mean < 0 ~ "Higher weekly-frequency score",
        Urban_minus_Rural_mean > 0 ~ "Lower weekly-frequency score",
        TRUE ~ "No mean difference"
      ),
      Urban_association_direction = case_when(
        Urban_minus_Rural_mean > 0 ~ "Higher weekly-frequency score",
        Urban_minus_Rural_mean < 0 ~ "Lower weekly-frequency score",
        TRUE ~ "No mean difference"
      ),
      Stable_70_percent = Selection_frequency >= 0.70
    ) |>
    arrange(desc(Selection_frequency), desc(Mean_absolute_loading))
  stable_signature <- food_stability |> filter(Stable_70_percent)
  stability_thresholds <- bind_rows(lapply(c(0.50, 0.60, 0.70, 0.80, 0.90), function(threshold) {
    selected <- food_stability$Food[food_stability$Selection_frequency >= threshold]
    data.frame(
      Stability_threshold = threshold,
      Number_of_foods = length(selected),
      Foods = if (length(selected)) paste(selected, collapse = "; ") else "None",
      stringsAsFactors = FALSE
    )
  }))
  write.csv(food_stability, out_file("food_selection_frequencies.csv"), row.names = FALSE)
  write.csv(stable_signature, out_file("stable_food_signature_70_percent.csv"), row.names = FALSE)
  write.csv(stability_thresholds, out_file("stability_threshold_summary.csv"), row.names = FALSE)

  final_loadings <- as.data.frame(final_fit$loadings$X)
  names(final_loadings) <- paste0("Component_", seq_len(ncol(final_loadings)))
  final_loadings <- cbind(Food = rownames(final_fit$loadings$X), final_loadings)
  write.csv(final_loadings, out_file("full_model_loadings.csv"), row.names = FALSE)

  # Computationally feasible null: fixed nested-CV-selected complexity, one
  # stratified 5-fold held-out evaluation per permutation.
  fixed_cv_ba <- function(y_labels, seed) {
    y_labels <- factor(y_labels, levels = c("Rural", "Urban"))
    folds <- make_stratified_folds(y_labels, versions, outer_folds, seed)
    predicted <- rep(NA_character_, length(y_labels))
    for (fold_id in seq_len(outer_folds)) {
      test_idx <- which(folds == fold_id)
      train_idx <- setdiff(seq_along(y_labels), test_idx)
      fit <- fit_splsda(
        X[train_idx, , drop = FALSE], droplevels(y_labels[train_idx]),
        final_ncomp, final_keepx
      )
      pred <- predict(fit, X[test_idx, , drop = FALSE], dist = "max.dist")
      predicted[test_idx] <- pred$class$max.dist[, final_ncomp]
    }
    unname(binary_metrics(y_labels, predicted)["Balanced_accuracy"])
  }

  permutation_base_seed <- master_seed + 900000L
  observed_fixed_cv_ba <- fixed_cv_ba(Y, permutation_base_seed)
  set.seed(master_seed + 800000L)
  permutation_seeds <- sample.int(.Machine$integer.max, n_permutations)
  message("Method 3 [", variant_config$label, "] permutation test: ", n_permutations,
          " shuffled-label 5-fold evaluations using ", n_cores, " cores.")
  permutation_values <- unlist(parallel::mclapply(
    seq_len(n_permutations),
    function(i) {
      set.seed(permutation_seeds[i])
      perm_y <- sample(as.character(Y), length(Y), replace = FALSE)
      fixed_cv_ba(perm_y, permutation_seeds[i])
    },
    mc.cores = n_cores, mc.preschedule = TRUE
  ))
  permutation_p <- (1 + sum(permutation_values >= observed_fixed_cv_ba)) /
    (n_permutations + 1)
  permutation_results <- data.frame(
    Permutation = seq_len(n_permutations),
    Seed = permutation_seeds,
    Permuted_balanced_accuracy = permutation_values,
    Observed_fixed_hyperparameter_CV_balanced_accuracy = observed_fixed_cv_ba,
    Empirical_permutation_p_value = permutation_p
  )
  write.csv(permutation_results, out_file("permutation_results.csv"), row.names = FALSE)

  performance <- bind_rows(
    data.frame(
      Estimate_type = "Nested repeated outer cross-validation (pooled held-out predictions)",
      Metric = names(pooled_metrics), Value = as.numeric(pooled_metrics)
    ),
    data.frame(
      Estimate_type = "Participant-level consensus across 20 outer repeats",
      Metric = names(consensus_metrics), Value = as.numeric(consensus_metrics)
    ),
    data.frame(
      Estimate_type = "Nested repeated outer cross-validation",
      Metric = c("ROC_AUC", "Mean_outer_fold_balanced_accuracy", "SD_outer_fold_balanced_accuracy"),
      Value = c(cv_auc, mean(outer_metrics$Balanced_accuracy), sd(outer_metrics$Balanced_accuracy))
    ),
    data.frame(
      Estimate_type = "Permutation-comparator fixed-hyperparameter 5-fold cross-validation",
      Metric = c("Balanced_accuracy", "Empirical_permutation_p_value"),
      Value = c(observed_fixed_cv_ba, permutation_p)
    ),
    data.frame(
      Estimate_type = "Apparent full-data descriptive model (not predictive performance)",
      Metric = names(apparent_metrics), Value = as.numeric(apparent_metrics)
    )
  )
  write.csv(performance, out_file("cross_validated_performance_metrics.csv"), row.names = FALSE)

  version_sensitivity <- bind_rows(
    data.frame(
      Sensitivity_analysis = "Lifestyle distribution by questionnaire version",
      Status = "Completed",
      Result = paste(
        version_lifestyle$Survey_version, version_lifestyle$Lifestyle,
        version_lifestyle$N, sep = ": ", collapse = "; "
      )
    ),
    data.frame(
      Sensitivity_analysis = "Separate weekly-questionnaire sPLS-DA",
      Status = "Equivalent to primary analysis",
      Result = sprintf(
        "All %d complete cases in this panel came from the weekly-frequency questionnaire; this analysis is therefore the weekly-version analysis.",
        nrow(analysis_all)
      )
    ),
    data.frame(
      Sensitivity_analysis = "Separate daily-questionnaire sPLS-DA",
      Status = "Not estimable",
      Result = sprintf(
        "No daily-questionnaire participant is included in this %d-food complete-case sensitivity panel.",
        length(foods)
      )
    ),
    data.frame(
      Sensitivity_analysis = "Train in one questionnaire version and test in the other",
      Status = "Not estimable",
      Result = "The supervised dataset contains only weekly-questionnaire complete cases, so cross-version transport cannot be tested."
    ),
    data.frame(
      Sensitivity_analysis = "Direction and stability comparison across versions",
      Status = "Not estimable",
      Result = "There is no second questionnaire-version sample in the exact Method 1 complete-case dataset."
    )
  )
  write.csv(version_sensitivity, out_file("questionnaire_version_sensitivity.csv"), row.names = FALSE)
  version_food_flags <- food_stability |>
    dplyr::select(Food, Selection_frequency, Mean_signed_loading, Loading_direction) |>
    mutate(
      Questionnaire_version_dependency_flag =
        sprintf(
          "Not estimable: the %d-food complete-case dataset contains weekly-questionnaire participants only.",
          length(foods)
        ),
      Direction_reproduced_across_versions = "Not estimable"
    )
  write.csv(version_food_flags, out_file("food_questionnaire_version_flags.csv"), row.names = FALSE)

  random_seeds <- bind_rows(
    data.frame(Stage = "Master", Index = 1, Seed = master_seed),
    data.frame(Stage = "Outer repeat", Index = seq_along(outer_seeds), Seed = outer_seeds),
    data.frame(Stage = "Permutation", Index = seq_along(permutation_seeds), Seed = permutation_seeds)
  )
  write.csv(random_seeds, out_file("random_seeds.csv"), row.names = FALSE)

  lifestyle_colors <- LIFESTYLE_COLORS
  base_theme <- theme_publication()
  save_both <- function(plot, png_path, width, height) {
    save_publication_plot(
      plot, png_path, size = "standard_single",
      width = width, height = height, dpi = 400
    )
  }

  stable_k <- nrow(stable_signature)
  primary_ba <- unname(pooled_metrics["Balanced_accuracy"])
  main_subtitle <- sprintf(
    paste0(
      "Nested cross-validated sparse PLS-DA: N = %d; %d candidate foods; %d stable foods; ",
      "repeated 5-fold validation; balanced accuracy = %.3f; permutation p = %.4f."
    ),
    nrow(modeling), length(foods), stable_k, primary_ba, permutation_p
  )
  descriptive_scores <- data.frame(
    Unique.ID = participant_ids,
    Component_1 = final_fit$variates$X[, 1],
    Component_2 = final_fit$variates$X[, 2],
    Lifestyle = Y,
    Questionnaire_version = versions
  )
  oof_plot_available <- sum(complete.cases(
    participant_oof_coordinates[c(
      "Mean_out_of_fold_component_1", "Mean_out_of_fold_component_2"
    )]
  )) == nrow(participant_oof_coordinates)
  if (oof_plot_available) {
    oof_scores <- participant_oof_coordinates |>
      mutate(Lifestyle = factor(Actual_lifestyle, levels = c("Rural", "Urban")))
    p_main <- ggplot(
      oof_scores,
      aes(Mean_out_of_fold_component_1, Mean_out_of_fold_component_2, color = Lifestyle)
    ) +
      geom_point(alpha = 0.62, size = 1.7) +
      stat_ellipse(level = 0.95, linewidth = 0.75) +
      scale_color_manual(values = lifestyle_colors) +
      labs(
        title = paste("Method 3 sensitivity:", variant_config$label),
        subtitle = stringr::str_wrap(main_subtitle, 120),
        x = "Mean out-of-fold sPLS-DA component 1",
        y = "Mean out-of-fold sPLS-DA component 2",
        color = "Lifestyle",
        caption = "Coordinates are sign-aligned within each training fold and averaged from held-out predictions across 20 outer repeats."
      ) + base_theme
  } else {
    p_main <- ggplot(descriptive_scores, aes(Component_1, Component_2, color = Lifestyle)) +
      geom_point(alpha = 0.62, size = 1.7) +
      stat_ellipse(level = 0.95, linewidth = 0.75) +
      scale_color_manual(values = lifestyle_colors) +
      labs(
        title = paste("Method 3 sensitivity:", variant_config$label),
        subtitle = stringr::str_wrap(main_subtitle, 120),
        x = "sPLS-DA component 1", y = "sPLS-DA component 2", color = "Lifestyle",
        caption = "Final descriptive full-data model because two-dimensional out-of-fold coordinates were not available for every participant."
      ) + base_theme
  }
  save_both(
    p_main,
    out_file("cross_validated_latent_component_plot.png"),
    9.2, 7.3
  )

  p_descriptive <- ggplot(descriptive_scores, aes(Component_1, Component_2, color = Lifestyle)) +
    geom_point(alpha = 0.62, size = 1.7) +
    stat_ellipse(level = 0.95, linewidth = 0.75) +
    scale_color_manual(values = lifestyle_colors) +
    labs(
      title = paste("Method 3 sensitivity:", variant_config$label),
      subtitle = stringr::str_wrap(main_subtitle, 120),
      x = "sPLS-DA component 1", y = "sPLS-DA component 2", color = "Lifestyle",
      caption = if (final_ncomp == 1L) {
        "Final descriptive full-data model; component 2 is displayed only for visualization because nested validation selected one predictive component."
      } else {
        "Final descriptive full-data model; predictive performance is reported only from held-out nested cross-validation."
      }
    ) + base_theme
  save_both(
    p_descriptive,
    out_file("descriptive_latent_component_plot.png"),
    9.2, 7.3
  )

  if (stable_k > 0) {
    load_plot_data <- stable_signature |>
      mutate(Food = factor(Food, levels = rev(Food)))
    p_load <- ggplot(
      load_plot_data,
      aes(Food, Mean_signed_loading, fill = Loading_direction, alpha = Selection_frequency)
    ) +
      geom_col(width = 0.72) + coord_flip() +
      scale_fill_manual(values = lifestyle_colors) +
      scale_alpha_continuous(range = c(0.65, 1), limits = c(0.70, 1)) +
      labs(
        title = "Stable discriminatory foods",
        subtitle = "Foods selected in at least 70% of outer resampling runs",
        x = NULL, y = "Mean signed loading (positive points toward Urban)",
        fill = "Loading direction", alpha = "Selection frequency"
      ) + base_theme
  } else {
    p_load <- ggplot() +
      annotate("text", x = 0, y = 0, label = "No food reached the 70% stability threshold.", size = 5) +
      xlim(-1, 1) + ylim(-1, 1) +
      labs(title = "Stable discriminatory foods") + theme_publication_void()
  }
  save_both(
    p_load,
    out_file("stable_food_loading_plot.png"),
    8.6, max(5.5, 0.35 * max(stable_k, 1) + 3.2)
  )

  p_conf <- ggplot(
    confusion,
    aes(Predicted_lifestyle, Actual_lifestyle, fill = Row_percent)
  ) +
    geom_tile(color = "white", linewidth = 1) +
    geom_text(aes(label = sprintf("%d\n(%.1f%%)", Freq, Row_percent)), size = 4.3) +
    scale_fill_gradient(low = "#F3F6F8", high = "#416A8A", limits = c(0, 100)) +
    coord_equal() +
    labs(
      title = "Cross-validated consensus confusion matrix",
      subtitle = sprintf("Participant-level repeated-CV consensus; balanced accuracy = %.3f", unname(consensus_metrics["Balanced_accuracy"])),
      x = "Predicted lifestyle", y = "Observed lifestyle", fill = "Row %"
    ) + base_theme
  save_both(
    p_conf,
    out_file("classification_performance_confusion_matrix.png"),
    7.2, 6.2
  )

  perm_df <- data.frame(Balanced_accuracy = permutation_values)
  p_perm <- ggplot(perm_df, aes(Balanced_accuracy)) +
    geom_histogram(bins = 35, fill = "#8FA9BC", color = "white") +
    geom_vline(xintercept = observed_fixed_cv_ba, color = "#B2182B", linewidth = 1.1) +
    annotate(
      "text", x = observed_fixed_cv_ba, y = Inf,
      label = sprintf("Observed = %.3f\nEmpirical p = %.4f", observed_fixed_cv_ba, permutation_p),
      hjust = 1.05, vjust = 1.3, color = "#B2182B", fontface = "bold"
    ) +
    labs(
      title = "Lifestyle-label permutation test",
      subtitle = sprintf("%d permutations; fixed nested-CV-selected complexity with held-out 5-fold evaluation", n_permutations),
      x = "Permuted balanced accuracy", y = "Permutation count"
    ) + base_theme
  save_both(
    p_perm,
    out_file("permutation_test_plot.png"),
    8.0, 5.8
  )

  stability_plot_data <- food_stability |>
    arrange(Selection_frequency, Mean_absolute_loading) |>
    mutate(Food = factor(Food, levels = Food))
  p_stability <- ggplot(stability_plot_data, aes(Food, Selection_frequency)) +
    geom_col(aes(fill = Stable_70_percent), width = 0.72) +
    geom_hline(yintercept = 0.70, linetype = "dashed", color = "#B2182B") +
    coord_flip() +
    scale_fill_manual(values = c(`TRUE` = "#416A8A", `FALSE` = "#BDBDBD"), guide = "none") +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
    labs(
      title = "Food-selection stability across outer cross-validation",
      subtitle = "Dashed line marks the prespecified 70% stable-signature threshold",
      x = NULL, y = "Selection frequency"
    ) + base_theme
  save_both(
    p_stability,
    out_file("food_selection_stability_plot.png"),
    8.8, 10.2
  )

  if (stable_k > 0) {
    stable_foods <- stable_signature$Food
    heat_x <- scale(X[, stable_foods, drop = FALSE])
    ordering <- order(versions, Y, participant_ids)
    heat_mat <- t(heat_x[ordering, , drop = FALSE])
    colnames(heat_mat) <- participant_ids[ordering]
    annotation_col <- data.frame(
      Lifestyle = Y[ordering],
      Questionnaire_version = versions[ordering],
      row.names = participant_ids[ordering]
    )
    ann_colors <- list(
      Lifestyle = lifestyle_colors,
      Questionnaire_version = setNames("#7F8C8D", unique(versions))
    )
    png(
      out_file("stable_food_signature_heatmap.png"),
      width = 4400, height = max(1800, stable_k * 180 + 700), res = 400
    )
    pheatmap::pheatmap(
      heat_mat, cluster_rows = FALSE, cluster_cols = FALSE,
      show_colnames = FALSE, annotation_col = annotation_col,
      annotation_colors = ann_colors,
      color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
      breaks = seq(-3, 3, length.out = 102),
      main = "Stable dietary signature ordered by questionnaire version and lifestyle",
      fontsize_row = 10, border_color = NA
    )
    dev.off()
    cairo_pdf(
      out_file("stable_food_signature_heatmap.pdf"),
      width = 11, height = max(5.5, stable_k * 0.28 + 2.5)
    )
    pheatmap::pheatmap(
      heat_mat, cluster_rows = FALSE, cluster_cols = FALSE,
      show_colnames = FALSE, annotation_col = annotation_col,
      annotation_colors = ann_colors,
      color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(101),
      breaks = seq(-3, 3, length.out = 102),
      main = "Stable dietary signature ordered by questionnaire version and lifestyle",
      fontsize_row = 10, border_color = NA
    )
    dev.off()
  } else {
    p_heat <- ggplot() +
      annotate("text", x = 0, y = 0, label = "No stable foods at the 70% threshold; heatmap not estimable.", size = 5) +
      xlim(-1, 1) + ylim(-1, 1) + theme_publication_void()
    save_both(
      p_heat,
      out_file("stable_food_signature_heatmap.png"),
      8, 5
    )
  }

  support_statement <- if (primary_ba > 0.55 && permutation_p < 0.05 && stable_k > 0) {
    "The held-out model outperformed the permutation null and identified a reproducible stable dietary signature."
  } else {
    "The analysis supports only weak or unstable descriptive discrimination; it does not establish a reproducible dietary signature."
  }
  stable_text <- if (stable_k) paste(stable_signature$Food, collapse = "; ") else "None"
  analysis_title <- if (variant == "original") {
    "Method 3: Cross-validated sparse PLS-DA dietary signature"
  } else {
    paste("Method 3 sensitivity:", variant_config$label)
  }
  summary_lines <- c(
    paste0("# ", analysis_title),
    "",
    sprintf(
      "This panel contained %d complete participants and %d candidate foods. %d participants had no lifestyle label, leaving N = %d for supervised modeling.",
      nrow(analysis_all), length(foods), sum(is.na(analysis_all$Lifestyle)),
      nrow(modeling)
    ),
    sprintf("Panel definition: %s.", variant_config$label),
    sprintf("Observed lifestyle groups were Rural (n = %d) and Urban (n = %d).", sum(Y == "Rural"), sum(Y == "Urban")),
    sprintf("Nested repeated 5-fold cross-validated balanced accuracy was %.3f; overall accuracy was %.3f; participant-level cross-validated ROC AUC was %.3f.", primary_ba, unname(pooled_metrics["Accuracy"]), cv_auc),
    sprintf("The computationally feasible %d-permutation test used fixed nested-CV-selected complexity with a fresh held-out 5-fold evaluation. Observed balanced accuracy was %.3f and empirical p = %.4f.", n_permutations, observed_fixed_cv_ba, permutation_p),
    sprintf("The modal nested-CV choice used %d component(s) and keepX = %d.", final_ncomp, final_keepx),
    sprintf("Foods meeting the prespecified 70%% stability threshold (K = %d): %s.", stable_k, stable_text),
    support_statement,
    "",
    sprintf(
      "Questionnaire-version validation was not estimable: all %d complete cases in this panel came from the weekly-frequency questionnaire.",
      nrow(analysis_all)
    ),
    "The final full-data sPLS-DA fit is descriptive only. Predictive claims use held-out cross-validation, not apparent training performance.",
    "This supervised analysis identifies foods that discriminate the observed lifestyle groups and does not establish that lifestyle caused dietary differences."
  )
  writeLines(summary_lines, out_file("methods_results_summary.md"))
  writeLines(capture.output(sessionInfo()), out_file("session_information.txt"))

  console_summary <- c(
    paste("Method 3 complete:", variant_config$label),
    sprintf("Analysis dataset: %d; labeled modeling N: %d", nrow(analysis_all), nrow(modeling)),
    sprintf("Lifestyle counts: Rural %d; Urban %d", sum(Y == "Rural"), sum(Y == "Urban")),
    sprintf("Candidate foods: %d; stable foods at 70%%: %d", length(foods), stable_k),
    sprintf("Nested repeated-CV balanced accuracy: %.3f", primary_ba),
    sprintf("Cross-validated ROC AUC: %.3f", cv_auc),
    sprintf("Permutation comparator balanced accuracy: %.3f; empirical p: %.4f", observed_fixed_cv_ba, permutation_p),
    sprintf("Questionnaire versions in modeling data: %s", paste(unique(versions), collapse = "; ")),
    sprintf("Outputs: %s", out_dir)
  )
  message(paste(console_summary, collapse = "\n"))
  writeLines(
    c(
      console_summary,
      sprintf("Outer repeats: %d; outer folds: %d; inner folds: %d", outer_repeats, outer_folds, inner_folds),
      sprintf("Tuning grid: components %s; keepX %s", paste(component_grid, collapse = ","), paste(keepx_grid, collapse = ",")),
      sprintf("Modal final hyperparameters: components %d; keepX %d", final_ncomp, final_keepx),
      sprintf("Permutation procedure: %d shuffled-label fixed-complexity held-out 5-fold evaluations", n_permutations),
      sprintf(
        "Questionnaire-version transport validation: not estimable because all %d complete cases used the weekly-frequency questionnaire.",
        nrow(analysis_all)
      )
    ),
    out_file("analysis.log")
  )
}
