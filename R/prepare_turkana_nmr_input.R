prepare_turkana_nmr_input <- function(full_cohort, output) {
  assert_required_files(full_cohort)
  all_data <- rio::import(full_cohort)
  assert_columns(all_data, c("Unique.ID", "Sex", "MW_scores_lifestyle",
                             "Nightingale_NMR_Sample.id",
                             "If.you.are.on.any.medications.please.list.them.here"),
                 "full Turkana cohort")
  all_data <- dplyr::mutate(
    all_data,
    Sex = ifelse(Sex %in% c("Male", "Female"), Sex, NA),
    medication_raw = If.you.are.on.any.medications.please.list.them.here,
    medication_clean = tolower(stringr::str_trim(medication_raw)),
    medication_clean = dplyr::case_when(
      grepl("htn medication|\\bbp\\b|\\bhtn\\b|hypertension", medication_clean, ignore.case = TRUE) ~ "hypertension",
      medication_clean == "" | is.na(medication_clean) ~ "no_medication",
      TRUE ~ medication_clean
    ),
    medication_yes_no = dplyr::case_when(
      medication_clean == "hypertension" ~ "Hypertension",
      medication_clean == "no_medication" ~ "no",
      TRUE ~ "yes"
    )
  )
  candidate <- tempfile("nmr-input-", tmpdir = dirname(output), fileext = ".csv")
  on.exit(unlink(candidate))
  utils::write.csv(all_data, candidate, row.names = FALSE)
  if (file.exists(output)) {
    hashes <- unname(tools::md5sum(c(candidate, output)))
    if (!identical(hashes[[1]], hashes[[2]])) {
      stop("The existing NMR input differs from the regenerated file: ", output, call. = FALSE)
    }
  } else if (!file.rename(candidate, output)) {
    stop("Could not write the prepared NMR input: ", output, call. = FALSE)
  }
  invisible(output)
}
