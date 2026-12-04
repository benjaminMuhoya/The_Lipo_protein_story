read_turkana_csv <- function(path) {
  utils::read.csv(path, check.names = FALSE, colClasses = "character", na.strings = c("", "NA"))
}

turkana_timestamp_year <- function(timestamp) {
  token <- sub("[[:space:]].*$", "", trimws(timestamp))
  year <- dplyr::case_when(
    grepl("^[0-9]{4}[-/][0-9]{1,2}[-/][0-9]{1,2}$", token) ~ substr(token, 1, 4),
    grepl("^[0-9]{1,2}[-/][0-9]{1,2}[-/][0-9]{4}$", token) ~ sub("^.*[-/]([0-9]{4})$", "\\1", token)
  )
  as.integer(year)
}

prepare_turkana_analysis_cohort <- function(merged_file, sites_file, density_file) {
  assert_required_files(c(merged_file, sites_file, density_file))
  cohort <- read_turkana_csv(merged_file)
  assert_columns(cohort, c("Unique.ID", "Timestamp", "Sampling.location",
                           "Nightingale_NMR_Sample.id", "Nightingale_NMR_HDL_C"),
                 "merged Turkana cohort with legacy NMR")
  if (anyNA(cohort$Unique.ID) || anyDuplicated(cohort$Unique.ID)) {
    stop("Merged cohort requires one nonmissing Unique.ID per row", call. = FALSE)
  }
  uid_prefix <- substr(cohort$Unique.ID, 1, 4)
  if (any(!grepl("^20[0-9]{2}$", uid_prefix))) {
    stop("Each Unique.ID must begin with its four-digit cohort year", call. = FALSE)
  }
  uid_year <- as.integer(uid_prefix)
  timestamp_year <- turkana_timestamp_year(cohort$Timestamp)
  locations <- utils::read.delim(sites_file, check.names = FALSE)
  coordinates <- watowich_coordinates(cohort, locations)
  magadi <- watowich_site_key(cohort$Sampling.location) %in% "magadi" |
    watowich_site_key(coordinates$location) %in% "magadi"
  cohort_status <- dplyr::case_when(
    uid_year > 2024 ~ "uid_year_after_2024",
    magadi ~ "magadi_excluded",
    is.na(coordinates$latitude) ~ "no_verified_site_coordinates",
    TRUE ~ "included"
  )
  included <- cohort_status == "included"
  selected <- cohort[included, , drop = FALSE]
  if (!nrow(selected)) stop("No records through 2024 with approved sampling coordinates", call. = FALSE)
  initial_names <- names(selected)
  original_nmr <- selected[grep("^Nightingale_NMR_", names(selected))]
  density <- utils::read.delim(density_file, check.names = FALSE)
  calculated <- calculate_watowich_lifestyle(selected, coordinates[included, , drop = FALSE], density)

  selected[names(calculated$scores)] <- calculated$scores
  selected$MW_scores_lifestyle_num <- unname(c(Pastoralist = 0, PeriUrban = .5, Urban = 1)[selected$MW_scores_lifestyle])
  # The archived NMR preprocessing selects some scores from positional *_trim slots.
  # These slots receive the GitHub values, with no additional legacy trimming.
  for (name in c("h_sol", "material_wealth", "acculturation_score", "traditional_diet_score", "market_diet_index")) {
    field <- paste0("MW_scores_", name)
    selected[[paste0(field, "_trim")]] <- selected[[field]]
  }
  stopifnot(identical(names(selected)[seq_along(initial_names)], initial_names),
            identical(selected[names(original_nmr)], original_nmr))
  audit <- dplyr::count(data.frame(uid_year, timestamp_year, cohort_status),
                        uid_year, timestamp_year, cohort_status, name = "participants")
  coverage <- data.frame(
    metric = names(calculated$scores),
    participants_with_score = vapply(calculated$scores, function(x) sum(!is.na(x)), integer(1)),
    participants_without_score = vapply(calculated$scores, function(x) sum(is.na(x)), integer(1))
  )
  list(cohort = selected, audit = audit, coverage = coverage, sites = calculated$sites)
}

stage_cutoff_phenotypes <- function(source_file, destination, cohort, refresh_lifestyle = FALSE) {
  if (!file.exists(source_file)) return(invisible(NULL))
  data <- read_turkana_csv(source_file)
  assert_columns(data, "Unique.ID", basename(source_file))
  matched <- match(data$Unique.ID, cohort$Unique.ID)
  data <- data[!is.na(matched), , drop = FALSE]
  if (refresh_lifestyle) {
    fields <- intersect(c("MW_scores_lifestyle", "MW_scores_lifestyle_num"), names(data))
    data[fields] <- cohort[matched[!is.na(matched)], fields, drop = FALSE]
  }
  ensure_dirs(dirname(destination))
  utils::write.csv(data, destination, row.names = FALSE)
}
