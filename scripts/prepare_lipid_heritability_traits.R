#!/usr/bin/env Rscript

# Prepare z-scaled lipid trait files for whole-population, Urban-only, and
# Rural-only heritability analyses. Each output is written beside the input CSV.

args <- commandArgs(trailingOnly = TRUE)
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (length(file_arg)) {
  normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)
} else {
  ""
}

project_root <- if (nzchar(script_path)) dirname(dirname(script_path)) else getwd()
default_input <- file.path(
  project_root,
  "PUBLICATION_folder",
  "All_raw_data",
  "RAW_Data_for_NMR_ANALYSIS.csv"
)
input_csv <- if (length(args)) args[1] else default_input
input_csv <- normalizePath(input_csv, mustWork = TRUE)
output_dir <- dirname(input_csv)

source_columns <- c(
  Unique.ID = "Unique.ID",
  Lifestyle = "MW_scores_lifestyle",
  Triglycerides = "Triglycerides.mg.dL",
  HDL_cholesterol = "HDL.cholesterol.mg.dL",
  LDL_cholesterol = "LDL.cholesterol.mg.dL",
  Total_cholesterol = "Total.cholesterol.mg.dL."
)
trait_names <- names(source_columns)[-(1:2)]

raw <- utils::read.csv(
  input_csv,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  colClasses = "character"
)

missing_columns <- setdiff(unname(source_columns), names(raw))
if (length(missing_columns)) {
  stop(
    "Input CSV is missing required columns: ",
    paste(missing_columns, collapse = ", "),
    call. = FALSE
  )
}

dat <- raw[, unname(source_columns), drop = FALSE]
names(dat) <- names(source_columns)
dat$Unique.ID <- trimws(dat$Unique.ID)

if (anyNA(dat$Unique.ID) || any(!nzchar(dat$Unique.ID))) {
  stop("Unique.ID contains missing or blank values.", call. = FALSE)
}
if (anyDuplicated(dat$Unique.ID)) {
  duplicate_ids <- unique(dat$Unique.ID[duplicated(dat$Unique.ID)])
  stop(
    "Unique.ID must be unique; duplicated IDs include: ",
    paste(utils::head(duplicate_ids, 10), collapse = ", "),
    call. = FALSE
  )
}

dat$Lifestyle <- trimws(dat$Lifestyle)
dat$Population <- ifelse(
  dat$Lifestyle %in% c("Pastoralist", "PeriUrban", "Rural", "Non_Urban"),
  "Rural",
  ifelse(dat$Lifestyle == "Urban", "Urban", NA_character_)
)
missing_lifestyle_markers <- is.na(dat$Lifestyle) |
  dat$Lifestyle %in% c("", "NA", "NaN", "N/A")
unexpected_lifestyle <- sort(unique(dat$Lifestyle[
  is.na(dat$Population) & !missing_lifestyle_markers
]))
if (length(unexpected_lifestyle)) {
  stop(
    "Unexpected MW_scores_lifestyle values: ",
    paste(unexpected_lifestyle, collapse = ", "),
    call. = FALSE
  )
}

parse_numeric_trait <- function(x, trait_name) {
  text <- trimws(x)
  missing_marker <- is.na(text) | text %in% c("", "NA", "NaN", "N/A")
  value <- suppressWarnings(as.numeric(text))
  nonnumeric <- !missing_marker & !is.finite(value)
  if (any(nonnumeric)) {
    examples <- paste(utils::head(sort(unique(text[nonnumeric])), 8), collapse = ", ")
    warning(
      trait_name, ": converted ", sum(nonnumeric),
      " nonnumeric/censored values to NA (examples: ", examples, ").",
      call. = FALSE
    )
  }
  value[!is.finite(value)] <- NA_real_
  value
}

for (trait in trait_names) {
  dat[[trait]] <- parse_numeric_trait(dat[[trait]], trait)
}

z_scale <- function(x, trait_name, population_name) {
  observed <- is.finite(x)
  if (sum(observed) < 2L) {
    stop(
      population_name, " has fewer than two finite values for ", trait_name, ".",
      call. = FALSE
    )
  }
  trait_sd <- stats::sd(x[observed])
  if (!is.finite(trait_sd) || trait_sd == 0) {
    stop(
      population_name, " has zero or undefined SD for ", trait_name, ".",
      call. = FALSE
    )
  }
  scaled <- rep(NA_real_, length(x))
  scaled[observed] <- (x[observed] - mean(x[observed])) / trait_sd
  scaled
}

write_trait_file <- function(data, population_name, filename) {
  output <- data.frame(Unique.ID = data$Unique.ID, stringsAsFactors = FALSE)
  for (trait in trait_names) {
    output[[trait]] <- z_scale(data[[trait]], trait, population_name)
  }

  output_path <- file.path(output_dir, filename)
  utils::write.csv(output, output_path, row.names = FALSE, na = "")

  # Verify the file on disk, including its identifier handoff and z-scaling.
  check <- utils::read.csv(
    output_path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = ""
  )
  expected_columns <- c("Unique.ID", trait_names)
  if (!identical(names(check), expected_columns)) {
    stop("Written file has unexpected columns: ", output_path, call. = FALSE)
  }
  if (!identical(check$Unique.ID, output$Unique.ID)) {
    stop("UID order changed while writing: ", output_path, call. = FALSE)
  }
  for (trait in trait_names) {
    values <- check[[trait]][is.finite(check[[trait]])]
    if (abs(mean(values)) > 1e-10 || abs(stats::sd(values) - 1) > 1e-10) {
      stop(trait, " is not z-scaled in ", output_path, call. = FALSE)
    }
  }

  data.frame(
    Population = population_name,
    File = output_path,
    Rows = nrow(check),
    Triglycerides_N = sum(is.finite(check$Triglycerides)),
    HDL_cholesterol_N = sum(is.finite(check$HDL_cholesterol)),
    LDL_cholesterol_N = sum(is.finite(check$LDL_cholesterol)),
    Total_cholesterol_N = sum(is.finite(check$Total_cholesterol)),
    stringsAsFactors = FALSE
  )
}

summary_rows <- rbind(
  write_trait_file(
    dat,
    "Whole population",
    "lipid_heritability_traits_scaled_whole_population.csv"
  ),
  write_trait_file(
    dat[dat$Population == "Urban" & !is.na(dat$Population), , drop = FALSE],
    "Urban",
    "lipid_heritability_traits_scaled_urban.csv"
  ),
  write_trait_file(
    dat[dat$Population == "Rural" & !is.na(dat$Population), , drop = FALSE],
    "Rural",
    "lipid_heritability_traits_scaled_rural.csv"
  )
)

cat("Wrote and verified lipid heritability trait files:\n")
print(summary_rows, row.names = FALSE)
