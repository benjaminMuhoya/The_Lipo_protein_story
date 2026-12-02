meta_input_path <- function() project_path("data", "meta_analysis", "raw", "Meta_analysis_Frozen_April_2025.csv")

meta_require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Missing required R packages: ", paste(missing, collapse = ", "), call. = FALSE)
  invisible(packages)
}

meta_initialize <- function(packages = c("dplyr", "ggplot2")) {
  root <- find_pipeline_root()
  Sys.setenv(JULY_2026_PIPELINE_ROOT = root)
  source(file.path(root, "R", "project_helpers.R"), local = .GlobalEnv)
  source(file.path(root, "R", "figure_theme.R"), local = .GlobalEnv)
  meta_require_packages(packages)
  invisible(root)
}

meta_read_raw <- function() {
  path <- meta_input_path()
  assert_required_files(path)
  dat <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", "", " "))
  required <- c("StudyID", "Population", "N", "Biome", "Lattitude", "Region",
                "SerumLevel_mg_dL", "SL_SD_mg_dL", "HDL_Chol_mg_dL", "HDL_SD_mg_dL",
                "LDL_Chol_mg_dL", "LDL_SD_mg_dL", "study_ID_Ancestry")
  assert_columns(dat, required, "meta-analysis raw data")
  numeric_cols <- c("N", "Lattitude", "SerumLevel_mg_dL", "SL_SD_mg_dL",
                    "HDL_Chol_mg_dL", "HDL_SD_mg_dL", "LDL_Chol_mg_dL", "LDL_SD_mg_dL")
  for (column in numeric_cols) dat[[column]] <- suppressWarnings(as.numeric(dat[[column]]))
  dat$Population_original <- dat$Population
  dat$Population[dat$Population == "Framingham study"] <- "Framingham_study"
  dat$Population <- make.unique(as.character(dat$Population))
  dat$Region_clean <- clean_meta_region(dat$Region)
  dat$Biome_clean <- clean_meta_biome(dat$Biome)
  dat
}

clean_meta_region <- function(x) {
  z <- tolower(trimws(as.character(x)))
  z[z %in% c("", "na")] <- NA_character_
  map <- c("north american"="north america", "sourth america"="south america",
           "asia pacific region"="asia pacific")
  hit <- !is.na(z) & z %in% names(map)
  z[hit] <- unname(map[z[hit]])
  tools::toTitleCase(z)
}

clean_meta_biome <- function(x) {
  z <- tolower(trimws(as.character(x)))
  z[z %in% c("", "na")] <- NA_character_
  forest <- c("temperate rainforest", "temperate rainfoest", "tropical rainforest",
              "tropical rainforest?", "tropical and subtropical moist broadleaf forests",
              "subtripical rainforest", "subtropical forest", "temperate deciduous forest",
              "temperate forest")
  z[z %in% forest] <- "forest"
  z[z == "swamp forest"] <- "wetland"
  z[z %in% c("grassland", "grasslands")] <- "temperate grassland"
  z[z %in% c("tropical desert", "warm-temperate desert")] <- "desert"
  z[z %in% c("arctic tundra", "alpine/tundra", "arctic-alpine desert")] <- "tundra"
  z[z == "savannah"] <- "savanna"
  z[z == ", woodland"] <- "woodland"
  z[z %in% c("temperate shrubland/forest")] <- "temperate shrubland"
  tools::toTitleCase(z)
}

meta_dirs <- function(name) analysis_dirs(file.path("meta_analysis", name), c("figures", "tables", "logs", "diagnostics", "plot_data"))

meta_capture <- function(log_file, expr) {
  con <- file(log_file, open = "wt")
  sink(con, type = "output", split = TRUE); sink(con, type = "message")
  on.exit({sink(type = "message"); sink(type = "output"); close(con)}, add = TRUE)
  force(expr)
}

meta_write_manifest <- function(name, method_class, outputs, notes = "") {
  base <- project_path("results", "meta_analysis", name)
  diagnostic_dir <- file.path(base, "diagnostics")
  ensure_dirs(diagnostic_dir)
  diagnostic_file <- file.path(diagnostic_dir, "run_summary.csv")
  diagnostic <- data.frame(
    analysis = name, method_class = method_class,
    raw_input = sub(paste0("^", project_root(), "/"), "", meta_input_path()),
    raw_input_md5 = unname(tools::md5sum(meta_input_path())),
    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    notes = notes, stringsAsFactors = FALSE)
  utils::write.csv(diagnostic, diagnostic_file, row.names = FALSE)
  outputs <- unique(c(outputs, diagnostic_file))
  tab <- data.frame(analysis = name, method_class = method_class,
                    source = "scripts/original/meta_analysis_attached.R",
                    generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                    output = sub(paste0("^", base, "/"), "", outputs), notes = notes,
                    stringsAsFactors = FALSE)
  utils::write.csv(tab, file.path(base, "analysis_manifest.csv"), row.names = FALSE)
}

meta_traits <- data.frame(
  trait = c("HDL", "LDL", "Total Cholesterol"),
  mean_col = c("HDL_Chol_mg_dL", "LDL_Chol_mg_dL", "SerumLevel_mg_dL"),
  sd_col = c("HDL_SD_mg_dL", "LDL_SD_mg_dL", "SL_SD_mg_dL"),
  color = c("#35A08E", "#FDD262", "#8D6A9F"), stringsAsFactors = FALSE)

weighted_group_analysis <- function(dat, grouping, min_rows = 2L) {
  pieces <- lapply(seq_len(nrow(meta_traits)), function(i) {
    tr <- meta_traits[i, ]
    x <- data.frame(group = dat[[grouping]], value = dat[[tr$mean_col]], N = dat$N)
    x <- x[stats::complete.cases(x) & x$N > 0, ]
    counts <- table(x$group)
    keep <- names(counts[counts >= min_rows])
    x <- x[x$group %in% keep, ]
    if (nrow(x) < 3 || length(unique(x$group)) < 2) return(NULL)
    fit <- stats::lm(value ~ group, data = x, weights = N)
    sm <- summary(fit)
    co <- as.data.frame(sm$coefficients)
    co$term <- rownames(co); rownames(co) <- NULL
    names(co)[1:4] <- c("estimate", "std_error", "statistic", "p_value")
    co$ci_lower <- co$estimate - stats::qt(.975, fit$df.residual) * co$std_error
    co$ci_upper <- co$estimate + stats::qt(.975, fit$df.residual) * co$std_error
    co$trait <- tr$trait; co$model <- paste0(tr$mean_col, " ~ ", grouping, "; weights=N")
    co$n_population_rows <- nrow(x); co$total_participants <- sum(x$N); co$r_squared <- sm$r.squared
    a <- stats::anova(fit)
    co$omnibus_f <- a$`F value`[1]; co$omnibus_p <- a$`Pr(>F)`[1]
    co
  })
  dplyr::bind_rows(pieces)
}

weighted_group_summary <- function(dat, grouping) {
  dplyr::bind_rows(lapply(seq_len(nrow(meta_traits)), function(i) {
    tr <- meta_traits[i, ]
    x <- data.frame(group = dat[[grouping]], value = dat[[tr$mean_col]], N = dat$N)
    x <- x[stats::complete.cases(x) & x$N > 0, ]
    x |>
      dplyr::group_by(group) |>
      dplyr::summarise(trait = tr$trait, population_rows = dplyr::n(), total_participants = sum(N),
                       weighted_mean = stats::weighted.mean(value, N),
                       between_population_sd = stats::sd(value),
                       weighted_se = sqrt(sum(N * (value - weighted.mean(value, N))^2) / sum(N)) / sqrt(dplyr::n()),
                       .groups = "drop")
  }))
}
