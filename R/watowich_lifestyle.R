# Turkana rules from mwatowich/Multi-population_lifestyle_scales,
# revision d6efdb04eec2498bcb1167f31a7ccb55b6883271.
watowich_response <- function(x) {
  x <- tolower(trimws(as.character(x)))
  x[x == ""] <- NA_character_
  x
}

watowich_yes_no <- function(x) {
  unname(c(yes = 1, no = 0)[watowich_response(x)])
}

watowich_mean <- function(...) {
  x <- rowMeans(cbind(...), na.rm = TRUE)
  x[is.nan(x)] <- NA_real_
  x
}

watowich_frequency <- function(x, daily_multiple = FALSE) {
  x <- watowich_response(x)
  x[x %in% c(">2 times per week", "2+ times per week")] <- "more than 2 times per week"
  if (daily_multiple) x[x == "more than 2 times per day"] <- "everyday"
  levels <- c("never", "rarely", "1-2 times per week", "more than 2 times per week", "everyday")
  (match(x, levels) - 1) / 4
}

watowich_site_key <- function(x) {
  key <- gsub("[^[:alnum:]]", "", watowich_response(x))
  key[key == ""] <- NA_character_
  key
}

watowich_coordinates <- function(cohort, locations) {
  assert_columns(locations, "Sampling.location", "site-coordinate lookup")
  if (all(c("median_latitude", "median_longitude", "coordinate_qc_pass") %in% names(locations))) {
    locations <- locations[!is.na(locations$coordinate_qc_pass) &
                             as.logical(locations$coordinate_qc_pass), , drop = FALSE]
    locations$Y_latitude <- locations$median_latitude
    locations$X_longitude <- locations$median_longitude
  }
  assert_columns(locations, c("Y_latitude", "X_longitude"), "site-coordinate lookup")
  key <- watowich_site_key(locations$Sampling.location)
  normalized <- if ("Standardized_name" %in% names(locations)) locations$Standardized_name else locations$Sampling.location
  lat <- as.numeric(locations$Y_latitude)
  lon <- as.numeric(locations$X_longitude)
  valid <- !is.na(key) & !is.na(normalized) & is.finite(lat) & abs(lat) <= 90 &
    is.finite(lon) & abs(lon) <= 180 & (lat != 0 | lon != 0)
  lookup <- unique(data.frame(key = key[valid], location = normalized[valid],
                              latitude = lat[valid], longitude = lon[valid]))
  if (anyDuplicated(lookup$key)) stop("Conflicting coordinates or names for a sampling site", call. = FALSE)
  lookup[match(watowich_site_key(cohort$Sampling.location), lookup$key), , drop = FALSE]
}

watowich_density <- function(sites, grid) {
  assert_columns(grid, c("x", "y", "gpw_v4_population_density_rev11_2020_2pt5_min"), "published GPW raster")
  grid <- grid[is.finite(grid$x) & is.finite(grid$y) &
                 grid$x > min(sites$longitude) & grid$x < max(sites$longitude), , drop = FALSE]
  vapply(seq_len(nrow(sites)), function(i) {
    x <- sites$longitude[i]
    y <- sites$latitude[i]
    near <- grid[abs(grid$x - x) < .1 & abs(grid$y - y) < .1, , drop = FALSE]
    if (!nrow(near)) return(NA_real_)
    # The Haversine term is monotonic in distance on this neighborhood.
    rad <- pi / 180
    distance <- sin((near$y - y) * rad / 2)^2 +
      cos(y * rad) * cos(near$y * rad) * sin((near$x - x) * rad / 2)^2
    as.numeric(near$gpw_v4_population_density_rev11_2020_2pt5_min[which.min(distance)])
  }, numeric(1))
}

watowich_urbanicity <- function(cohort, coordinates, grid, nonwage) {
  sites <- unique(coordinates[!is.na(coordinates$location), c("location", "latitude", "longitude")])
  if (!nrow(sites)) stop("No cohort sampling sites matched the coordinate lookup", call. = FALSE)
  if (anyDuplicated(sites$location)) stop("A standardized site has multiple coordinate pairs", call. = FALSE)
  sites$density <- watowich_density(sites, grid)
  bins <- c(0, 100, 200, 300, 400, 500, 1000, 2000, 3000, 4000, 6000,
            8000, 10000, 15000, 20000, Inf)
  sites$density_points <- cut(sites$density, bins, labels = FALSE, right = FALSE) * 10 / (length(bins) - 1)
  occupation <- watowich_response(cohort$Main.subsistence.activity)
  occupation[occupation == "other/not answered"] <- NA_character_
  education <- watowich_response(cohort$Highest.education.level)
  education[education == "other/not answered"] <- NA_character_
  educated <- ifelse(is.na(education), NA_real_, as.numeric(education != "none"))
  age <- suppressWarnings(as.numeric(cohort$Age))
  items <- data.frame(
    location = coordinates$location,
    sex = cohort$Sex,
    not_wage = ifelse(is.na(occupation), NA_real_, as.numeric(occupation %in% nonwage)),
    toilet = watowich_yes_no(cohort$Presence.of.flush.toilet.),
    electricity = watowich_yes_no(cohort$Presence.of.electricity.),
    tv = watowich_yes_no(cohort$Presence.of.television.set.),
    phone = watowich_yes_no(cohort$Presence.of.mobile.phone.),
    educated_over_40 = ifelse(age > 40, educated, NA_real_),
    educated_40_or_under = ifelse(age <= 40, educated, NA_real_)
  )
  summary <- dplyr::filter(items, !is.na(location)) |>
    dplyr::group_by(location) |>
    dplyr::summarise(
      n = sum(!is.na(sex)),
      dplyr::across(not_wage:educated_40_or_under, ~mean(.x, na.rm = TRUE)),
      .groups = "drop"
    )
  sites <- dplyr::left_join(sites, summary, by = "location")
  sites$urbanicity <- with(sites, round(density_points + 10 * (1 - not_wage) +
                                        5 * (toilet + electricity + tv + phone) +
                                        10 * (educated_over_40 + educated_40_or_under), 3))
  sites$urbanicity[is.na(sites$n) | sites$n < 5 | !is.finite(sites$urbanicity)] <- NA_real_
  sites
}

calculate_watowich_lifestyle <- function(cohort, coordinates, grid) {
  fields <- c("Sampling.location", "Age", "Sex", "Main.subsistence.activity", "Milk.frequency",
              "Number.of.rooms.in.the.household", "Number.of.household.members",
              "Presence.of.a.finished.floor.", "Presence.of.an.iron.concrete.or.slate.roof.",
              "Presence.of.electricity.", "Presence.of.flush.toilet.", "Does.the.household.have.indoor.tap.water.",
              "Presence.of.television.set.", "Presence.of.mobile.phone.", "Does.the.household.cook.with.gas.",
              "Does.the.household.drink.treated.or.boiled.water.", "Highest.education.level",
              "What.languages.do.you.speak._corrected", "Blood.diet.frequency", "Milk.fresh.or.fermented.",
              "Does.your.household.use.salt.frequency", "Does.your.household.use.added.sugar.frequency",
              "Does.your.household.use.cooking.oil.frequency")
  assert_columns(cohort, fields, "merged Turkana questionnaire")

  milk <- watowich_response(cohort$Milk.frequency)
  occupation <- watowich_response(cohort$Main.subsistence.activity)
  subsistence_activities <- c("animal keeping", "herding", "gathering", "farming", "fishing",
                              "other subsistence", "hunting and gathering",
                              "hunting and gathering, animal keeping")
  rural <- coordinates$latitude > 1.4
  urban <- coordinates$latitude < 1.4
  lodwar <- watowich_site_key(cohort$Sampling.location) == "lodwar"
  lifestyle <- dplyr::case_when(
    rural & !lodwar & occupation == "animal keeping" & milk == "everyday" ~ "Pastoralist",
    urban | lodwar ~ "Urban",
    rural & !lodwar & milk != "everyday" ~ "PeriUrban"
  )
  subsistence <- dplyr::case_when(
    occupation %in% subsistence_activities ~ 0,
    occupation == "formal employment" ~ 1,
    !is.na(occupation) ~ .5
  )

  rooms <- suppressWarnings(as.numeric(cohort$Number.of.rooms.in.the.household))
  residents <- suppressWarnings(as.numeric(cohort$Number.of.household.members))
  room_score <- as.numeric(rooms > 1)
  floor_score <- watowich_yes_no(cohort$Presence.of.a.finished.floor.)
  roof <- watowich_yes_no(cohort$Presence.of.an.iron.concrete.or.slate.roof.)
  electricity <- watowich_yes_no(cohort$Presence.of.electricity.)
  toilet <- watowich_yes_no(cohort$Presence.of.flush.toilet.)
  tap_water <- watowich_yes_no(cohort$Does.the.household.have.indoor.tap.water.)
  phone <- watowich_yes_no(cohort$Presence.of.mobile.phone.)
  tv <- watowich_yes_no(cohort$Presence.of.television.set.)
  gas <- watowich_yes_no(cohort$Does.the.household.cook.with.gas.)
  treated_water <- watowich_yes_no(cohort$Does.the.household.drink.treated.or.boiled.water.)
  h_sol <- watowich_mean(room_score, floor_score, roof, electricity, toilet, tap_water)
  # The published material-wealth script gives unrecognized electricity responses one point.
  material_wealth <- watowich_mean(floor_score, roof, dplyr::coalesce(electricity, 1),
                                   tv, phone, toilet, gas, tap_water, treated_water,
                                   room_score, as.numeric(residents / rooms <= 2))

  education <- watowich_response(cohort$Highest.education.level)
  education_score <- dplyr::case_when(
    grepl("none", education) ~ 0,
    grepl("primary", education) ~ 1/3,
    grepl("secondary", education) ~ 2/3,
    grepl("tertiary", education) ~ 1
  )
  language <- watowich_response(cohort$What.languages.do.you.speak._corrected)
  language_score <- dplyr::case_when(
    grepl("english", language) ~ 1,
    grepl("swahili", language) ~ .5,
    grepl("turkana", language) ~ 0
  )
  blood <- watowich_response(cohort$Blood.diet.frequency)
  if ("Blood.diet.frequency_continuity" %in% names(cohort)) {
    blood <- dplyr::coalesce(blood, watowich_response(cohort$Blood.diet.frequency_continuity))
  }
  blood[blood == "2 times per week"] <- "1-2 times per week"
  fermented <- unname(c(fresh = 0, fermented = 1, both = 1)[watowich_response(cohort$Milk.fresh.or.fermented.)])
  traditional_diet <- watowich_mean(watowich_frequency(blood),
                                    watowich_frequency(milk, daily_multiple = TRUE), fermented)
  market_diet <- watowich_mean(watowich_frequency(cohort$Does.your.household.use.salt.frequency),
                               watowich_frequency(cohort$Does.your.household.use.added.sugar.frequency),
                               watowich_frequency(cohort$Does.your.household.use.cooking.oil.frequency))
  sites <- watowich_urbanicity(cohort, coordinates, grid,
                              setdiff(subsistence_activities, "other subsistence"))
  scores <- data.frame(
    MW_scores_lifestyle = lifestyle,
    MW_scores_h_sol = h_sol,
    MW_scores_material_wealth = material_wealth,
    MW_scores_subsistence = subsistence,
    MW_scores_acculturation_score = watowich_mean(education_score, language_score),
    MW_scores_traditional_diet_score = traditional_diet,
    MW_scores_market_diet_index = market_diet,
    MW_scores_location_urbanicity = sites$urbanicity[match(coordinates$location, sites$location)]
  )
  list(scores = scores, sites = sites)
}
