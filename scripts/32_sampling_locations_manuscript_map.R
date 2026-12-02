.file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)

root <- if (length(.file_arg)) {
  dirname(dirname(normalizePath(sub("^--file=", "", .file_arg[1]))))
} else {
  normalizePath(getwd())
}

# -----------------------------------------------------------------------------
# Packages, project palette, inputs, and outputs
# -----------------------------------------------------------------------------

required <- c(
  "sf", "terra", "dplyr", "ggplot2", "ggrepel", "ggspatial", "geodata",
  "rnaturalearth", "rnaturalearthdata", "scales", "scatterpie", "ggnewscale"
)
missing <- required[
  !vapply(required, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing)) {
  stop(
    "Install required R packages before running:\ninstall.packages(c(",
    paste(sprintf("'%s'", missing), collapse = ", "),
    "))",
    call. = FALSE
  )
}

palette_path <- file.path(root, "R", "palettes_and_labels.R")
figure_theme_path <- file.path(root, "R", "figure_theme.R")
if (!file.exists(palette_path)) {
  stop("Project palette file not found: ", palette_path, call. = FALSE)
}
sys.source(palette_path, envir = environment())
sys.source(figure_theme_path, envir = environment())
if (!exists("RURAL_COLOR") || !exists("URBAN_COLOR")) {
  stop("RURAL_COLOR or URBAN_COLOR is absent from the project palette.", call. = FALSE)
}
message("Project Rural colour: ", RURAL_COLOR)
message("Project Urban colour: ", URBAN_COLOR)

# Map-only warm neutral system. The established blue water fill is retained.
MAP_BACKGROUND <- "#FDFCFB"
MAP_LAND_LIGHT <- "#FDFCFB"
MAP_LAND_SHADOW <- "#FAF8F5"
MAP_BORDER <- "#C8B9A3"
MAP_TEXT <- "#292621"
MAP_WATER <- "#ECF7F9"
MAP_LAKE <- "#D8EEF4"

input_path <- Sys.getenv(
  "SAMPLING_LOCATION_INPUT",
  unset = file.path(
    root, "results", "environmental_linkage", "tables",
    "location_reconciliation_all_participants.csv"
  )
)
if (!file.exists(input_path)) {
  stop("Participant location table not found: ", input_path, call. = FALSE)
}

out_dir <- file.path(root, "results", "sampling_location_map")
fig_dir <- file.path(out_dir, "figures")
table_dir <- file.path(out_dir, "tables")
cache_dir <- file.path(out_dir, "map_data_cache")
invisible(lapply(
  c(out_dir, fig_dir, table_dir, cache_dir),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
))

png_path <- file.path(fig_dir, "sampling_locations_kenya_context_map.png")
pdf_path <- file.path(fig_dir, "sampling_locations_kenya_context_map.pdf")

# -----------------------------------------------------------------------------
# Participant-level classification and site aggregation
# -----------------------------------------------------------------------------

dat <- utils::read.csv(
  input_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

find_column <- function(x, candidates, label) {
  normalize <- function(z) gsub("[^a-z0-9]", "", tolower(z))
  hit <- match(normalize(candidates), normalize(names(x)), nomatch = 0L)
  hit <- hit[hit > 0L]
  if (!length(hit)) {
    stop(
      "Could not identify the ", label, " column. Available columns: ",
      paste(names(x), collapse = ", "),
      call. = FALSE
    )
  }
  names(x)[hit[1]]
}

location_col <- find_column(
  dat,
  c("Sampling.location", "sampling_location", "sampling location", "location"),
  "sampling-location"
)
latitude_col <- find_column(
  dat,
  c("Y_latitude", "latitude", "Latitude", "lat", "GPS.latitude", "y"),
  "latitude"
)
longitude_col <- find_column(
  dat,
  c("X_longitude", "longitude", "Longitude", "lon", "long", "lng", "x"),
  "longitude"
)
lifestyle_col <- find_column(
  dat,
  c(
    "lifestyle_group_MW", "MW_scores_lifestyle_2", "lifestyle_2",
    "lifestyle", "Lifestyle", "urban_rural", "residence", "group"
  ),
  "Rural-versus-Urban lifestyle"
)

locations <- dat |>
  dplyr::transmute(
    sampling_location = trimws(as.character(.data[[location_col]])),
    latitude = suppressWarnings(as.numeric(.data[[latitude_col]])),
    longitude = suppressWarnings(as.numeric(.data[[longitude_col]])),
    lifestyle_original = trimws(as.character(.data[[lifestyle_col]]))
  ) |>
  dplyr::mutate(
    sampling_location = dplyr::na_if(sampling_location, ""),
    lifestyle_clean = gsub("[^a-z0-9]", "", tolower(lifestyle_original)),
    lifestyle_group = dplyr::case_when(
      lifestyle_clean %in% c(
        "rural", "nonurban", "nonurb", "pastoralist", "periurban",
        "nonurbanrural"
      ) ~ "Rural",
      lifestyle_clean %in% c("urban", "city") ~ "Urban",
      TRUE ~ NA_character_
    ),
    coordinate_valid = is.finite(latitude) & is.finite(longitude) &
      dplyr::between(latitude, -90, 90) &
      dplyr::between(longitude, -180, 180)
  )

unclassified_values <- locations |>
  dplyr::filter(
    !is.na(sampling_location), coordinate_valid, is.na(lifestyle_group)
  ) |>
  dplyr::mutate(
    lifestyle_original = dplyr::if_else(
      is.na(lifestyle_original) | lifestyle_original == "",
      "<missing>",
      lifestyle_original
    )
  ) |>
  dplyr::count(lifestyle_original, name = "participant_rows", sort = TRUE)

utils::write.csv(
  unclassified_values,
  file.path(table_dir, "unclassified_lifestyle_values.csv"),
  row.names = FALSE
)
if (nrow(unclassified_values)) {
  warning(
    sum(unclassified_values$participant_rows),
    " participant record(s) have unresolved lifestyle classifications; ",
    "they are reported but excluded from pie slices.",
    call. = FALSE
  )
}

sites <- locations |>
  dplyr::filter(!is.na(sampling_location), coordinate_valid) |>
  dplyr::group_by(sampling_location) |>
  dplyr::summarise(
    latitude = stats::median(latitude),
    longitude = stats::median(longitude),
    participant_rows = dplyr::n(),
    rural_n = sum(lifestyle_group == "Rural", na.rm = TRUE),
    urban_n = sum(lifestyle_group == "Urban", na.rm = TRUE),
    unclassified_n = sum(is.na(lifestyle_group)),
    .groups = "drop"
  ) |>
  dplyr::mutate(total_n = rural_n + urban_n)

if (!nrow(sites) || !any(sites$total_n > 0)) {
  stop("No classified participants with valid named locations were found.", call. = FALSE)
}

audit <- data.frame(
  input_file = input_path,
  participant_rows = nrow(locations),
  rows_with_named_valid_coordinates = sum(
    !is.na(locations$sampling_location) & locations$coordinate_valid
  ),
  sampling_locations = nrow(sites),
  classified_rural = sum(locations$lifestyle_group == "Rural", na.rm = TRUE),
  classified_urban = sum(locations$lifestyle_group == "Urban", na.rm = TRUE),
  unresolved_lifestyle = sum(is.na(locations$lifestyle_group)),
  location_column = location_col,
  latitude_column = latitude_col,
  longitude_column = longitude_col,
  lifestyle_column = lifestyle_col,
  rural_color = RURAL_COLOR,
  urban_color = URBAN_COLOR,
  stringsAsFactors = FALSE
)
utils::write.csv(
  audit,
  file.path(table_dir, "sampling_location_coordinate_audit.csv"),
  row.names = FALSE
)
utils::write.csv(
  sites,
  file.path(table_dir, "sampling_location_map_sites.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# Cached administrative and hydrographic inputs
# -----------------------------------------------------------------------------

county_url <- paste0(
  "https://github.com/wmgeolab/geoBoundaries/raw/9469f09/",
  "releaseData/gbOpen/KEN/ADM1/geoBoundaries-KEN-ADM1.geojson"
)
county_path <- file.path(cache_dir, "geoBoundaries-KEN-ADM1.geojson")
if (!file.exists(county_path)) {
  message("Downloading and caching Kenya ADM1 county boundaries...")
  utils::download.file(county_url, county_path, mode = "wb", quiet = FALSE)
}

lakes_url <- paste0(
  "https://naciscdn.org/naturalearth/10m/physical/ne_10m_lakes.zip"
)
lakes_zip <- file.path(cache_dir, "ne_10m_lakes.zip")
lakes_dir <- file.path(cache_dir, "ne_10m_lakes")
lakes_shp <- file.path(lakes_dir, "ne_10m_lakes.shp")
if (!file.exists(lakes_shp)) {
  if (!file.exists(lakes_zip)) {
    message("Downloading and caching Natural Earth lakes...")
    utils::download.file(lakes_url, lakes_zip, mode = "wb", quiet = FALSE)
  }
  dir.create(lakes_dir, recursive = TRUE, showWarnings = FALSE)
  utils::unzip(lakes_zip, exdir = lakes_dir)
}

rivers_url <- paste0(
  "https://naciscdn.org/naturalearth/10m/physical/",
  "ne_10m_rivers_lake_centerlines.zip"
)
rivers_zip <- file.path(cache_dir, "ne_10m_rivers_lake_centerlines.zip")
rivers_dir <- file.path(cache_dir, "ne_10m_rivers_lake_centerlines")
rivers_shp <- file.path(rivers_dir, "ne_10m_rivers_lake_centerlines.shp")
if (!file.exists(rivers_shp)) {
  if (!file.exists(rivers_zip)) {
    message("Downloading and caching Natural Earth rivers...")
    utils::download.file(rivers_url, rivers_zip, mode = "wb", quiet = FALSE)
  }
  dir.create(rivers_dir, recursive = TRUE, showWarnings = FALSE)
  utils::unzip(rivers_zip, exdir = rivers_dir)
}

relief_url <- "https://naciscdn.org/naturalearth/10m/raster/SR_LR.zip"
relief_zip <- file.path(cache_dir, "SR_LR.zip")
relief_dir <- file.path(cache_dir, "natural_earth_shaded_relief")
relief_tif <- file.path(relief_dir, "SR_LR.tif")
if (!file.exists(relief_tif)) {
  if (!file.exists(relief_zip)) {
    message("Downloading and caching Natural Earth grayscale shaded relief...")
    utils::download.file(relief_url, relief_zip, mode = "wb", quiet = FALSE)
  }
  dir.create(relief_dir, recursive = TRUE, showWarnings = FALSE)
  utils::unzip(relief_zip, exdir = relief_dir)
}
if (!file.exists(relief_tif)) {
  stop("Natural Earth shaded-relief TIFF was not found after extraction.", call. = FALSE)
}

counties <- sf::st_read(county_path, quiet = TRUE) |>
  sf::st_make_valid()
county_name_candidates <- c("shapeName", "COUNTY", "county", "ADM1_EN", "NAME_1")
county_name_field <- intersect(county_name_candidates, names(counties))[1]
if (is.na(county_name_field)) {
  stop("Could not identify the Kenya county-name field.", call. = FALSE)
}
county_values <- sort(unique(trimws(as.character(counties[[county_name_field]]))))
turkana_value <- county_values[
  tolower(county_values) %in% c("turkana", "turkana county")
]
if (length(turkana_value) != 1L) {
  stop(
    "Expected exactly one Turkana county value; found: ",
    paste(turkana_value, collapse = ", "),
    call. = FALSE
  )
}
message("County field/value: ", county_name_field, " = ", turkana_value)
turkana <- counties[
  trimws(as.character(counties[[county_name_field]])) == turkana_value,
]
other_counties <- counties[
  trimws(as.character(counties[[county_name_field]])) != turkana_value,
]

context_names <- c(
  "Kenya", "Uganda", "United Republic of Tanzania",
  "South Sudan", "Ethiopia", "Somalia", "Somaliland", "Eritrea", "Djibouti",
  "Sudan", "Yemen", "Saudi Arabia"
)
countries_all <- rnaturalearth::ne_countries(
  scale = "medium",
  returnclass = "sf"
) |>
  sf::st_make_valid()
country_field <- if ("admin" %in% names(countries_all)) "admin" else "sovereignt"
countries <- countries_all[
  as.character(countries_all[[country_field]]) %in% context_names,
]
countries$map_name <- as.character(countries[[country_field]])
countries$map_name[countries$map_name == "United Republic of Tanzania"] <-
  "Tanzania"
kenya <- countries[countries$map_name == "Kenya",]
neighbors <- countries[countries$map_name != "Kenya",]

# Whole-Kenya frame expanded north and east to show the Horn of Africa.
# Keep the western edge fixed and move the southern edge only slightly.
regional_bbox_wgs84 <- c(xmin = 31.6, ymin = -6.4, xmax = 51.6, ymax = 17.5)
message(
  "Regional bounding box (WGS84): ",
  paste(names(regional_bbox_wgs84), regional_bbox_wgs84, sep = "=", collapse = ", ")
)
region_wgs84 <- sf::st_as_sfc(sf::st_bbox(
  regional_bbox_wgs84,
  crs = sf::st_crs(4326)
))
countries <- suppressWarnings(sf::st_crop(countries, sf::st_bbox(region_wgs84)))
kenya <- suppressWarnings(sf::st_crop(kenya, sf::st_bbox(region_wgs84)))
neighbors <- suppressWarnings(sf::st_crop(neighbors, sf::st_bbox(region_wgs84)))

# Stable standard projection already used successfully for the regional map.
map_crs <- sf::st_crs(3857)
if (is.na(map_crs)) {
  stop("EPSG:3857 is unavailable in the installed PROJ database.", call. = FALSE)
}
message("Map CRS: EPSG:3857 — WGS 84 / Pseudo-Mercator")

region_p <- sf::st_transform(region_wgs84, map_crs)
region_box <- sf::st_bbox(region_p)
x_limits <- as.numeric(region_box[c("xmin", "xmax")])
y_limits <- as.numeric(region_box[c("ymin", "ymax")])
x_range <- diff(x_limits)
y_range <- diff(y_limits)

countries_p <- sf::st_transform(countries, map_crs)
kenya_p <- sf::st_transform(kenya, map_crs)
neighbors_p <- sf::st_transform(neighbors, map_crs)
counties_p <- sf::st_transform(counties, map_crs)
other_counties_p <- sf::st_transform(other_counties, map_crs)
turkana_p <- sf::st_transform(turkana, map_crs)

site_sf <- sf::st_as_sf(
  sites,
  coords = c("longitude", "latitude"),
  crs = 4326,
  remove = FALSE
)
sites_inside_kenya <- lengths(sf::st_intersects(site_sf, counties)) > 0L
outside_kenya <- sites[!sites_inside_kenya,]
utils::write.csv(
  outside_kenya,
  file.path(table_dir, "sampling_locations_outside_kenya.csv"),
  row.names = FALSE
)
if (nrow(outside_kenya)) {
  warning(
    nrow(outside_kenya),
    " valid sampling location(s) fall outside Kenya and are retained if in frame: ",
    paste(outside_kenya$sampling_location, collapse = ", "),
    call. = FALSE
  )
}

sites_p <- sf::st_transform(site_sf, map_crs)
site_xy <- sf::st_coordinates(sites_p)
pie_sites <- sites_p |>
  sf::st_drop_geometry() |>
  dplyr::mutate(map_x = site_xy[, "X"], map_y = site_xy[, "Y"]) |>
  dplyr::filter(
    total_n > 0,
    dplyr::between(map_x, x_limits[1], x_limits[2]),
    dplyr::between(map_y, y_limits[1], y_limits[2])
  )

# Circle area is proportional to the number of classified participants at the
# location. Radius therefore scales with the square root of total N.
maximum_pie_radius <- min(x_range, y_range) * 0.014
pie_sites$pie_radius <- maximum_pie_radius *
  sqrt(pie_sites$total_n / max(pie_sites$total_n))

# -----------------------------------------------------------------------------
# Lakes and grayscale terrain
# -----------------------------------------------------------------------------

lakes <- sf::st_read(lakes_shp, quiet = TRUE) |>
  sf::st_make_valid()
lakes <- suppressWarnings(sf::st_crop(lakes, sf::st_bbox(region_wgs84)))
lakes_p <- sf::st_transform(lakes, map_crs)
if (!nrow(lakes_p)) {
  stop("No Natural Earth lakes overlap the regional extent.", call. = FALSE)
}

rivers <- sf::st_read(rivers_shp, quiet = TRUE) |>
  sf::st_make_valid()
river_name_field <- intersect(c("name", "name_en", "NAME", "Name"), names(rivers))[1]
if (is.na(river_name_field)) {
  stop("Could not identify the Natural Earth river-name field.", call. = FALSE)
}
nile <- rivers[
  grepl("nile", as.character(rivers[[river_name_field]]), ignore.case = TRUE),
]
nile <- suppressWarnings(sf::st_crop(nile, sf::st_bbox(region_wgs84)))
nile_p <- sf::st_transform(nile, map_crs)
if (!nrow(nile_p)) {
  stop("No named Nile river segments overlap the regional extent.", call. = FALSE)
}

message("Loading cached Natural Earth grayscale shaded relief...")
relief_raw <- terra::rast(relief_tif)
if (terra::nlyr(relief_raw) > 1L) {
  relief_raw <- terra::mean(relief_raw)
}
names(relief_raw) <- "hillshade"
relief_raw <- terra::crop(
  relief_raw,
  terra::ext(
    regional_bbox_wgs84[["xmin"]], regional_bbox_wgs84[["xmax"]],
    regional_bbox_wgs84[["ymin"]], regional_bbox_wgs84[["ymax"]]
  )
)
hillshade <- terra::project(
  relief_raw,
  map_crs$wkt,
  method = "bilinear",
  res = 2500
)
hillshade <- terra::crop(hillshade, terra::vect(region_p))

regional_land <- sf::st_union(countries_p)
hillshade <- terra::mask(
  hillshade,
  terra::vect(regional_land)
)
hillshade <- terra::mask(
  hillshade,
  terra::vect(lakes_p),
  inverse = TRUE,
  touches = FALSE
)
relief_range <- as.numeric(terra::minmax(hillshade))
if (any(!is.finite(relief_range))) {
  stop("The grayscale terrain raster has an invalid value range.", call. = FALSE)
}
message("Mapped relief range: ", paste(round(relief_range), collapse = "–"))
hillshade_df <- as.data.frame(hillshade, xy = TRUE, na.rm = TRUE)
names(hillshade_df) <- c("x", "y", "hillshade")

# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# Static manuscript figure
# -----------------------------------------------------------------------------

pie_border_argument <- if (
  utils::packageVersion("ggplot2") >= base::numeric_version("3.4.0")
) list(linewidth = 0) else list(size = 0)

pie_layer <- do.call(
  scatterpie::geom_scatterpie,
  c(
    list(
      mapping = ggplot2::aes(x = map_x, y = map_y, r = pie_radius),
      data = pie_sites,
      cols = c("rural_n", "urban_n"),
      color = NA,
      alpha = 1
    ),
    pie_border_argument
  )
)

map_plot <- ggplot2::ggplot() +
  ggplot2::annotate(
    "rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
    fill = MAP_WATER
  ) +
  ggplot2::geom_raster(
    data = hillshade_df,
    mapping = ggplot2::aes(x = x, y = y, fill = hillshade),
    interpolate = FALSE
  ) +
  ggplot2::scale_fill_gradient(
    low = MAP_LAND_LIGHT,
    high = MAP_LAND_SHADOW,
    guide = "none"
  ) +
  ggplot2::geom_sf(
    data = lakes_p,
    fill = MAP_LAKE,
    color = MAP_BORDER,
    linewidth = 0.30
  ) +
  ggplot2::geom_sf(
    data = nile_p,
    color = MAP_WATER,
    linewidth = 0.65,
    lineend = "round"
  ) +
  ggplot2::geom_sf(
    data = neighbors_p,
    fill = NA,
    color = MAP_BORDER,
    linewidth = 0.34,
    alpha = 0.80
  ) +
  ggplot2::geom_sf(
    data = other_counties_p,
    fill = NA,
    color = MAP_BORDER,
    linewidth = 0.20,
    alpha = 0.62
  ) +
  ggplot2::geom_sf(
    data = turkana_p,
    fill = NA,
    color = MAP_TEXT,
    linewidth = 0.45,
    linetype = "solid",
    linejoin = "round"
  ) +
  ggnewscale::new_scale_fill() +
  pie_layer +
  ggplot2::scale_fill_manual(
    values = c(rural_n = RURAL_COLOR, urban_n = URBAN_COLOR),
    breaks = c("rural_n", "urban_n"),
    labels = c("Rural", "Urban"),
    guide = "none"
  ) +
  # Invisible points reproduce the pie-area mapping and train only the
  # participant-count size legend; the visible map symbols remain pies.
  ggplot2::geom_point(
    data = pie_sites,
    mapping = ggplot2::aes(x = map_x, y = map_y, size = total_n),
    inherit.aes = FALSE,
    alpha = 0,
    show.legend = TRUE
  ) +
  ggplot2::scale_size_area(
    name = "No. of Participants",
    max_size = 10,
    breaks = c(10, 25, 50, 100, 300),
    limits = c(0, max(pie_sites$total_n))
  ) +
  ggplot2::guides(
    size = ggplot2::guide_legend(
      title.position = "top",
      override.aes = list(
        alpha = 1, shape = 21, color = MAP_TEXT, fill = MAP_BACKGROUND,
        stroke = 0.55
      )
    )
  ) +
  ggplot2::coord_sf(
    crs = map_crs,
    xlim = x_limits,
    ylim = y_limits,
    expand = FALSE,
    datum = NA,
    clip = "on"
  ) +
  ggplot2::labs(x = NULL, y = NULL) +
  theme_publication_void(base_size = 11) +
  ggplot2::theme(
    panel.background = ggplot2::element_rect(fill = MAP_BACKGROUND, color = NA),
    plot.background = ggplot2::element_rect(fill = MAP_BACKGROUND, color = NA),
    axis.title = ggplot2::element_blank(),
    legend.position = c(0.84, 0.13),
    legend.direction = "vertical",
    legend.box = "vertical",
    legend.box.just = "left",
    legend.background = ggplot2::element_rect(
      fill = MAP_BACKGROUND, color = MAP_BORDER, linewidth = 0.35
    ),
    legend.title = ggplot2::element_text(
      size = 9.2, face = "bold", color = MAP_TEXT, hjust = 0.5
    ),
    legend.text = ggplot2::element_text(size = 8.5, color = MAP_TEXT),
    legend.key = ggplot2::element_rect(fill = MAP_BACKGROUND, color = NA),
    legend.margin = ggplot2::margin(t = 5, r = 7, b = 5, l = 7),
    legend.spacing.x = grid::unit(0.18, "cm"),
    plot.margin = ggplot2::margin(5, 5, 2, 5)
  )

# -----------------------------------------------------------------------------
# Export and run summary
# -----------------------------------------------------------------------------

ggplot2::ggsave(
  filename = png_path,
  plot = map_plot,
  width = 10.8,
  height = 9.2,
  dpi = 600,
  bg = MAP_BACKGROUND
)
ggplot2::ggsave(
  filename = pdf_path,
  plot = map_plot,
  width = 10.8,
  height = 9.2,
  device = grDevices::cairo_pdf,
  bg = MAP_BACKGROUND
)

message("Sampling locations plotted: ", nrow(pie_sites))
message("Sampling locations outside Kenya: ", nrow(outside_kenya))
message("Unresolved lifestyle classifications: ", sum(sites$unclassified_n))
message("PNG saved to: ", png_path)
message("PDF saved to: ", pdf_path)
