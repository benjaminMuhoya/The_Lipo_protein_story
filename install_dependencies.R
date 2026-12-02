cran_packages <- c(
  "broom", "compositions", "dplyr", "emmeans", "forcats", "geodata", "ggnewscale",
  "ggplot2", "ggpubr", "ggrepel", "ggsci", "ggspatial", "glue", "gridExtra",
  "lme4", "lmerTest", "lmtest", "mediation", "patchwork",
  "purrr", "readr", "readxl", "rio", "rnaturalearth", "sandwich", "scales",
  "scatterpie", "sf", "stringdist", "stringi", "stringr", "terra", "tibble",
  "tidyr", "vegan", "wesanderson", "zCompositions"
)

missing <- cran_packages[
  !vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All required R packages are already installed.")
}
