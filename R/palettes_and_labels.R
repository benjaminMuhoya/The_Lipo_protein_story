# Canonical lifestyle palette for all current and future figures.
# Clay and indigo remain distinguishable under common colour-vision deficiencies
# and are dark enough for publication graphics on white backgrounds.
RURAL_COLOR <- "#B85C42"
URBAN_COLOR <- "#3F64A8"
LIFESTYLE_COLORS <- c(Rural = RURAL_COLOR, Urban = URBAN_COLOR)
LIFESTYLE_COLORS_EXTENDED <- c(
  Rural = RURAL_COLOR,
  Non_Urban = RURAL_COLOR,
  Pastoralist = RURAL_COLOR,
  PeriUrban = RURAL_COLOR,
  Urban = URBAN_COLOR
)
LIFESTYLE_DIRECTION_COLORS <- c(
  Urban = URBAN_COLOR,
  Rural = RURAL_COLOR,
  `Higher in Urban` = URBAN_COLOR,
  `Higher in Non_Urban` = RURAL_COLOR,
  `Not Significant` = "gray70",
  `Not significant` = "gray70"
)
LIPOPROTEIN_SHAPES <- c(VLDL = 10, LDL = 17, HDL = 19)
VOLCANO_KEY_MOLECULES <- c("S_HDL_TG", "M_LDL_TG", "S_LDL_TG")
HDL_subclass_colors <- c("Extra Large"="#35A08E","Large"="#72BDA3","Medium"="#B8CCBE","Small"="#FCDCBF")
SUBCLASS_COLORS <- c(
  XXL_VLDL="#646E3B", XL_VLDL="#8B9E9B", L_VLDL="#C4C1A4",
  M_VLDL="#EBC999", S_VLDL="#B9885A", XS_VLDL="#446455",
  IDL="#D3DDDC", L_LDL="#FDD262", M_LDL="#C7B19C", S_LDL="#EAD3BF",
  XL_HDL="#35A08E", L_HDL="#72BDA3", M_HDL="#B8CCBE", S_HDL="#FCDCBF"
)
