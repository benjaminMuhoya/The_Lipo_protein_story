setwd <- ("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/")
getwd()
# Load necessary libraries
library(dplyr)
library(cluster)
library(factoextra)
library(readr)
library(tidyverse)
library(gridExtra) 
library(rio)
library(stringr)
library(ggplot2)
library(readxl)
library(stringr)
library(purrr)
library(patchwork)
library(gtools)
library(scales)
library(broom)
library(forcats)
library(ggrepel)
library(grid)

###############################################################################################
# Load CSV file and convert columns to Numeric then loop through all the populations
df <- import("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/Meta_analysis_Frozen_April_2025.csv")
# Define biome standardization mapping
df <- df %>%
  mutate(Biome = str_trim(Biome)) %>%
  mutate(Biome = ifelse(Biome == "" | Biome == " ", NA, Biome))
biome_cleaning_dict <- c(
  "temperate rainforest" = "forest",
  "Temperate Rainforest" = "forest",
  "Temperate rainforest" = "forest",
  "temperate rainfoest" = "forest",
  "tropical rainforest" = "forest",
  `tropical rainforest?` = "forest",
  "Tropical rainforest" = "forest",
  "Tropical Rainforest" = "forest",
  "tropical and subtropical moist broadleaf forests" = "forest",
  "subtripical rainforest" = "forest",
  "subtropical forest" = "forest",
  "temperate deciduous forest" = "Temperate Forest",
  "Temperate forest" = "forest",
  "temperate forest" = "forest",
  "Swamp forest" = "Wetland",
  "taiga" = "Taiga",
  "Temperate Shrubland" = "Temperate Shrubland",
  "temperate shrubland" = "Temperate Shrubland",
  `temperate shrubland/forest` = "Temperate Shrubland",
  `Temperate shrubland/forest` = "Temperate Shrubland",
  "Grassland" = "Temperate Grassland",
  "grassland" = "Temperate Grassland",
  "grasslands" = "Temperate Grassland",
  "Temperate Grassland" = "Temperate Grassland",
  "Desert" = "Desert",
  "tropical desert" = "Desert",
  `Warm-temperate desert` = "Desert",
  "urban" = "Urban",
  "Arctic Tundra" = "Tundra",
  "arctic tundra" = "Tundra",
  "Tundra" = "Tundra",
  "tundra" = "Tundra",
  `alpine/tundra` = "Tundra",
  `Arctic-Alpine desert` = "Tundra",
  "Savanna" = "Savanna",
  "savanna" = "Savanna",
  "savannah" = "Savanna",
  "Woodland" = "Woodland",
  "woodland" = "Woodland",
  `, woodland` = "Woodland",
  "tropical" = "Tropical", 
  "temperate forest" = "forest",
  "tropical rainforest" = "forest",# too vague, drop or reassign manually
  "NA" = NA,
  " " = NA
)
# Apply cleaning to your dataframe
df <- df %>%
  mutate(
    Biome = dplyr::recode(Biome, !!!biome_cleaning_dict),
    Biome = str_trim(tolower(Biome)), 
    Biome = factor(Biome)  # Optional: convert to factor
  )
table(df$Biome)
# Clean Region column and standardize names
df <- df %>%
  mutate(
    Region = case_when(
      Region %in% c("north america", "north american", "north america") ~ "North America",
      Region %in% c("south america", "sourth america") ~ "South America",
      Region %in% c("asia pacific region") ~ "Asia Pacific",
      Region %in% c("west africa") ~ "West Africa",
      Region == "central america" ~ "Central America",
      Region == "middle east" ~ "Middle East",
      Region == "distinct" ~ "Distinct",
      Region == "africa" ~ "Africa",
      Region == "asia" ~ "Asia",
      Region == "europe" ~ "Europe",
      Region == "australia" ~ "Australia",
      Region == "pacific" ~ "Pacific",
      Region == "oceania" ~ "Oceania",
      Region == "na" | Region == "" ~ NA_character_,
      TRUE ~ stringr::str_to_title(Region)  # fallback, capitalizes words
    ),
    Region = tolower(trimws(Region)),
  )
##
##
df <- df %>%
  mutate(
    Latitude_Band = case_when(
      is.na(Lattitude) ~ "Unknown",
      Lattitude < -15 ~ "Far South",
      Lattitude >= -15 & Lattitude < -10 ~ "South",
      Lattitude >= -10 & Lattitude <= 10 ~ "Equatorial",
      Lattitude > 10 & Lattitude <= 30 ~ "North",
      Lattitude > 30 ~ "Far North"
    )
  )
#####################################################################
colnames(df)
df$Lattitude <- as.numeric(df$Lattitude)
df$N <- as.numeric(df$N)
df$LDL_SD_mg_dL <- as.numeric(df$LDL_SD_mg_dL)
df$LDL_Chol_mg_dL <- as.numeric(df$LDL_Chol_mg_dL)
df$HDL_Chol_mg_dL <- as.numeric(df$HDL_Chol_mg_dL)
df$HDL_SD_mg_dL <- as.numeric(df$HDL_SD_mg_dL)
df$SerumLevel_mg_dL <- as.numeric(df$SerumLevel_mg_dL)
df$SL_SD_mg_dL <- as.numeric(df$SL_SD_mg_dL)
df$Population <- make.unique(as.character(df$Population))
############################################################################
## Pairwise Cohen's d vs Framingham (true pairwise effect sizes)
## d = (Group mean - Framingham mean) / pooled SD
## Positive = group higher than Framingham
## Negative = group lower than Framingham
############################################################################

# Standardize reference population name
df$Population[df$Population == "Framingham study"] <- "Framingham_study"
ref_name <- "Framingham_study"

############################################################################
# Function to compute pairwise Cohen's d and 95% CI from summary stats
# Sign is (group - reference) / pooled SD
pairwise_cohens_d_vs_reference <- function(df, mean_col, sd_col, n_col, ref_name, trait_name = "Trait") {
  
  dat <- df %>%
    dplyr::select(
      Population,
      Mean = {{ mean_col }},
      SD   = {{ sd_col }},
      N    = {{ n_col }}
    ) %>%
    filter(!is.na(Mean), !is.na(SD), !is.na(N), N > 30, SD >= 0)
  
  ref_row <- dat %>% filter(Population == ref_name)
  
  if (nrow(ref_row) != 1) {
    stop(paste("Reference population", ref_name, "was not found exactly once after filtering N > 30."))
  }
  
  others <- dat %>% filter(Population != ref_name)
  
  ref_mean <- ref_row$Mean[1]
  ref_sd   <- ref_row$SD[1]
  ref_n    <- ref_row$N[1]
  
  out <- others %>%
    rowwise() %>%
    mutate(
      pooled_sd = sqrt(((ref_n - 1) * ref_sd^2 + (N - 1) * SD^2) / (ref_n + N - 2)),
      SMD = (Mean - ref_mean) / pooled_sd,
      SE_d = sqrt((ref_n + N) / (ref_n * N) + (SMD^2) / (2 * (ref_n + N - 2))),
      CI_lower = SMD - 1.96 * SE_d,
      CI_upper = SMD + 1.96 * SE_d,
      significant = (SMD > 1 & CI_lower > 1) | (SMD < -1 & CI_upper < -1),
      Trait = trait_name
    ) %>%
    ungroup() %>%
    dplyr::select(Population, SMD, CI_lower, CI_upper, significant, Trait, Mean, SD, N, pooled_sd)
  
  cat("\n============================\n")
  cat("Trait:", trait_name, "\n")
  cat("Reference population:", ref_name, "\n")
  cat("Reference mean:", ref_mean, "\n")
  cat("Reference SD:", ref_sd, "\n")
  cat("Reference N:", ref_n, "\n")
  cat("Number of populations compared (N > 30):", nrow(out), "\n")
  cat("============================\n")
  
  return(out)
}
############################################################################
# Run pairwise comparisons
hdl_smd <- pairwise_cohens_d_vs_reference(
  df = df,
  mean_col = HDL_Chol_mg_dL,
  sd_col = HDL_SD_mg_dL,
  n_col = N,
  ref_name = ref_name,
  trait_name = "HDL"
)

ldl_smd <- pairwise_cohens_d_vs_reference(
  df = df,
  mean_col = LDL_Chol_mg_dL,
  sd_col = LDL_SD_mg_dL,
  n_col = N,
  ref_name = ref_name,
  trait_name = "LDL"
)

chol_smd <- pairwise_cohens_d_vs_reference(
  df = df,
  mean_col = SerumLevel_mg_dL,
  sd_col = SL_SD_mg_dL,
  n_col = N,
  ref_name = ref_name,
  trait_name = "Chol"
)

############################################################################
# Highlight populations
highlight_pops <- c("UK Biobank - Healthy", "TURKANA_pastoralist")

pretty_labels <- c(  "UK Biobank - Healthy" = "UK Bio",
  "TURKANA_pastoralist"  = "TURKANA")

############################################################################
# Plot function
plot_smd <- function(data, title, sig_color, invert_order = FALSE) {
  
  data <- data %>%  filter(SMD >= -5 & SMD <= 5) %>%
    mutate( highlight_group = case_when(
        Population == "TURKANA_pastoralist" ~ "TURKANA",
        Population == "UK Biobank - Healthy" ~ "UK Bio",
        TRUE ~ "Other"  ) )
  
  ordering <- if (invert_order) -data$SMD else data$SMD
  
  data <- data %>%
    mutate(Pop_ordered = reorder(Population, ordering))
  
  label_df <- data %>% filter(Population %in% highlight_pops)
  highlight_df <- data %>% filter(Population %in% highlight_pops)
  
  ggplot(data, aes(x = SMD, y = Pop_ordered)) +
    
    geom_errorbarh(
      aes(xmin = CI_lower, xmax = CI_upper, color = significant),
      height = 0.18, linewidth = 0.35 ) +
    
    geom_point( aes(color = significant),
      size = 1.2, alpha = 0.8 ) +
    
    geom_point( data = highlight_df,
      aes(x = SMD, y = Pop_ordered, color = significant, fill = significant),
      shape = 21, stroke = 1.2, size = 3.6, inherit.aes = FALSE ) +
    
    geom_vline( xintercept = 0, linetype = "dashed",
      color = "grey25", linewidth = 1.5 ) +
    
    geom_vline( xintercept = c(-1, 1), linetype = "solid",
      color = sig_color, linewidth = 2) +
    
    ggrepel::geom_text_repel( data = label_df,
      aes(label = dplyr::recode(Population, !!!pretty_labels)),
      color = "black", fontface = "bold", size = 6.4,
      box.padding = 0.25, point.padding = 0.2,
      segment.color = "grey60", segment.size = 0.35,
      min.segment.length = 0, max.overlaps = Inf,
      direction = "y", nudge_x = 0.35  ) +
    
    scale_color_manual(
      values = c("TRUE" = sig_color, "FALSE" = "black"),
      guide = "none" ) +
    
    scale_fill_manual(
      values = c("TRUE" = sig_color, "FALSE" = "white"),
      guide = "none" ) +
    
    labs(title = title, x = NULL, y = NULL) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 10) +
    theme( panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(color = "grey92", linewidth = 0.25),
      axis.text.y = element_text(size = 1.8, color = "grey65"),
      axis.text.x = element_text(size = 25, color = "black"),
      plot.title = element_text(face = "bold", size = 30, hjust = 0.5),
      plot.margin = margin(8, 20, 8, 8),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA) )
}

############################################################################
# Generate plots
p1 <- plot_smd(hdl_smd,  "HDL",  "#35A08E", invert_order = FALSE)
p2 <- plot_smd(ldl_smd,  "LDL",  "#FDD262", invert_order = FALSE)
p3 <- plot_smd(chol_smd, "Chol", "#8D6A9F",     invert_order = FALSE)


############################################################################
# Combine plots
main_plot <- arrangeGrob(p1, p2, p3, ncol = 3)

combined_smd <- grid.arrange(main_plot,
  left   = textGrob("Population", rot = 90, gp = gpar(fontsize = 30)),
  bottom = textGrob("Cohen's d", gp = gpar(fontsize = 30))
)

print(combined_smd)

############################################################################
# Save
ggsave(
  "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/SMD_vs_Framingham_pairwise_shared_axes.png",
  combined_smd,
  width = 16, height = 20,  dpi = 600)

############################################################################
# Pie chart function
plot_pie <- function(data, title, color) {
  sig_summary <- data %>%
    mutate(Significance = ifelse(significant, "Significant", "Not Significant")) %>%
    count(Significance) %>%
    mutate(perc = round(n / sum(n) * 100, 1), label = paste0(perc, "%"))
  
  ggplot(sig_summary, aes(x = "", y = n, fill = Significance)) +
    geom_col(width = 1, color = "white") +
    coord_polar(theta = "y") +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5), color = "white", size = 5) +
    scale_fill_manual(values = c("Significant" = color, "Not Significant" = "black")) +
    labs(title = title, fill = NULL) +
    theme_void(base_size = 13) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
}
# Generate plots
combined_pie <- plot_pie(hdl_smd, "HDL Significance", "#35A08E") +
  plot_pie(ldl_smd, "LDL Significance", "#FDD262") +
  plot_pie(chol_smd, "Chol Significance", "#8D6A9F")
print(combined_pie)
ggsave("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/Significance_PieCharts.png", combined_pie, width = 12, height = 6, dpi = 600)
###
###
head(hdl_smd)
############################################################################
# COMBINE PAIRWISE COHEN'S D RESULTS INTO ONE TABLE
############################################################################
pairwise_results_table <- bind_rows(hdl_smd, ldl_smd, chol_smd) %>%
  mutate(
    Direction_vs_Framingham = case_when(
      SMD > 0 ~ "Higher than Framingham",
      SMD < 0 ~ "Lower than Framingham",
      TRUE    ~ "Same as Framingham"  ),
    SMD_rounded      = round(SMD, 3),
    CI_lower_rounded = round(CI_lower, 3),
    CI_upper_rounded = round(CI_upper, 3),
    Mean             = round(Mean, 2),
    SD               = round(SD, 2),
    pooled_sd        = round(pooled_sd, 3),
    CI_string        = paste0("[", CI_lower_rounded, ", ", CI_upper_rounded, "]")
  ) %>%
  dplyr::select(
    Trait,
    Population,
    Mean,
    SD,
    N,
    pooled_sd,
    SMD_rounded,
    CI_lower_rounded,
    CI_upper_rounded,
    CI_string,
    Direction_vs_Framingham,
    significant
  ) %>%
  arrange(Trait, desc(SMD_rounded))

pairwise_results_table
############################################################################
############################################################################
hdl_smd %>% filter(grepl("TURKANA", Population, ignore.case = TRUE))
ldl_smd %>% filter(grepl("TURKANA", Population, ignore.case = TRUE))
chol_smd %>% filter(grepl("TURKANA", Population, ignore.case = TRUE))
turkana_name <- "TURKANA_pastoralist"

############################################################################
# Extract Turkana SMD cutoffs
############################################################################
turkana_hdl  <- hdl_smd  %>% filter(Population == turkana_name) %>% pull(SMD)
turkana_ldl  <- ldl_smd  %>% filter(Population == turkana_name) %>% pull(SMD)
turkana_chol <- chol_smd %>% filter(Population == turkana_name) %>% pull(SMD)

############################################################################
# Exact logic you described
############################################################################

# HDL: populations with SMD higher than Turkana
hdl_above_turkana <- hdl_smd %>%
  filter(Population != turkana_name, SMD > turkana_hdl) %>%
  arrange(desc(SMD))

# LDL: populations more negative than Turkana
ldl_below_turkana <- ldl_smd %>%
  filter(Population != turkana_name, SMD < turkana_ldl) %>%
  arrange(SMD)

# Chol: populations more negative than Turkana
chol_below_turkana <- chol_smd %>%
  filter(Population != turkana_name, SMD < turkana_chol) %>%
  arrange(SMD)

############################################################################
# Names only
############################################################################
hdl_above_turkana$Population
ldl_below_turkana$Population
chol_below_turkana$Population
############################################################################
############################################################################
cat("Turkana HDL cutoff:", turkana_hdl, "\n")
hdl_above_turkana %>%  dplyr::select(Population, SMD)

cat("\nTurkana LDL cutoff:", turkana_ldl, "\n")
ldl_below_turkana %>%  dplyr::select(Population, SMD)

cat("\nTurkana Chol cutoff:", turkana_chol, "\n")
chol_below_turkana %>%  dplyr::select(Population, SMD)
############################################################################
############################################################################
hdl_above_turkana %>%  dplyr::select(Population, N, SMD)
ldl_below_turkana %>%  dplyr::select(Population, N, SMD)
chol_below_turkana %>%  dplyr::select(Population, N, SMD)
############################################################################
# Clean and filter to valid entries
table(df$Population)
head(df)
mean_distributions <- df %>%
  filter(!is.na(LDL_Chol_mg_dL) & !is.na(HDL_Chol_mg_dL) & !is.na(SerumLevel_mg_dL))


# Pull Turkana values
turkana_vals <- mean_distributions %>%
  filter(grepl("Turkana", Population, ignore.case = TRUE))

turkana_hdl  <- turkana_vals$HDL_Chol_mg_dL[1]
turkana_ldl  <- turkana_vals$LDL_Chol_mg_dL[1]
turkana_chol <- turkana_vals$SerumLevel_mg_dL[1]

# Get histogram heights so arrow placement scales nicely
hdl_hist <- ggplot_build(
  ggplot(mean_distributions, aes(x = HDL_Chol_mg_dL)) +
    geom_histogram(binwidth = 2)
)
hdl_max <- max(hdl_hist$data[[1]]$count, na.rm = TRUE)

ldl_hist <- ggplot_build(
  ggplot(mean_distributions, aes(x = LDL_Chol_mg_dL)) +
    geom_histogram(binwidth = 5)
)
ldl_max <- max(ldl_hist$data[[1]]$count, na.rm = TRUE)

chol_hist <- ggplot_build(
  ggplot(mean_distributions, aes(x = SerumLevel_mg_dL)) +
    geom_histogram(binwidth = 5)
)
chol_max <- max(chol_hist$data[[1]]$count, na.rm = TRUE)
# Generate plots
# ---- HDL ----
p_hdl <- ggplot(mean_distributions, aes(x = HDL_Chol_mg_dL)) +
  geom_histogram(binwidth = 1.5, fill = "#35A08E", color = "white", alpha = 0.9) +
  geom_vline(xintercept = turkana_hdl, color = "black", linetype = "dashed", linewidth = 1) +
  annotate("segment",
           x = turkana_hdl + 10, xend = turkana_hdl,
           y = hdl_max * 0.9, yend = hdl_max * 0.75,
           arrow = arrow(length = unit(0.25, "cm")),
           color = "black", linewidth = 0.8) +
  annotate("text",
           x = turkana_hdl + 20,
           y = hdl_max * 0.95,
           label = "Turkana mean",
           hjust = 1, size = 4) +
  labs(subtitle = "HDL") +
  theme_minimal(base_size = 13) +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank(), 
    plot.subtitle = element_text(size = 26, face = "bold", hjust = 0.5),
    axis.text.x = element_text(size = 18),
    axis.text.y = element_text(size = 18))

# ---- LDL ----
p_ldl <- ggplot(mean_distributions, aes(x = LDL_Chol_mg_dL)) +
  geom_histogram(binwidth = 3, fill = "#FDD262", color = "white", alpha = 0.9) +
  geom_vline(xintercept = turkana_ldl, color = "black", linetype = "dashed", linewidth = 1) +
  annotate("segment",
           x = turkana_ldl + 12, xend = turkana_ldl,
           y = ldl_max * 0.9, yend = ldl_max * 0.75,
           arrow = arrow(length = unit(0.25, "cm")),
           color = "black", linewidth = 0.8) +
  annotate("text", x = turkana_ldl + 30,  y = ldl_max * 0.95,
           label = "Turkana mean", hjust = 1, size = 4) +
  labs(subtitle = "LDL") +
  theme_minimal(base_size = 13) +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank(),
        plot.subtitle = element_text(size = 26, face = "bold", hjust = 0.5),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18))

# ---- Total Cholesterol ----
p_chol <- ggplot(mean_distributions, aes(x = SerumLevel_mg_dL)) +
  geom_histogram(binwidth = 3, fill = "#8D6A9F", color = "white", alpha = 0.9) +
  geom_vline(xintercept = turkana_chol, color = "black", linetype = "dashed", linewidth = 1) +
  annotate("segment",
           x = turkana_chol + 15, xend = turkana_chol,
           y = chol_max * 0.9, yend = chol_max * 0.75,
           arrow = arrow(length = unit(0.25, "cm")),
           color = "black", linewidth = 0.8) +
  annotate("text",
           x = turkana_chol + 30,
           y = chol_max * 0.95,
           label = "Turkana mean", hjust = 1, size = 4) +
  labs(subtitle = "Total Cholesterol") +
  theme_minimal(base_size = 13) +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank(), 
        plot.subtitle = element_text(size = 26, face = "bold", hjust = 0.5),
        axis.text.x = element_text(size = 18),
        axis.text.y = element_text(size = 18))


# stack the three plots
main_plot <- arrangeGrob(p_hdl, p_ldl, p_chol, ncol = 1,
                         top = textGrob(
                           "Phenotype Mean Histograms Across Populations",
                           gp = gpar(fontsize = 16, fontface = "bold")))

# ONE shared y-label and ONE shared x-label
combined_dist <- grid.arrange(main_plot,
                              left = textGrob("Number of Populations",
                                              rot = 90, gp = gpar(fontsize = 25) ),
                              bottom = textGrob("Units (mg/dL)",
                                                gp = gpar(fontsize = 25)))
combined_dist
ggsave("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/Distributions_of_Means_shared_axes.png",
       combined_dist, width = 12, height = 12, dpi = 600)
########################################################################################################################
colnames(df)
# Add scaled lipid traits
df <- df %>% mutate(
    HDL_scaled = rescale(HDL_Chol_mg_dL, to = c(0, 1), na.rm = TRUE),
    LDL_scaled = rescale(LDL_Chol_mg_dL, to = c(0, 1), na.rm = TRUE),
    Chol_scaled = rescale(SerumLevel_mg_dL, to = c(0, 1), na.rm = TRUE) )
# Function to remove outliers based on IQR
remove_outliers <- function(df, var) {
  q1 <- quantile(df[[var]], 0.25, na.rm = TRUE)
  q3 <- quantile(df[[var]], 0.75, na.rm = TRUE)
  iqr <- q3 - q1
  lower <- q1 - 1.5 * iqr
  upper <- q3 + 1.5 * iqr
  df[df[[var]] >= lower & df[[var]] <= upper, ]
}
# Custom color map for each trait
trait_colors <- c(
  "HDL" = "#35A08E",        
  "LDL" = "#FDD262",      
  "Cholesterol" = "#8D6A9F" 
)
df <- df %>% mutate(abs_Lattitude = abs(Lattitude))
# Plotting function with curved fit and original (signed) latitude
plot_scaled_vs_latitude <- function(df, scaled_var, label) {
  df_clean <- remove_outliers(df, scaled_var)
  formula <- as.formula(paste(scaled_var, "~ abs_Lattitude"))
  model <- lm(formula, data = df_clean)
  summary_model <- summary(model)
  r2 <- round(summary_model$r.squared, 3)
  pval <- signif(coef(summary_model)[2, 4], 3)
  color <- trait_colors[label]
  ggplot(df_clean, aes_string(x = "abs_Lattitude", y = scaled_var)) +
    geom_point(alpha = 0.6, color = color) +
    geom_smooth(method = "loess", se = TRUE, color = "black", span = 1) +
    labs(
      title = paste(label, "vs Latitude"),
      subtitle = paste("R² =", r2, "| p =", pval),
      x = "Latitude (°) Absolute value",
      y = paste("Scaled", label, "(0–1)")
    ) +
    theme_minimal(base_size = 14)
}
# Generate individual plots
p1 <- plot_scaled_vs_latitude(df, "HDL_scaled", "HDL")
p2 <- plot_scaled_vs_latitude(df, "LDL_scaled", "LDL")
p3 <- plot_scaled_vs_latitude(df, "Chol_scaled", "Cholesterol")
# Combine side-by-side
combined_plot22 <- p1 + p2 + p3 + plot_layout(ncol = 3)
print(combined_plot22)
# Save
ggsave(
  "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/Scaled_Lipids_vs_Latitude.png",combined_plot22,width = 16, height = 5, dpi = 600)

########################################################################################################################
########################################################################################################################
### Heritability Meta_analysis
### Heritability Meta_analysis
### Heritability Meta_analysis
### Heritability Meta_analysis
########################################################################################################################
# Turkana data from GCTA results.............. GCTA_Heritability.sh 
turkana <- data.frame(
  Population = "Turkana",
  Trait = c("Chol", "LDL", "HDL"),
  h2 = c(0.477520, 0.185399, 0.413902),
  se = c(0.256083, 0.315208, 0.223360),
  N = c(378, 296, 416))
########################################################################################################################
### URBAN PEOPLE ONLY
### URBAN PEOPLE ONLY
### URBAN PEOPLE ONLY
# Turkana data from newest EMMA.vcf shared by kristina on slack
turkana <- data.frame(
  Population = "Turkana",
  Trait = c("Chol", "LDL", "HDL"),
  h2 = c(0.345526, 0.418495, 0.297193),
  se = c(0.204132, 0.224, 0.206343),
  N = c(532, 467, 544))
########################################################################################################################
### Heritability Meta_analysis
# Turkana data from repeat Heritab analysis 2026 fEB
turkana <- data.frame(
  Population = "Turkana",
  Trait = c("Chol", "LDL", "HDL"),
  h2 = c(0.457668, 0.676509, 0.0907136),
  se = c(0.152, 0.16, 0.148),
  N = c(824, 729, 846))
########################################################################################################################
# Momin et al. 2023 data
########################################################################################################################
momin_data <- data.frame(
  Population = rep(c("White British", "Other European", "South Asian", "African"), each = 3),
  Trait = rep(c("Chol", "LDL", "HDL"), times = 4),
  h2 = c(0.256, 0.241, 0.310,
         0.278, 0.260, 0.308,
         0.162, 0.155, 0.317,
         0.308, 0.291, 0.287),
  se = c(0.012, 0.011, 0.013,
         0.016, 0.015, 0.017,
         0.035, 0.038, 0.042,
         0.035, 0.037, 0.038),
  N = c(30000, 30000, 30000,
        26457, 26457, 26457,
        6199, 6199, 6199,
        6179, 6179, 6179))
#####################################
# Hispanic/Latino (HCHS/SOL
# New data: Latin American population from screenshot
# CI = [lower, upper], SE estimated as (upper - lower)/3.92 (approximate for 95% CI)
# https://doi.org/10.1186/s12944-017-0591-6
#####################################
latin_data <- data.frame(
  Population = "Latin America",
  Trait = c("Chol", "LDL", "HDL"),
  h2 = c(0.22, 0.21, 0.24),
  se = c( (0.29 - 0.15) / 3.92,
          (0.27 - 0.14) / 3.92,
          (0.30 - 0.17) / 3.92),
  N = c(10264, 10264, 10264))
#####################################
# Brazil
## 10.1186/1471-2350-9-32 
#####################################
brazil_data <- data.frame(
  Population = "Brazil",
  Trait = c("Chol", "LDL", "HDL"),
  h2 = c(0.29, 0.26, 0.32),
  se = c(0.049, 0.049, 0.046),
  N = c(1666, 1666, 1666))
#####################################
# China Twins
# https://doi.org/10.3390/nu15010164
china_twin_data <- data.frame(
  Population = "Chinese twins",
  Trait = c("Chol", "LDL", "HDL"),
  h2 = c(0.63, 0.60, 0.69),
  se = c( (0.67 - 0.59) / 3.92, 
          (0.64 - 0.55) / 3.92, 
          (0.72 - 0.65) / 3.92),
  N = c(2842, 2842, 2842))
####################################
# us_veteran_data
# https://doi.org/10.1375/twin.10.5.703
us_veteran_data <- data.frame(
  Population = "US_Veteran_Male_Twins",
  Trait      = c("Chol", "LDL", "HDL"),
  h2         = c(0.46,   0.49,  0.50),  # Exam 1 heritabilities
  se         = c(NA,     NA,    NA),    # not reported in paper
  N          = c(1025,   1025,  1025))
####################################
# Princeton Ohio Follow Up
# https://www.jlr.org/article/S0022-2275(20)35256-1/fulltext
pfs_data <- data.frame(
  Population = rep(c("USA_White_LRC",
                     "USA_White_PFS",
                     "USA_AA_LRC",
                     "USA_AA_PFS"), each = 3),
  Trait = rep(c("Chol", "LDL", "HDL"), times = 4),
  h2 = c(
    0.70, 0.65, 0.75,  # White, LRC (1970s)
    0.54, 0.46, 0.44,  # White, PFS (2000s)
    0.22, 0.17, 0.61,  # African American, LRC
    0.25, 0.27, 0.48   # African American, PFS
  ),
  se = c(
    0.07, 0.07, 0.07,  # White, LRC
    0.08, 0.08, 0.07,  # White, PFS
    0.15, 0.17, 0.16,  # African American, LRC
    0.14, 0.13, 0.13   # African American, PFS
  ),
  N = c(
    rep(1077, 6),  # white sample size (parents + offspring)
    rep(367, 6)    # African American sample size
  )
)

####################################
# Busselton Family Heart Study - European Ancestry
# https://www.jlr.org/article/S0022-2275(20)43503-5/fulltext
busselton_data <- data.frame(
  Population = "Busselton Study - European Ancestry",
  Trait      = c("Chol", "LDL", "HDL"),
  h2         = c(0.57, 0.52, 0.59),
  se         = c(0.03, 0.04, 0.03),
  N          = c(4492, 4492, 4492))

# Combine all data
all_data <- bind_rows(turkana, momin_data, latin_data, brazil_data, china_twin_data, us_veteran_data, pfs_data, busselton_data)

# Order traits
all_data$Trait <- factor(all_data$Trait, levels = c("HDL", "LDL", "Chol"))

# Make nicer labels
all_data <- all_data %>% mutate(
    Trait = as.character(Trait),
    Trait = recode(Trait,
                   "HDL"  = "HDL",
                   "LDL"  = "LDL",
                   "Chol" = "Total Cholesterol" ),
    Trait = factor(Trait, levels = c("HDL", "LDL", "Total Cholesterol")),
    Population = factor(Population,
      levels = unique(Population[order(Population != "Turkana", Population)])),
    PopGroup = ifelse(Population == "Turkana", "Turkana", "Other")  )

herit_plot <- ggplot(all_data, aes(x = Population, y = h2, color = PopGroup)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey80", linewidth = 0.4) +
  
  geom_errorbar(aes( ymin = h2 - se,  ymax = h2 + se,
      linewidth = ifelse(PopGroup == "Turkana", 1.2, 0.9) ),
    width = 0.18, na.rm = TRUE ) +
  
  geom_point(aes(size = ifelse(PopGroup == "Turkana", 6, 4))) +
  
  scale_linewidth_identity() + scale_size_identity() +
  
  facet_grid(. ~ Trait, scales = "free_x", space = "free_x") +
  
  scale_color_manual(values = c("Turkana" = "black", "Other" = "grey70"),
    guide = "none") +
  
  labs(title = "Heritability Across Global Cohorts",
       x = NULL,   y = expression(Heritability~estimate~(h^2))) +
  
  theme_minimal(base_size = 14) +
  theme(strip.text.x = element_text(face = "bold", size = 18),
        strip.background = element_rect(fill = "grey96", color = "grey45", linewidth = 0.8),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "grey35", fill = NA, linewidth = 0.9),
        axis.text.x = element_text(size = 10, color = "black", angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 15, color = "black"),
        axis.title.y = element_text(size = 18, face = "bold"),
        plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
        panel.spacing.x = unit(6, "pt"))

print(herit_plot)

ggsave(
  filename = "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/Heritability_Across_Global_Cohorts.png",
  plot = herit_plot, width = 10, height = 8, dpi = 600, bg = "white")

########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################

########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################

# Clean and process the data
# Convert the four columns to numeric, coercing non-numeric values to NA
Cleaned_data_c <- df %>% mutate(
    N = as.numeric(N),
    SerumLevel_mg_dL = as.numeric(SerumLevel_mg_dL),
    HDL_Chol_mg_dL = as.numeric(HDL_Chol_mg_dL),
    LDL_Chol_mg_dL = as.numeric(LDL_Chol_mg_dL) )
dim(Cleaned_data_c)
# Filter out rows where any of the three columns of interest is NA
Cleaned_data_c <- Cleaned_data_c %>%
  filter(!is.na(N) & !is.na(SerumLevel_mg_dL) & !is.na(HDL_Chol_mg_dL) & !is.na(LDL_Chol_mg_dL))
dim(Cleaned_data_c)
# Function to calculate pooled mean
pooled_mean <- function(values, weights) {
  sum(values * weights, na.rm = TRUE) / sum(weights, na.rm = TRUE)}
# Clean and process the data
Cleaned_data_c <- Cleaned_data_c %>%
  group_by(study_ID_Ancestry) %>%
  summarize(
    # Calculate pooled means for each biomarker
    SerumLevel_mg_dL = pooled_mean(SerumLevel_mg_dL, N),
    HDL_Chol_mg_dL = pooled_mean(HDL_Chol_mg_dL, N),
    LDL_Chol_mg_dL = pooled_mean(LDL_Chol_mg_dL, N),
    N = sum(N, na.rm = TRUE),
    # Merge non-biomarker columns
    across(everything(),
      ~ {
        if (is.numeric(.)) . <- as.character(.)
        if (n_distinct(na.omit(.)) == 1) unique(na.omit(.)) else paste(unique(na.omit(.)), collapse = " | ")
      },
      .names = "merged_{col}"
    )  ) %>% ungroup() %>%
  dplyr::select(-starts_with("merged_"), everything())
dim(Cleaned_data_c)

# Identify rows with complete data for SerumLevel, HDL, and LDL cholesterol
rows_with_complete_data <- Cleaned_data_c %>%
  dplyr::select(SerumLevel_mg_dL, HDL_Chol_mg_dL, LDL_Chol_mg_dL) %>%
  complete.cases()
# Subset data with complete rows only and select relevant columns
data_for_clustering <- Cleaned_data_c[rows_with_complete_data, ] %>%
  dplyr::select(SerumLevel_mg_dL, HDL_Chol_mg_dL, LDL_Chol_mg_dL)
# Create a new variable for the LDL/HDL ratio (LDL is the numerator, HDL is the denominator)
data_for_clustering$LDL_HDL_Ratio <- data_for_clustering$LDL_Chol_mg_dL / data_for_clustering$HDL_Chol_mg_dL
# For clustering, use SerumLevel and LDL_HDL_Ratio only
data_for_clustering_reduced <- data_for_clustering %>%
  dplyr::select(SerumLevel_mg_dL, LDL_HDL_Ratio)
# Scale the unweighted data and add the scaled dimensions back into the original dataframe
scaled_unweighted_data <- scale(data_for_clustering_reduced)
# Elbow plot
fviz_nbclust(scaled_unweighted_data, kmeans, method = "wss") +
  labs(title = "Elbow method for choosing k")

# Silhouette plot
fviz_nbclust(scaled_unweighted_data, kmeans, method = "silhouette") +
  labs(title = "Silhouette method for choosing k")
clustered_data_unweighted <- Cleaned_data_c[rows_with_complete_data, ]
clustered_data_unweighted <- cbind(clustered_data_unweighted, 
                                   Dimension1 = scaled_unweighted_data[, 1], 
                                   Dimension2 = scaled_unweighted_data[, 2])
# Run K-means clustering on the scaled unweighted data
set.seed(123)  # For reproducibility

kmeans_result_unweighted <- kmeans(scaled_unweighted_data, centers = 3, nstart = 50)
clustered_data_unweighted$Cluster <- as.factor(kmeans_result_unweighted$cluster)

colnames(clustered_data_unweighted)
table(clustered_data_unweighted$merged_Population)
# updated axis labels reflecting the LDL/HDL ratio
# relabel only for plotting
plot_data <- clustered_data_unweighted %>%
  mutate(Study_Population_plot = recode(
    merged_Population,
      "TURKANA_pastoralist | TURKANA_pastoralist.1" = "TURKANA",
      "UK Biobank - Healthy" = "UK Bio",
      "Framingham_study" = "Framingham" ))

plot_unweighted <- ggplot(
  plot_data,
  aes(x = Dimension1, y = Dimension2, color = Study_Population_plot)
) +
  # all points a bit bigger
  geom_point(size = 4, alpha = 0.8) +
  
  # highlighted populations even bigger
  geom_point(
    data = subset(plot_data, Study_Population_plot %in% c("Framingham", "UK Bio", "TURKANA")),
    size = 4.8, alpha = 0.95
  ) +
  
  stat_ellipse(
    aes(group = Cluster),
    type = "t", level = 0.95,
    linewidth = 1.7,
    linetype = "solid",
    color = "black",
    alpha = 0.15
  ) +
  
  geom_text_repel(
    data = subset(plot_data, Study_Population_plot == "Framingham"),
    aes(label = Study_Population_plot),
    size = 7,
    color = "royalblue1",
    box.padding = 0.25,
    point.padding = 0.2,
    segment.color = "grey70",
    max.overlaps = Inf
  ) +
  
  geom_text_repel(
    data = subset(plot_data, Study_Population_plot == "UK Bio"),
    aes(label = Study_Population_plot),
    size = 7,
    color = "sienna1", box.padding = 0.25,
    point.padding = 0.2, segment.color = "grey70",
    max.overlaps = Inf) +
  
  geom_text_repel(
    data = subset(plot_data, Study_Population_plot == "TURKANA"),
    aes(label = Study_Population_plot),
    size = 8, fontface = "bold",
    color = "black",
    box.padding = 0.3, point.padding = 0.25,
    segment.color = "grey70", max.overlaps = 1) +
  
  labs(title = "K-means Clusters Across Selected Populations",
       x = "Cholesterol Level (scaled)",
       y = "LDL/HDL Ratio (scaled)",
       color = "Population") +
  
  scale_color_manual(values = c(
    "TURKANA"    = "black",
    "Framingham" = "royalblue1",
    "UK Bio"     = "sienna1"
  ), na.value = "grey70") +
  
  theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.title = element_text(face = "bold", size = 25),
        axis.text = element_text(size = 25),
        plot.title = element_text(face = "bold", size = 20, hjust = 0.5),
        legend.title = element_text(face = "bold", size = 16),
        legend.text = element_text(size = 25),
        legend.position = "bottom")

plot_unweighted

ggsave(filename = "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/Clustered_Ancestries_KMEANS.png",
       plot = plot_unweighted,
       width = 12,height = 12,dpi = 600, bg = "white")
getwd()

########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
##Creating a Meta-analysis data collection flow on R 
library(ggplot2)
library(grid)

# ---- Box data ----
flow_boxes <- data.frame(
  x = c(1, 3, 5, 7, 9),
  y = c(1, 1, 1, 1, 1),
  label = c(
    "1M+ publications\nidentified online",
    "2K+ records screened\nfor data availability",
    "~960 studies\nentered into database",
    "~900 used for\nvisualizing distribution\nof values",
    "~360 studies with\nMean, SD, and N\nused in\nCohen's d analysis"
  ),
  fill = c("#F7F7F7", "#F7F7F7", "#F7F7F7", "#EAF2E3", "#DCE9D2")
)

# ---- Arrow data ----
flow_arrows <- data.frame(
  x    = c(1.8, 3.8, 5.8, 7.8),
  xend = c(2.2, 4.2, 6.2, 8.2),
  y    = c(1, 1, 1, 1),
  yend = c(1, 1, 1, 1)
)

# ---- Plot ----
META_ana_summary <- ggplot() +
  
  # arrows between boxes
  geom_segment(
    data = flow_arrows,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = arrow(length = unit(0.18, "inches"), type = "closed"),
    linewidth = 1,
    color = "grey35"
  ) +
  
  # boxes
  geom_label(
    data = flow_boxes,
    aes(x = x, y = y, label = label, fill = fill),
    label.size = 0.5,
    label.r = unit(0.18, "lines"),
    label.padding = unit(0.35, "lines"),
    size = 4.6, fontface = "bold",
    lineheight = 1.0,
    color = "black") +
  
  scale_fill_identity() +
  
  labs( title = "Meta-analysis Literature Curation Workflow",) +
  
  coord_cartesian(xlim = c(0.3, 9.7), ylim = c(0.45, 1.55), clip = "off") +
  theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "grey30"),
    plot.caption = element_text(hjust = 0.5, size = 10, color = "grey30"),
    plot.margin = margin(20, 20, 20, 20))

print(META_ana_summary)
getwd()
ggsave(
  "META_ana_summary_prettier.png",
  plot = META_ana_summary, width = 18,
  height = 5, dpi = 600, bg = "white")
########################################################################################################################
getwd()
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
########################################################################################################################
################################################################################
## BATCHED ANOVA COMPARISON OF MULTIPLE POPULATIONS TO A REFERENCE POPULATION ##
## -------------------------------------------------------------------------- ##
## Goal:
## Use summary statistics (mean, SD, N) to compare many populations to one
## reference population (here: Framingham_study) by running ANOVA in batches.
##
## Important interpretation:
## The plotted x-values are NOT true pairwise Cohen's d.
## They are standardized ANOVA contrasts extracted from each batch:
##
##   (Framingham mean - population mean) / sqrt(batch pooled within-group variance)
##
## Therefore:
##   Positive values  = Framingham > Population
##   Negative values  = Population > Framingham
##
## This script:
##   1. Defines helper functions for ANOVA calculations
##   2. Runs batched ANOVA comparisons against Framingham
##   3. Extracts standardized contrasts for the reference vs each population
##   4. Flags strong deviations from the reference
##   5. Plots the results for HDL, LDL, and Total Cholesterol
################################################################################

################################################################################
## 1. HELPER FUNCTIONS FOR ANOVA-BASED EFFECT SIZE EXTRACTION
################################################################################

## ---------------------------------------------------------------------------
## FNONCT:
## Finds the non-centrality parameter for an F distribution.
## Used here to derive confidence limits for omnibus effect sizes.
## ---------------------------------------------------------------------------
FNONCT <- function(x, df1, df2, prob, interval = c(0, 10000), my.tol = 0.000001) {
  temp <- function(ncp) pf(x, df1, df2, ncp) - prob
  return(uniroot(temp, interval, tol = my.tol)$root)
}

## ---------------------------------------------------------------------------
## power.f:
## Approximate power calculation for the omnibus ANOVA effect.
## This is included in the output of the ANOVA helper function.
## ---------------------------------------------------------------------------
power.f <- function(u, n, delta, sig.level = .05) {
  fc <- qf(p = sig.level, df1 = u, df2 = (u + 1) * (n - 1), lower.tail = FALSE)
  lamda <- (delta^2) * (n * (u + 1))
  v <- (u + 1) * (n - 1)
  
  z1b <- (sqrt(2 * (u + lamda) - ((u + 2 * lamda) / (u + lamda))) -
            sqrt((2 * v - 1) * ((u * fc) / v))) /
    sqrt(((u * fc) / v) + ((u + 2 * lamda) / (u + lamda)))
  
  output <- pnorm(z1b)
  return(output)
}

## ---------------------------------------------------------------------------
## ind.oneway.second:
## Core function that performs a one-way ANOVA from summary statistics only.
##
## Inputs:
##   m  = vector of group means
##   sd = vector of group SDs
##   n  = vector of group sample sizes
##
## Outputs:
##   - ANOVA table
##   - omnibus effect sizes
##   - raw pairwise contrasts
##   - standardized contrasts
##   - approximate power
##
## Key point for this project:
## The "standardized.contrasts" are based on:
##
##   gpsi = contrast / sqrt(MSw)
##
## where MSw is the pooled within-group variance across ALL groups in that batch.
##
## So this is a batch-standardized contrast, not pairwise Cohen's d.
## ---------------------------------------------------------------------------
ind.oneway.second <- function(m, sd, n, unbiased = TRUE, contr = NULL,
                              sig.level = .05, digits = 3) {
  
  ## If a single sample size is supplied, repeat it across all groups
  if (length(n) == 1) {
    n <- rep(n, length(m))
  }
  
  ## If SDs are biased estimates, convert them if needed
  if (unbiased == FALSE) {
    sd <- ssd2sd(n, sd)
  }
  
  ##############################################################################
  ## (a) One-way ANOVA table from summary statistics
  ##############################################################################
  k   <- length(m)                # Number of groups
  Xg  <- sum(n * m) / sum(n)      # Grand mean
  dfb <- k - 1                    # Degrees of freedom: between groups
  dfw <- sum(n) - k               # Degrees of freedom: within groups
  
  ## Mean squares
  MSb <- sum(n * (m - Xg)^2) / (k - 1)
  MSw <- sum((n - 1) * sd^2) / dfw
  
  ## Sum of squares
  SSb <- dfb * MSb
  SSw <- dfw * MSw
  SSt <- SSb + SSw
  
  ## F statistic
  f.value <- MSb / MSw
  
  ## Store ANOVA table
  anova.table <- data.frame(matrix(NA, ncol = 4, nrow = 3))
  rownames(anova.table) <- c("Between (A)", "Within", "Total")
  colnames(anova.table) <- c("SS", "df", "MS", "F")
  anova.table$SS <- c(SSb, SSw, SSt)
  anova.table$df <- c(dfb, dfw, dfb + dfw)
  anova.table$MS <- c(MSb, MSw, NA)
  anova.table$F  <- c(f.value, NA, NA)
  class(anova.table) <- c("anova", "data.frame")
  anova.table <- round(anova.table, digits)
  
  ##############################################################################
  ## (b) Omnibus ANOVA effect size
  ## Here eta-squared is calculated with approximate confidence limits.
  ##############################################################################
  etasq <- SSb / SSt
  
  delta.lower <- delta.upper <- numeric(length(etasq))
  delta.lower <- try(FNONCT(f.value, dfb, dfw, prob = 1 - sig.level / 2), silent = TRUE)
  delta.upper <- try(FNONCT(f.value, dfb, dfw, prob = sig.level / 2), silent = TRUE)
  
  if (is.character(delta.lower)) {
    delta.lower <- 0
  }
  
  etasq.lower <- delta.lower / (delta.lower + dfb + dfw + 1)
  etasq.upper <- delta.upper / (delta.upper + dfb + dfw + 1)
  
  ## Omega-squared is also computed internally, though not returned separately
  omegasq <- (SSb - dfb * MSw) / (SSt + MSw)
  
  sosb_L <- SSt * etasq.lower
  msw_L  <- (SSt - sosb_L) / dfw
  omegasq.lower <- (sosb_L - (dfb * msw_L)) / (SSt + msw_L)
  
  sosb_U <- SSt * etasq.upper
  msw_U  <- (SSt - sosb_U) / dfw
  omegasq.upper <- (sosb_U - (dfb * msw_U)) / (SSt + msw_U)
  
  omnibus.es <- round(
    c(etasq = etasq, etasq.lower = etasq.lower, etasq.upper = etasq.upper),
    digits
  )
  
  ##############################################################################
  ## (c) Raw pairwise contrasts among all groups in the batch
  ##
  ## For this project, group 1 is always Framingham.
  ## So a contrast named "1-2" means:
  ##
  ##   Framingham mean - Group 2 mean
  ##
  ## Therefore:
  ##   positive contrast = Framingham higher
  ##   negative contrast = comparison group higher
  ##############################################################################
  temp  <- combinations(k, 2)
  cont1 <- matrix(0, nrow = nrow(temp), ncol = k)
  cont1.lab <- rep(0, nrow(temp))
  
  for (i in 1:nrow(temp)) {
    cont1[i, temp[i, 1]] <- 1
    cont1[i, temp[i, 2]] <- -1
    cont1.lab[i] <- paste(temp[i, 1], "-", temp[i, 2], sep = "")
    rownames(cont1) <- cont1.lab
  }
  
  ## Allow custom contrasts if provided
  if (!is.null(contr)) {
    if (is.vector(contr)) {
      cont1 <- t(as.matrix(contr))
    } else {
      cont1 <- contr
    }
  }
  
  ## Raw contrast values and their uncertainty
  psi    <- colSums(t(cont1) * as.vector(m))
  SSpsi  <- (psi^2) / colSums(t(cont1^2) / as.vector(n))
  nmat   <- matrix(n, nrow = nrow(cont1), ncol = length(n), byrow = TRUE)
  psi.std <- sqrt(MSw * rowSums(cont1^2 / nmat))
  psi.lower <- psi + psi.std * qt(sig.level / 2, dfw)
  psi.upper <- psi + psi.std * qt(sig.level / 2, dfw, lower.tail = FALSE)
  
  raw.contrasts <- round(
    data.frame(mean.diff = psi, lower = psi.lower, upper = psi.upper, std = psi.std),
    digits
  )
  rownames(raw.contrasts) <- rownames(cont1)
  
  ##############################################################################
  ## (d) Standardized contrasts
  ##
  ## These are the values ultimately plotted in this workflow:
  ##
  ##   gpsi = psi / sqrt(MSw)
  ##
  ## Since psi = Framingham - population,
  ## the sign is interpreted as:
  ##
  ##   positive = Framingham > population
  ##   negative = population > Framingham
  ##############################################################################
  gpsi <- psi / sqrt(MSw)
  gpsi.std <- sqrt(rowSums(cont1^2 / nmat))
  gpsi.lower <- gpsi + gpsi.std * qt(sig.level / 2, dfw)
  gpsi.upper <- gpsi + gpsi.std * qt(sig.level / 2, dfw, lower.tail = FALSE)
  
  standardized.contrasts <- round(
    data.frame(es = gpsi, lower = gpsi.lower, upper = gpsi.upper, std = gpsi.std),
    digits
  )
  rownames(standardized.contrasts) <- rownames(cont1)
  
  ##############################################################################
  ## (e) Approximate power for small, medium, and large omnibus effects
  ##############################################################################
  c.delta <- c(.10, .25, .4)
  criterion.power <- round(
    power.f(sig.level = sig.level, u = dfb, n = sum(n) / k, delta = c.delta),
    digits
  )
  names(criterion.power) <- c("small", "medium", "large")
  
  ##############################################################################
  ## (f) Return all ANOVA output
  ##############################################################################
  output <- list(
    anova.table = anova.table,
    omnibus.es = omnibus.es,
    raw.contrasts = raw.contrasts,
    standardized.contrasts = standardized.contrasts,
    power = criterion.power
  )
  
  return(output)
}

################################################################################
## 2. OPTIONAL TEST USING FAKE DATA
## This is just a quick check that the ANOVA helper function runs correctly.
################################################################################
mean <- c(90, 85, 92, 100, 102, 106)
sd <- c(9.035613, 11.479667, 9.760268, 7.662572, 9.830258, 9.111457)
no_of_participants <- c(9, 9, 9, 9, 9, 9)

ind.oneway.second(mean, sd, no_of_participants)

################################################################################
## 3. SET THE REFERENCE POPULATION
################################################################################

## Standardize the Framingham population name to avoid spacing issues
df$Population[df$Population == "Framingham study"] <- "Framingham_study"

## Define the reference population used in all comparisons
ref_name <- "Framingham_study"

## Quick checks
str(df)
table(df$Population)

################################################################################
## 4. RUN BATCHED ANOVA COMPARISONS AGAINST FRAMINGHAM
################################################################################

## ---------------------------------------------------------------------------
## run_anova_batched:
## Because the custom ANOVA function is designed to compare a limited number of
## groups at once, this wrapper:
##
##   1. keeps Framingham in every batch
##   2. splits the remaining populations into chunks
##   3. runs the ANOVA separately for each batch
##
## Each batch returns standardized contrasts relative to Framingham.
## ---------------------------------------------------------------------------
run_anova_batched <- function(df, biomarker_mean, biomarker_sd, n_col,
                              batch_size = 9, trait_name = "Trait") {
  
  ## Keep only the columns needed for one biomarker
  df_clean <- df %>%
    dplyr::select(
      Population,
      N = {{ n_col }},
      Mean = {{ biomarker_mean }},
      SD = {{ biomarker_sd }}
    ) %>%
    filter(!is.na(Mean) & !is.na(SD) & !is.na(N)) %>%
    arrange(desc(Population == ref_name))  # Put Framingham first
  
  ## Split into reference row + all other rows
  ref_row   <- df_clean %>% filter(Population == ref_name)
  other_rows <- df_clean %>% filter(Population != ref_name)
  
  cat("\n============================\n")
  cat("Trait:", trait_name, "\n")
  cat("Reference population:", ref_name, "\n")
  cat("Number of populations compared to reference:", nrow(other_rows), "\n")
  cat("Total populations including reference:", nrow(df_clean), "\n")
  cat("============================\n")
  
  ## Split non-reference populations into batches
  batches <- split(other_rows, (seq_len(nrow(other_rows)) - 1) %/% batch_size)
  
  ## Safely run the ANOVA in case one batch fails
  safe_ind_anova <- purrr::safely(function(batch, i) {
    dat <- bind_rows(ref_row, batch)
    m <- dat$Mean
    sd <- dat$SD
    n <- dat$N
    
    ## Store the batch population names globally so they can be recovered later
    popnames <<- dat$Population
    
    cat("\n🧪 Batch index:", i, "\n")
    print(data.frame(Population = popnames, Mean = m, SD = sd, N = n))
    
    ind.oneway.second(m, sd, n)
  })
  
  results_raw <- map2(batches, seq_along(batches), safe_ind_anova)
  results <- map(results_raw, "result") %>% compact()
  
  return(results)
}

################################################################################
## 5. EXTRACT THE REFERENCE-VS-POPULATION STANDARDIZED CONTRASTS
################################################################################

## ---------------------------------------------------------------------------
## extract_vs_reference:
## Pull only the contrasts of the form "1-j", where group 1 is Framingham.
## This gives the Framingham-vs-population effect for each population in a batch.
## ---------------------------------------------------------------------------
extract_vs_reference <- function(result_batch) {
  std_contrasts <- result_batch$standardized.contrasts
  ref_contrasts <- std_contrasts[grepl("^1-", rownames(std_contrasts)), ]
  idx <- as.numeric(sub("1-", "", rownames(ref_contrasts)))
  
  data.frame(
    Population = popnames[idx],
    SMD = ref_contrasts$es,
    CI_lower = ref_contrasts$lower,
    CI_upper = ref_contrasts$upper
  )
}

## ---------------------------------------------------------------------------
## extract_all_smd:
## Rebuild the full set of extracted contrasts across all batches for one trait.
##
## Also marks a point as "significant" only when the entire CI lies beyond +1
## or below -1, matching the plotting logic already in your workflow.
## ---------------------------------------------------------------------------
extract_all_smd <- function(results, df, mean_col, sd_col, batch_size = 9) {
  map2_dfr(results, seq_along(results), function(result, i) {
    
    batch_pops <- df %>%
      filter(!is.na({{ mean_col }}) & !is.na({{ sd_col }})) %>%
      arrange(desc(Population == ref_name)) %>%
      slice(((i - 1) * batch_size + 1):(i * batch_size)) %>%
      pull(Population)
    
    popnames <<- c("Framingham_study", make.unique(as.character(batch_pops)))
    
    extract_vs_reference(result)
  }) %>%
    mutate(
      significant = ifelse(
        (SMD > 1 & CI_lower > 1) | (SMD < -1 & CI_upper < -1),
        TRUE, FALSE
      )
    )
}

################################################################################
## 6. RUN THE ANALYSIS FOR HDL, LDL, AND TOTAL CHOLESTEROL
################################################################################

hdl_results  <- run_anova_batched(df, HDL_Chol_mg_dL,   HDL_SD_mg_dL, N,
                                  batch_size = 9, trait_name = "HDL")
ldl_results  <- run_anova_batched(df, LDL_Chol_mg_dL,   LDL_SD_mg_dL, N,
                                  batch_size = 9, trait_name = "LDL")
chol_results <- run_anova_batched(df, SerumLevel_mg_dL, SL_SD_mg_dL,  N,
                                  batch_size = 9, trait_name = "Chol")

hdl_smd  <- extract_all_smd(hdl_results,  df, HDL_Chol_mg_dL,   HDL_SD_mg_dL, batch_size = 9)
ldl_smd  <- extract_all_smd(ldl_results,  df, LDL_Chol_mg_dL,   LDL_SD_mg_dL, batch_size = 9)
chol_smd <- extract_all_smd(chol_results, df, SerumLevel_mg_dL, SL_SD_mg_dL,  batch_size = 9)

################################################################################
## 7. DEFINE LABELS FOR HIGHLIGHTED POPULATIONS
################################################################################

highlight_pops <- c("UK Biobank - Healthy", "TURKANA_pastoralist")

pretty_labels <- c(
  "UK Biobank - Healthy" = "UK Bio",
  "TURKANA_pastoralist"  = "TURKANA"
)

################################################################################
## 8. PLOT THE BATCH-STANDARDIZED CONTRASTS
################################################################################

## ---------------------------------------------------------------------------
## plot_smd:
## Makes one forest-style panel for a given trait.
##
## Reminder:
## x-axis values are standardized ANOVA contrasts:
##
##   (Framingham mean - population mean) / sqrt(batch pooled within-group variance)
##
## So:
##   left of zero  = population higher than Framingham
##   right of zero = Framingham higher than population
## ---------------------------------------------------------------------------
############################################################################
# Clean plotting function for batch-standardized ANOVA contrasts
# Interpretation:
# positive = Framingham > population
# negative = population > Framingham
############################################################################
plot_smd <- function(data, title, sig_color, invert_order = FALSE) {
  
  data <- data %>%
    filter(SMD >= -5 & SMD <= 5) %>%
    mutate(
      highlight_group = case_when(
        Population == "TURKANA_pastoralist" ~ "TURKANA",
        Population == "UK Biobank - Healthy" ~ "UK Bio",
        TRUE ~ "Other"
      )
    )
  
  ordering <- if (invert_order) -data$SMD else data$SMD
  
  data <- data %>%
    mutate(Pop_ordered = reorder(Population, ordering))
  
  label_df <- data %>% filter(Population %in% highlight_pops)
  highlight_df <- data %>% filter(Population %in% highlight_pops)
  
  ggplot(data, aes(x = SMD, y = Pop_ordered)) +
    
    # Confidence intervals
    geom_errorbarh(
      aes(xmin = CI_lower, xmax = CI_upper, color = significant),
      height = 0.16, linewidth = 0.4
    ) +
    
    # Main points
    geom_point(
      aes(color = significant),
      size = 1.4, alpha = 0.85
    ) +
    
    # Highlighted populations
    geom_point(
      data = highlight_df,
      aes(x = SMD, y = Pop_ordered, color = significant, fill = significant),
      shape = 21, stroke = 1.1,
      size = 3.3, inherit.aes = FALSE
    ) +
    
    # Reference line at zero
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey35",
      linewidth = 0.9
    ) +
    
    # Threshold lines
    geom_vline(
      xintercept = c(-1, 1),
      linetype = "solid",
      color = sig_color,
      linewidth = 1.2,
      alpha = 0.9
    ) +
    
    # Labels for highlighted populations only
    ggrepel::geom_text_repel(
      data = label_df,
      aes(label = dplyr::recode(Population, !!!pretty_labels)),
      color = "black",
      fontface = "bold",
      size = 5.2,
      box.padding = 0.22,
      point.padding = 0.18,
      segment.color = "grey65",
      segment.size = 0.3,
      min.segment.length = 0,
      max.overlaps = Inf,
      direction = "y",
      nudge_x = 0.22
    ) +
    
    scale_color_manual(
      values = c("TRUE" = sig_color, "FALSE" = "black"),
      guide = "none"
    ) +
    
    scale_fill_manual(
      values = c("TRUE" = sig_color, "FALSE" = "white"),
      guide = "none"
    ) +
    
    labs(
      title = title,
      x = NULL,
      y = NULL
    ) +
    
    coord_cartesian(clip = "off") +
    
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(color = "grey93", linewidth = 0.35),
      axis.text.y = element_text(size = 2, color = "grey70"),
      axis.text.x = element_text(size = 18, color = "black"),
      plot.title = element_text(face = "bold", size = 24, hjust = 0.5),
      plot.margin = margin(8, 16, 8, 8),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

############################################################################
# Generate plots
p1 <- plot_smd(hdl_smd,  "HDL",  "#35A08E", invert_order = TRUE)
p2 <- plot_smd(ldl_smd,  "LDL",  "#FDD262", invert_order = TRUE)
p3 <- plot_smd(chol_smd, "Cholesterol", "#8D6A9F", invert_order = TRUE)

############################################################################
# Combine plots
main_plot <- arrangeGrob(p1, p2, p3, ncol = 3)

combined_smd <- grid.arrange(
  main_plot,
  left = textGrob("Population", rot = 90, gp = gpar(fontsize = 24)),
  bottom = textGrob("Standardized ANOVA contrast vs Framingham", gp = gpar(fontsize = 20))
)

print(combined_smd)

############################################################################
# Save
ggsave(
  "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/Batch_standardized_contrast_vs_Framingham_clean.png",
  combined_smd,
  width = 15,
  height = 18,
  dpi = 600
)


getwd()
