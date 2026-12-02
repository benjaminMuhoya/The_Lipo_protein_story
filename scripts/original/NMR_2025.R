setwd("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/NMR_metabolomics/")
# Load necessary libraries
library(effsize)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(rio)
library(gridExtra)
library(grid) 
library(reshape2)
library(tidyverse)
library(tidyr)
library(broom)
library(lme4)
library(broom.mixed)
library(lmerTest)
library(ggpubr)
library(ggfortify)
library(patchwork)
library(wesanderson)
library(emmeans)
library(ggvenn)
library(ggVennDiagram)
library(UpSetR)
library(dplyr)
library(readr)
library(stringr)
library(VennDiagram)
library(scales)
library(mediation)
library(leaflet)
library(leaflet.minicharts)
library(htmlwidgets)
library(stringi)
library(purrr)
library(car)
library(sandwich)
library(lmtest)
library(tibble)
library(glue)
# Load the data
## The combined file with those that pass QC - Whole Dataset
All_data <- import("/Users/bm0211/RegEx/Water_Energy/Scott_CO/THGP_database_TurkanaOnly_corrected_merged_2025-10-02.csv")
##Marina's APO-E list
APOE_Turks <- import("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/turkana_apoe_11Aug2025.txt")
head(APOE_Turks)
## The original NMR sample Map 
more_data_for_unmatched <- import("/Users/bm0211/RegEx/Water_Energy/HILIC_ms_analysis/NMR_Final_selection_sample_map.csv")
##Name of file from CVD_Risk Calculation Output ...Also contains Location data and coordinates
Cleaned_metadata_file <- import("/Users/bm0211/RegEx/Turkana_CVD/cvd_risk_results_male_female.csv") 
colnames(Cleaned_metadata_file)

Key_with_age_sex <- All_data %>%
  dplyr::select(Unique.ID, Nightingale_NMR_Sample.id, Age, Sex) %>%
  dplyr::filter(!is.na(Nightingale_NMR_Sample.id) & Nightingale_NMR_Sample.id != "")
tail(Key_with_age_sex)
dim(Key_with_age_sex)
head(more_data_for_unmatched)
# Add a new column indicating which UIDs are present in Key_with_age_sex
merged_df <- more_data_for_unmatched %>%
  mutate(Passed_QC = ifelse(UID %in% Key_with_age_sex$Unique.ID, 1, NA)) %>%
  dplyr::select(UID, Passed_QC)
head(merged_df)
merged_df$passedProcessing <- 1

# Check original
All_data <- All_data %>%
  mutate(Sex = ifelse(Sex %in% c("Male", "Female"), Sex, NA))
# Clean and create new columns
All_data <- All_data %>%
  mutate(
    medication_raw = If.you.are.on.any.medications.please.list.them.here,
    medication_clean = tolower(str_trim(medication_raw)),
    # Rename all hypertension-related mentions to "hypertension"
    medication_clean = case_when(
      grepl("htn medication|\\bbp\\b|\\bhtn\\b|hypertension", medication_clean, ignore.case = TRUE) ~ "hypertension",
      medication_clean == "" | is.na(medication_clean) ~ "no_medication",
      TRUE ~ medication_clean),
    # Create yes/no column preserving hypertension
    medication_yes_no = case_when(
      medication_clean == "hypertension" ~ "Hypertension",
      medication_clean == "no_medication" ~ "no",
      TRUE ~ "yes"))
# Check results
# Columns needed to calculate CVD Risk and composite score.
table(All_data$medication_clean)
table(All_data$Body.fat.percentage)
table(All_data$BMI)
table(All_data$Waist.circumference.1.cm.)
table(All_data$medication_yes_no)
table(All_data$Sex)
table(All_data$Age)
table(All_data$Total.cholesterol.mg.dL.)
table(All_data$HDL.cholesterol.mg.dL)
table(All_data$LDL.cholesterol.mg.dL)
table(All_data$Triglycerides.mg.dL)
table(All_data$Blood.pressure.mm.Hg.systolic.)
table(All_data$Blood.pressure.mm.Hg.diastolic.)
table(All_data$Tobacco.yes.no)
table(All_data$Type.I.diabetes)
table(All_data$Type.II.diabetes)
table(All_data$medication_yes_no)
table(All_data$Glucose.level.mg.dL.)
table(All_data$MW_scores_lifestyle)
dim(All_data)
write.csv(All_data, "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/RAW_Data_for_NMR_ANALYSIS.csv", row.names = FALSE)
getwd()
## run Framingham_CVD_turkana_script.py and import(RAW_Data_for_NMR_ANALYSIS_python_ran.csv)
RAW_Data_for_NMR_ANALYSIS <- import("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/RAW_Data_for_NMR_ANALYSIS_python_ran.csv")
colnames(RAW_Data_for_NMR_ANALYSIS)
dim(RAW_Data_for_NMR_ANALYSIS)
table(RAW_Data_for_NMR_ANALYSIS$MW_scores_lifestyle, useNA = "always")
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>%
  filter(!is.na(MW_scores_lifestyle), MW_scores_lifestyle != "")
# Ensure lifestyle_group is properly classified
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>%
  mutate(lifestyle_group_MW = ifelse(MW_scores_lifestyle %in% c("Pastoralist", "PeriUrban"),
                                     "Non_Urban", "Urban"))
table(RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW)
##
ggplot(RAW_Data_for_NMR_ANALYSIS, aes(x = Framingham_10yr_CVD_Risk)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black") +
  labs(title = "Framingham 10-Year CVD Risk", x = "CVD Risk (%)", y = "Count") + theme_minimal()
###############################################################################
###############################################################################

###############################################################################
###############################################################################
###############################################################################
###############################################################################
###############################################################################
###############################################################################
###############################################################################
###############################################################################
###############################################################################
# Define clinical thresholds
thresholds <- list(
  BMI = 28,
  Waist_circumference = 100,                 # You can adjust based on sex if needed
  Body_fat = 25,                             # Approximate general threshold (adjust if sex-specific needed)
  Total_cholesterol = 200,
  HDL = 40,
  LDL = 130,
  Triglycerides = 150,
  Glucose = 100,
  Systolic_BP = 130,
  Diastolic_BP = 80)
###############################################################################
###############################################################################
# Compute composite score
RAW_Data_for_NMR_ANALYSIS$composite_score <- apply(RAW_Data_for_NMR_ANALYSIS, 1, function(row) {
  biomarker_flags <- c(
    as.numeric(row["BMI"]) > thresholds$BMI,
    as.numeric(row["Waist.circumference.1.cm."]) > thresholds$Waist_circumference,
    as.numeric(row["Body.fat.percentage"]) > thresholds$Body_fat,
    as.numeric(row["Total.cholesterol.mg.dL."]) > thresholds$Total_cholesterol,
    as.numeric(row["HDL.cholesterol.mg.dL"]) < thresholds$HDL,
    as.numeric(row["LDL.cholesterol.mg.dL"]) > thresholds$LDL,
    as.numeric(row["Triglycerides.mg.dL"]) > thresholds$Triglycerides,
    as.numeric(row["Glucose.level.mg.dL."]) > thresholds$Glucose,
    as.numeric(row["Blood.pressure.mm.Hg.systolic."]) > thresholds$Systolic_BP,
    as.numeric(row["Blood.pressure.mm.Hg.diastolic."]) > thresholds$Diastolic_BP
  )
  # Count valid (non-NA) biomarkers
  num_non_missing <- sum(!is.na(biomarker_flags))
  if (num_non_missing >= 3) {
    return(sum(biomarker_flags, na.rm = TRUE) / num_non_missing)
  } else {
    return(NA)
  }
})
table(RAW_Data_for_NMR_ANALYSIS$composite_score)
##
ggplot(RAW_Data_for_NMR_ANALYSIS, aes(x = composite_score)) +
  geom_histogram(binwidth = 0.05, fill = "blue4", color = "black", boundary = 0) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1), limits = c(0, 1)) +
  labs(title = "Distribution of Composite Cardiometabolic Risk Score",
    x = "Proportion of Biomarkers Above Clinical Cutoff", y = "Number of Individuals") + theme_minimal()
###############################################################################
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>%
  dplyr::filter(!is.na(MW_scores_lifestyle) & MW_scores_lifestyle != "")
# Calculate chi-square
table(RAW_Data_for_NMR_ANALYSIS$MW_scores_lifestyle)
dim(RAW_Data_for_NMR_ANALYSIS)
table_summary_composite <- table(RAW_Data_for_NMR_ANALYSIS$MW_scores_lifestyle,
                                 RAW_Data_for_NMR_ANALYSIS$composite_score)
table(RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW)
###############################################################################
model_lifestyle <- glm(composite_score ~ MW_scores_lifestyle + Age + Sex,
                       family = quasibinomial(link = "logit"),
                       data = RAW_Data_for_NMR_ANALYSIS)
summary(model_lifestyle)
# Estimated marginal means on response scale
em_lifestyle <- emmeans(model_lifestyle, pairwise ~ MW_scores_lifestyle, type = "response")
summary(em_lifestyle)
# Extract emmeans estimates
emm_df <- as.data.frame(em_lifestyle$emmeans)
# Extract odds ratios for each pairwise comparison
contrast_df <- as.data.frame(em_lifestyle$contrasts)
# Custom labels for odds ratios
contrast_labels <- data.frame(
  x_start = c(1, 1, 2), x_end   = c(2, 3, 3),
  y       = c(0.20, 0.22, 0.24),  # adjust based on your ymax
  label   = c("OR = 1.03, p = 0.94",
              "OR = 0.67, p < 0.001",
              "OR = 0.65, p < 0.001"))

# Define the color mapping
lifestyle_colors <- LIFESTYLE_COLORS_EXTENDED
ggplot(emm_df, aes(x = MW_scores_lifestyle, y = prob, fill = MW_scores_lifestyle)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
  geom_text(aes(label = sprintf("%.3f", prob)), vjust = -3, size = 4.5) +
  # Add odds ratio brackets
  geom_segment(data = contrast_labels,
               aes(x = x_start, xend = x_end, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = contrast_labels,
            aes(x = (x_start + x_end) / 2, y = y + 0.005, label = label),
            size = 4, vjust = 0, inherit.aes = FALSE) +
  scale_fill_manual(values = lifestyle_colors) +
  labs(title = "Cardiometabolic Risk by Lifestyle Group",
    x = "Lifestyle Group", y = "Proportion of Risky Biomarkers",
    fill = "Lifestyle") + theme_minimal(base_size = 14) +
  theme(panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "none"  # remove legend if not needed
  ) + ylim(0, max(contrast_labels$y) + 0.05)

###############################################################################
###############################################################################
###############################################################################
ggplot(RAW_Data_for_NMR_ANALYSIS, aes(x = composite_score, fill = MW_scores_lifestyle)) +
  geom_histogram(binwidth = 0.05, color = "black", boundary = 0) +
  facet_wrap(~ MW_scores_lifestyle, nrow = 1) +
  scale_fill_manual(values = lifestyle_colors) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1), limits = c(0, 1)) +
  labs( title = "Composite Score Distribution by Lifestyle Group",
    x = "Proportion of Biomarkers Above Clinical Cutoff",
    y = "Number of Individuals", fill = "Lifestyle" ) + theme_minimal()
########
ggplot(RAW_Data_for_NMR_ANALYSIS, aes(x = composite_score, fill = MW_scores_lifestyle)) +
  geom_density(alpha = 0.3) +
  scale_fill_manual(values = lifestyle_colors) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.1), limits = c(0, 1)) +
  labs(title = "Density of COMPOSITE Score by Lifestyle Group",
    x = "Proportion of Biomarkers Above Clinical Cutoff",
    y = "Density", fill = "Lifestyle", color = "Lifestyle") + theme_minimal() +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA),
        legend.position = "none"  # remove legend if not needed
  ) 
###############################################################################
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>%
  dplyr::filter(!is.na(MW_scores_lifestyle) & MW_scores_lifestyle != "")
###############################################################################
# Framingham
model_framingham <- lm(Framingham_10yr_CVD_Risk ~ MW_scores_lifestyle + Age + Sex,
                       data = RAW_Data_for_NMR_ANALYSIS)
summary(model_framingham)
########
em_framingham <- emmeans(model_framingham, pairwise ~ MW_scores_lifestyle)
emm_df_fram <- as.data.frame(em_framingham$emmeans)
contrast_df_fram <- as.data.frame(em_framingham$contrasts)
######
# Parse group names from the contrast column (e.g., "A - B")
group_names <- strsplit(as.character(contrast_df_fram$contrast), " - ")
x_start_vals <- sapply(group_names, function(g) match(g[1], levels(emm_df_fram$MW_scores_lifestyle)))
x_end_vals   <- sapply(group_names, function(g) match(g[2], levels(emm_df_fram$MW_scores_lifestyle)))
# Format the p-value dynamically
format_p <- function(p) {
  if (p < 0.001) {
    return("p < 0.001")
  } else {
    return(paste0("p = ", signif(p, 2)))
  }
}
# Generate clean labels
contrast_labels_fram <- data.frame(
  x_start = x_start_vals, x_end   = x_end_vals,
  y       = seq(from = max(emm_df_fram$emmean) + 1.5, by = 0.7, length.out = nrow(contrast_df_fram)),
  label   = paste0( gsub(" - ", " − ", contrast_df_fram$contrast), ": ",
    ifelse(contrast_df_fram$estimate > 0, "+", ""),
    round(contrast_df_fram$estimate, 2), ", ",
    sapply(contrast_df_fram$p.value, format_p)))
#######
ggplot(emm_df_fram, aes(x = MW_scores_lifestyle, y = emmean, fill = MW_scores_lifestyle)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2) +
  geom_text(aes(label = sprintf("%.1f", emmean)), vjust = -3, size = 4.5) +
  geom_segment(data = contrast_labels_fram,
               aes(x = x_start, xend = x_end, y = y, yend = y),
               inherit.aes = FALSE) +
  geom_text(data = contrast_labels_fram,
            aes(x = (x_start + x_end) / 2, y = y + 0.4, label = label),
            size = 4, vjust = 0, inherit.aes = FALSE) +
  scale_fill_manual(values = lifestyle_colors) +
  labs(title = "Estimated Framingham 10-Year CVD Risk by Lifestyle Group",
    x = "Lifestyle Group",y = "Predicted Risk Score (%)",
    fill = "Lifestyle") +
  theme_minimal(base_size = 14) +
  theme(panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "none"
  ) + ylim(0, max(contrast_labels_fram$y) + 2)
# Density plot of Framingham CVD Risk
RAW_Data_for_NMR_ANALYSIS %>%
  filter(!is.na(Framingham_10yr_CVD_Risk), !is.na(MW_scores_lifestyle)) %>%
  ggplot(aes(x = Framingham_10yr_CVD_Risk, fill = MW_scores_lifestyle)) +
  geom_density(alpha = 0.3, adjust = 1.2) +
  scale_fill_manual(values = lifestyle_colors) +
  scale_x_continuous(limits = c(0, 40), breaks = seq(0, 40, 5)) +
  labs(title = "Framingham 10-Year CVD Risk by Lifestyle Group",
    x = "CVD Risk Score (%)", y = "Density", fill = "Lifestyle") +
  theme_minimal() + theme(panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "none")
##Subset data to only the needed columns for further NMR Metabolomics
colnames(RAW_Data_for_NMR_ANALYSIS)
columns_to_keep <- c(1,25,31,49,930:932, 489:495,625:874,888, 890,891,589,903,905,875)
# Subset the data to include only the selected columns
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>% dplyr::select(all_of(columns_to_keep))
dim(RAW_Data_for_NMR_ANALYSIS)
colnames(RAW_Data_for_NMR_ANALYSIS)
table(RAW_Data_for_NMR_ANALYSIS$Framingham_10yr_CVD_Risk)
# Rename columns by removing "Nightingale_NMR_" prefix
colnames(RAW_Data_for_NMR_ANALYSIS) <- gsub("^Nightingale_NMR_", "", colnames(RAW_Data_for_NMR_ANALYSIS))
# Remove those ending with _pct & .PCT i.e. Percentages. 
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>%
  dplyr::select(-matches("_pct$"),  -matches("(?i)\\.PCT$"))
#####################################################################################################
#####################################################################################################
# -------------------------------- Process the columns for analysis ---------------------------------
#####################################################################################################
#####################################################################################################
colnames(RAW_Data_for_NMR_ANALYSIS)
# Process all the Numeric ones - scale and remove outliers
columns_to_process <- c(2,8:11, 14:194) # Age and TL_108 included
# Factor Columns
RAW_Data_for_NMR_ANALYSIS$Sex <- as.factor(RAW_Data_for_NMR_ANALYSIS$Sex)
table(RAW_Data_for_NMR_ANALYSIS$Sex)
RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW <- as.factor(RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW)
#####################################################################################################
# Function to convert columns to numeric
convert_to_numeric <- function(df, columns) {
  for (col in columns) {
    column_name <- colnames(df)[col]
    df[[column_name]] <- as.numeric(as.character(df[[column_name]]))}
  return(df)}
RAW_Data_for_NMR_ANALYSIS <- convert_to_numeric(RAW_Data_for_NMR_ANALYSIS, columns_to_process)
# -------- Function to remove outliers RAW data -------------
remove_outliers_iqr <- function(df, columns) {
  for (col in columns) {
    column_name <- colnames(df)[col]
    if (is.numeric(df[[column_name]])) {
      Q1 <- quantile(df[[column_name]], 0.25, na.rm = TRUE)
      Q3 <- quantile(df[[column_name]], 0.75, na.rm = TRUE)
      IQR <- Q3 - Q1
      lower_bound <- Q1 - 1.5 * IQR
      upper_bound <- Q3 + 1.5 * IQR
      # Replace outliers with NA
      df[[column_name]][df[[column_name]] < lower_bound | df[[column_name]] > upper_bound] <- NA
    }
  }
  return(df)
}
RAW_Data_for_NMR_ANALYSIS <- remove_outliers_iqr(RAW_Data_for_NMR_ANALYSIS, columns_to_process)

##My work continued
# Standardize and normalize columns
standardize_columns <- function(df, columns) {
  for (col in columns) {
    column_name <- colnames(df)[col]
    log_values <- log10(df[[column_name]])
    df[[column_name]] <- scale(log_values, center = TRUE, scale = TRUE)
  }
  return(df)
}
Data_for_NMR_ANALYSIS <- standardize_columns(RAW_Data_for_NMR_ANALYSIS, columns_to_process)
table(Data_for_NMR_ANALYSIS$lifestyle_group_MW)
# -------- Function to remove outliers and replace with NA (transformed data) -------------
remove_outliers_iqr <- function(df, columns) {
  for (col in columns) {
    column_name <- colnames(df)[col]
    if (is.numeric(df[[column_name]])) {
      Q1 <- quantile(df[[column_name]], 0.25, na.rm = TRUE)
      Q3 <- quantile(df[[column_name]], 0.75, na.rm = TRUE)
      IQR <- Q3 - Q1
      lower_bound <- Q1 - 1.5 * IQR
      upper_bound <- Q3 + 1.5 * IQR
      # Replace outliers with NA
      df[[column_name]][df[[column_name]] < lower_bound | df[[column_name]] > upper_bound] <- NA
    }
  }
  return(df)
}
Data_for_NMR_ANALYSIS <- remove_outliers_iqr(Data_for_NMR_ANALYSIS, columns_to_process)
colnames(Data_for_NMR_ANALYSIS)
#####################################################################################################
# Checking for Normality
# Define metabolite columns
metabolite_cols <- names(Data_for_NMR_ANALYSIS[, c(8:193)]) # everything including inflammation ones
# Drop NA from batch column
Data_for_NMR_ANALYSIS_filtered <- Data_for_NMR_ANALYSIS
# ---- Run Shapiro test and store results ----
normality_results <- data.frame()
for (metab in metabolite_cols) {
  current_data <- Data_for_NMR_ANALYSIS_filtered %>%
    dplyr::select(all_of(metab)) %>%
    drop_na()
  values <- current_data[[1]]
  if (length(values) >= 4 && length(unique(values)) > 1) {
    shapiro <- shapiro.test(values)
    
    normality_results <- rbind(normality_results, data.frame(
      Metabolite = metab,
      N = length(values),
      W_statistic = as.numeric(shapiro$statistic),
      p_value = as.numeric(shapiro$p.value),
      Deviates_from_normal = ifelse(shapiro$p.value < 0.05, "Yes", "No")
    ))
  } else {
    reason <- if (length(values) < 4) "Insufficient data" else "Identical values"
    normality_results <- rbind(normality_results, data.frame(
      Metabolite = metab,
      N = length(values),
      W_statistic = NA,
      p_value = NA,
      Deviates_from_normal = reason
    ))
  }
}
# ---- Filter to usable results and order by deviation ----
plot_data <- normality_results %>%
  filter(Deviates_from_normal %in% c("Yes", "No")) %>%
  mutate(order_priority = ifelse(Deviates_from_normal == "Yes", 1, 2)) %>%
  arrange(order_priority, p_value)
# ---- Create annotated histograms ----
pdf("Metabolite_Histograms_Annotated_LOG.pdf", width = 14, height = 10)
plot_list <- list()
count <- 0
for (i in seq_len(nrow(plot_data))) {
  metab <- plot_data$Metabolite[i]
  values <- Data_for_NMR_ANALYSIS_filtered[[metab]]
  values <- values[!is.na(values)]
  # Build label
  label_text <- paste0(
    "N = ", plot_data$N[i],
    ", W = ", signif(plot_data$W_statistic[i], 4),
    ", p = ", signif(plot_data$p_value[i], 3),
    "\nDeviates from Normal (Shapiro.test)? ", plot_data$Deviates_from_normal[i])
  
  p <- ggplot(data.frame(x = values), aes(x = x)) +
    geom_histogram(bins = 30, fill = "skyblue", color = "black") +
    labs(title = metab, subtitle = label_text, x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(plot.subtitle = element_text(size = 8))
  plot_list[[length(plot_list) + 1]] <- p
  count <- count + 1
  if (count %% 25 == 0) {
    do.call("grid.arrange", c(plot_list, ncol = 5))
    plot_list <- list()
  }
}
# Print final page
if (length(plot_list) > 0) {
  do.call("grid.arrange", c(plot_list, ncol = 5))
}
dev.off()

#####################################################################################################
# Define metabolite columns
colnames(Data_for_NMR_ANALYSIS)
metabolite_cols <- names(Data_for_NMR_ANALYSIS[, c(8:86,89:187,189,190)]) ##Exclude inflammation columns
inflammation_columns <-names(Data_for_NMR_ANALYSIS[, c(87,88,188,191:193)])
diet_columns <- names(Data_for_NMR_ANALYSIS[, c(57:66)])
# Define non-normal metabolites to skip
non_normal_metabolites <- c(
  "XXL_VLDL_P", "XXL_VLDL_L", "XXL_VLDL_PL", "XXL_VLDL_C", "XXL_VLDL_CE",
  "XXL_VLDL_FC", "XXL_VLDL_TG", "XL_VLDL_P", "XL_VLDL_L", "XL_VLDL_PL",
  "XL_VLDL_FC", "XL_VLDL_TG")
# Filter to only normal metabolites
normal_metabolites <- setdiff(metabolite_cols, non_normal_metabolites)
## Factor Columns
Data_for_NMR_ANALYSIS$Sex <- as.factor(Data_for_NMR_ANALYSIS$Sex)
# >>> lock factor order globally
Data_for_NMR_ANALYSIS$lifestyle_group_MW <- factor(
  Data_for_NMR_ANALYSIS$lifestyle_group_MW,
  levels = c("Non_Urban", "Urban")
)
table(Data_for_NMR_ANALYSIS$lifestyle_group_MW)
Data_for_NMR_ANALYSIS$TA_score_TL_108 <- as.numeric(Data_for_NMR_ANALYSIS$TA_score_TL_108)
#####################################################################################################
## Repeat Amanda's 2020 Analysis
####################################################################################################
## CLEAN + SIMPLIFIED BOOTSTRAP PIPELINE FOR LIFESTYLE / SEX / AGE EFFECTS
## Purpose:
##   1. Compute bootstrap estimates (β ± CI, p<0.05 proportion) for LDL, HDL, Chol and Trig
##   2. Display one combined bar plot showing effects of each predictor on each biomarker
##   3. Generate interaction plots only for significant interaction terms
## Notes:
##  - Sampling uses same composition N for each group as in original sample .. 
####################################################################################################
set.seed(42)
## ── Utility functions ───────────────────────────────────────────────────────────
# Effect size (Cohen’s d) for two-group comparisons
cohens_d_2group <- function(y, g) {
  g <- droplevels(g)
  x <- y[g == levels(g)[1]]; z <- y[g == levels(g)[2]]
  sp <- sqrt(((length(x)-1)*var(x) + (length(z)-1)*var(z)) / (length(x)+length(z)-2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (mean(z) - mean(x)) / sp
}

# Keep non-outliers using IQR rule
iqr_keep <- function(v) {
  q1 <- quantile(v, 0.25, na.rm = TRUE); q3 <- quantile(v, 0.75, na.rm = TRUE)
  i  <- IQR(v, na.rm = TRUE)
  (v >= q1 - 1.5*i) & (v <= q3 + 1.5*i)
}

## ── Bootstrap for any linear model formula ──────────────────────────────────────
bootstrap_formula_one <- function(bm, dat, form, coef_keys,
                                  lifestyle_levels = c("Non_Urban","Urban"),
                                  sex_levels = c("Female","Male"),
                                  B = 10000, n_target = 1000) {
  # Build filtered dataset
  base <- dat %>%
    transmute(
      y = as.numeric(.data[[bm]]),
      Lifestyle = factor(.data[["lifestyle_group_MW"]], levels = lifestyle_levels),
      Sex       = factor(.data[["Sex"]],               levels = sex_levels),
      Age       = as.numeric(.data[["Age"]])
    ) %>%
    filter(is.finite(y), is.finite(Age)) %>%
    filter(iqr_keep(y))
  
  # Skip biomarkers with insufficient data
  if (nrow(base) < 50 || var(base$y) == 0 ||
      nlevels(base$Lifestyle) < 2 || nlevels(base$Sex) < 2) {
    return(tibble(
      Biomarker = bm, N_available = nrow(base),
      Model = deparse(form),
      Term = names(coef_keys),
      beta_median = NA_real_, beta_L = NA_real_, beta_U = NA_real_,
      prop_p_lt_0.05 = NA_real_
    ))
  }

  # mirror the original cohort mix
  base$Stratum <- interaction(base$Lifestyle, base$Sex, drop = TRUE)
  tab <- table(base$Stratum)
  str_names <- names(tab)
  # Extract Lifestyle
  L <- vapply(strsplit(str_names, "\\."), `[`, "", 1)
  # --- Target Lifestyle counts that mirror the original cohort mix
  L_tot <- tapply(tab, L, sum)                # observed totals per Lifestyle in `base`
  propL <- L_tot / sum(L_tot)                 # observed proportions
  target_per_L <- setNames(as.integer(round(propL * n_target)), names(L_tot))
  
  # fix rounding so targets sum exactly to n_target
  diffN <- n_target - sum(target_per_L)
  if (diffN != 0) {
    j <- names(which.max(L_tot))              # add/subtract to the largest Lifestyle group
    target_per_L[j] <- target_per_L[j] + diffN
  }
  
  # (optional safety) ensure at least 1 per Lifestyle if both exist
  L_tot <- tapply(tab, L, sum)
  propL <- L_tot / sum(L_tot)
  
  target_per_L <- as.integer(round(propL * n_target))
  names(target_per_L) <- names(L_tot)
  
  diffN <- n_target - sum(target_per_L)
  if (diffN != 0) {
    j <- names(which.max(L_tot))
    target_per_L[j] <- target_per_L[j] + diffN
  }
  
  target_per_L <- setNames(pmax(1L, target_per_L), names(target_per_L))
  # Totals per Lifestyle observed in data
  L_tot <- tapply(tab, L, sum)
  # Allocate to strata: within each Lifestyle, keep Sex proportions
  n_per <- as.integer(round(tab / L_tot[L] * target_per_L[L]))
  # Ensure at least 1 from any existing stratum (helps model stability)
  n_per <- pmax(1L, n_per)
  # Fix rounding so each Lifestyle sums exactly to its target
  for (Lv in intersect(lifestyle_levels, names(target_per_L))) {
    idx <- which(L == Lv)
    if (length(idx) == 0) next
    diff_L <- target_per_L[Lv] - sum(n_per[idx])
    if (diff_L != 0) {
      j <- idx[which.max(tab[idx])]      # adjust the largest stratum within that Lifestyle
      n_per[j] <- n_per[j] + diff_L
    }
  }
  names(n_per) <- str_names
  print(list(bm=bm, L_tot=L_tot, target_per_L=target_per_L))
  # Bootstrap loop
  out <- replicate(B, {
    idx <- unlist(lapply(names(n_per), function(slv) {
      pool <- which(base$Stratum == slv); size <- n_per[slv]
      sample(pool, size = size, replace = size > length(pool))
    }))
    s <- base[idx, , drop = FALSE]
    if (var(s$y) == 0 ||
        nlevels(droplevels(s$Lifestyle)) < 2 ||
        nlevels(droplevels(s$Sex)) < 2) {
      v <- rep(NA_real_, length(coef_keys)*2)
      names(v) <- c(names(coef_keys), paste0("p_", names(coef_keys)))
      return(v)
    }
    
    fit <- lm(form, data = s)
    co <- summary(fit)$coefficients
    
    betas <- sapply(coef_keys, function(nm) if (nm %in% rownames(co)) co[nm, "Estimate"] else NA_real_)
    pvals <- sapply(coef_keys, function(nm) if (nm %in% rownames(co)) co[nm, "Pr(>|t|)"] else NA_real_)
    names(betas) <- names(coef_keys)
    names(pvals) <- paste0("p_", names(coef_keys))
    c(betas, pvals)
  })
  
  bx <- out[names(coef_keys), , drop = FALSE]
  px <- out[paste0("p_", names(coef_keys)), , drop = FALSE]
  
  tibble(
    Biomarker   = bm,
    N_available = nrow(base),
    Model       = deparse(form),
    Term        = names(coef_keys),
    beta_median = apply(bx, 1, function(v) median(v, na.rm = TRUE)),
    beta_L      = apply(bx, 1, function(v) quantile(v, 0.025, na.rm = TRUE)),
    beta_U      = apply(bx, 1, function(v) quantile(v, 0.975, na.rm = TRUE)),
    prop_p_lt_0.05 = sapply(rownames(px), function(rn) mean(px[rn, ] < 0.05, na.rm = TRUE))
  )
}

# Wrapper to run bootstrap for all biomarkers
bootstrap_formula_all <- function(biomarkers, dat, form, coef_keys,
                                  B = 10000, n_target = 1000) {
  do.call(rbind, lapply(
    biomarkers,
    bootstrap_formula_one,
    dat = dat, form = form, coef_keys = coef_keys,
    B = B, n_target = n_target
  ))
}

## ── Define models ───────────────────────────────────────────────────────────────
form_base <- y ~ Lifestyle + Sex + Age
coef_base <- c("Lifestyle (Urban−Non_Urban)" = "LifestyleUrban",
               "Sex (Male−Female)" = "SexMale",
               "Age (per unit)" = "Age")

form_LxA <- y ~ Lifestyle * Age + Sex
coef_LxA <- c(coef_base, "Lifestyle×Age" = "LifestyleUrban:Age")

form_LxS <- y ~ Lifestyle * Sex + Age
coef_LxS <- c(coef_base, "Lifestyle×Sex" = "LifestyleUrban:SexMale")

forms <- list(
  Base = list(form=form_base, coef=coef_base),
  LxA  = list(form=form_LxA,  coef=coef_LxA),
  LxS  = list(form=form_LxS,  coef=coef_LxS)
)

## ── Run bootstrap for all models ────────────────────────────────────────────────
TO_BOOT_STRAP <- Data_for_NMR_ANALYSIS %>%
  mutate(lifestyle_group_MW = factor(lifestyle_group_MW, levels = c("Non_Urban","Urban")),
         Sex = factor(Sex, levels = c("Female","Male")),
         Age = as.numeric(Age))

biomarkers <- c("Total.cholesterol.mg.dL.","HDL.cholesterol.mg.dL",
                "LDL.cholesterol.mg.dL","Triglycerides.mg.dL",
                "COLO_APOLIPOPROTEINS_A1_g/L", "COLO_APOLIPOPROTEIN_B_g/L")

all_models <- bind_rows(lapply(names(forms), function(m){
  bootstrap_formula_all(biomarkers, TO_BOOT_STRAP,
                        forms[[m]]$form, forms[[m]]$coef,
                        B = 10000, n_target = 1000) %>%
    mutate(ModelTag = m)
}))

write_csv(all_models, "Bootstrap_AllModels_Lifestyle_Sex_Age_and_Interactions.csv")
view(all_models)
## ── Combined bar plot: predictors × biomarkers ──────────────────────────────────
plot_terms_all <- function(tab) {
  tab <- tab |>
    dplyr::distinct(Biomarker, Term, .keep_all = TRUE) |>
    dplyr::mutate(
      Sig  = ifelse(prop_p_lt_0.05 >= 0.95, "*", ""),
      Term = factor(Term, levels = c(
        "Lifestyle (Urban−Non_Urban)", "Sex (Male−Female)",
        "Age (per unit)", "Lifestyle×Age", "Lifestyle×Sex"
      ))
    )
  
  span <- with(tab, max(beta_U, na.rm=TRUE) - min(beta_L, na.rm=TRUE))
  
  ggplot(tab, aes(y = Term)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, color = "grey55") +
    ggplot2::geom_errorbarh(aes(xmin = beta_L, xmax = beta_U), height = 0, linewidth = 1) +
    geom_point(aes(x = beta_median), size = 2.8) +
    # asterisk to the right of CI
    geom_text(aes(x = beta_U + 0.03*span, label = Sig), fontface = "bold", size = 5, na.rm = TRUE) +
    facet_wrap(~ Biomarker, ncol = 2, scales = "free_x") +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    labs(title = "Predictor effects across biomarkers (N=1000, 10,000 bootstraps)",
      subtitle = "Point = median β; line = 95% CI; asterisk = ≥95% of bootstraps p<0.05",
      x = "Median β (95% CI)", y = NULL) +
    theme_minimal(base_size = 14) +
    theme(strip.text = element_text(face = "bold", size = 13),
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank()) + 
    coord_cartesian(clip = "off") +  # keeps asterisks visible past edges
    theme(panel.border = element_rect(color = "grey55", fill = NA, linewidth = 0.6),
      panel.spacing = unit(10, "pt"),   # optional: breathe between boxes
      strip.background = element_rect(fill = "grey96", color = "grey70")
    )
}
all_models$Biomarker <- sub("^COLO_", "", all_models$Biomarker) # to remove the COLO prefix
p_all <- plot_terms_all(all_models)
print(p_all)

## ── Identify significant interaction terms ─────────────────────────────────────
THR <- 0.95
sig_LxA <- all_models %>%
  filter(ModelTag == "LxA", Term == "Lifestyle×Age",
         is.finite(prop_p_lt_0.05), prop_p_lt_0.05 >= THR) %>%
  pull(Biomarker) %>% unique()

sig_LxS <- all_models %>%
  filter(ModelTag == "LxS", Term == "Lifestyle×Sex",
         is.finite(prop_p_lt_0.05), prop_p_lt_0.05 >= THR) %>%
  pull(Biomarker) %>% unique()

## ── Helper for clean df before plotting interactions ────────────────────────────
prep_bm_df <- function(bm, dat) {
  dat %>%
    transmute(
      y = as.numeric(.data[[bm]]),
      Lifestyle = factor(.data[["lifestyle_group_MW"]], levels = c("Non_Urban","Urban")),
      Sex = factor(.data[["Sex"]], levels = c("Female","Male")),
      Age = as.numeric(.data[["Age"]])
    ) %>%
    filter(is.finite(y), is.finite(Age)) %>%
    filter(iqr_keep(y))
}

## ── Interaction plots for significant biomarkers ────────────────────────────────
plot_LxA <- function(bm, dat, by_sex = "Female") {
  df <- prep_bm_df(bm, dat)
  if (nrow(df) < 50 || var(df$y) == 0) return(NULL)
  fit <- lm(y ~ Lifestyle * Age + Sex, data = df)
  
  a_seq <- seq(quantile(df$Age, 0.05, na.rm = TRUE),
               quantile(df$Age, 0.95, na.rm = TRUE), length.out = 100)
  newd <- expand.grid(Age = a_seq,
                      Lifestyle = levels(df$Lifestyle),
                      Sex = factor(by_sex, levels = levels(df$Sex)))
  pr <- as.data.frame(predict(fit, newd, interval = "confidence"))
  newd <- cbind(newd, pr)
  
  ggplot(newd, aes(x = Age, y = fit, color = Lifestyle, fill = Lifestyle)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = LIFESTYLE_COLORS_EXTENDED) +
    scale_fill_manual(values = LIFESTYLE_COLORS_EXTENDED) +
    labs(title = paste0(bm, " — Lifestyle × Age interaction"),
         x = "Age", y = "Predicted trait") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "top")
}

plot_LxS <- function(bm, dat) {
  df <- prep_bm_df(bm, dat)
  if (nrow(df) < 50 || var(df$y) == 0) return(NULL)
  fit <- lm(y ~ Lifestyle * Sex + Age, data = df)
  A <- median(df$Age, na.rm = TRUE)
  newd <- expand.grid(Lifestyle = levels(df$Lifestyle),
                      Sex = levels(df$Sex),
                      Age = A)
  pr <- as.data.frame(predict(fit, newd, interval = "confidence"))
  newd <- cbind(newd, pr)
  
  ggplot(newd, aes(x = Sex, y = fit, color = Lifestyle, group = Lifestyle)) +
    geom_point(position = position_dodge(width = 0.4), size = 2.8) +
    geom_errorbar(aes(ymin = lwr, ymax = upr), width = 0.15,
                  position = position_dodge(width = 0.4)) +
    geom_line(position = position_dodge(width = 0.4)) +
    scale_color_manual(values = LIFESTYLE_COLORS_EXTENDED) +
    labs(title = paste0(bm, " — Lifestyle × Sex interaction"),
         subtitle = paste("Age fixed at", round(A,2)),
         x = "Sex", y = "Predicted trait") +
    theme_minimal(base_size = 14) +
    theme(legend.position = "top")
}

plots_LxA <- map(sig_LxA, ~ plot_LxA(.x, TO_BOOT_STRAP))
plots_LxS <- map(sig_LxS, ~ plot_LxS(.x, TO_BOOT_STRAP))

walk(plots_LxA[!sapply(plots_LxA, is.null)], print)
walk(plots_LxS[!sapply(plots_LxS, is.null)], print)

####################################################################################################
####################################################################################################
####################################################################################################
####################################################################################################
####################################################################################################
# Create a new dataframe to avoid messing up the previous one. 
Data_for_NMR_ANALYSIS_filtered <- RAW_Data_for_NMR_ANALYSIS
Data_for_NMR_ANALYSIS
dim(Data_for_NMR_ANALYSIS_filtered)
Data_for_NMR_ANALYSIS_filtered$lifestyle_group_MW <- relevel(factor(Data_for_NMR_ANALYSIS_filtered$lifestyle_group_MW), ref = "Non_Urban")
table(Data_for_NMR_ANALYSIS_filtered$lifestyle_group_MW)

## LBP/LPS vs NMR Lipoproteins — covariate-adjusted volcano
LBP_var <- "LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml"
# ---- Per-metabolite regression (metabolite ~ LBP + Sex + Age + Lifestyle) ----
run_one <- function(met) {
  # subset minimal columns
  df <- Data_for_NMR_ANALYSIS[, c(met, LBP_var, "Sex", "Age", "lifestyle_group_MW")]
  # coerce types (safe/explicit)
  colnames(df)[1] <- "y"
  df$y  <- as.numeric(df$y)
  df$Age <- as.numeric(df$Age)
  df$Sex <- factor(df$Sex, levels = c("Female","Male"))
  df$lifestyle_group_MW <- factor(df$lifestyle_group_MW, levels = c("Non_Urban","Urban"))
  
  # keep complete finite rows
  keep <- is.finite(df$y) & is.finite(df[[LBP_var]]) & is.finite(df$Age) &
    !is.na(df$Sex) & !is.na(df$lifestyle_group_MW)
  df <- df[keep, , drop = FALSE]
  if (nrow(df) < 10 || var(df$y, na.rm = TRUE) == 0) {
    return(c(Metabolite = met, Beta = NA_real_, P = NA_real_))
  }
  
  # simple formula: create temp column 'LBP' to avoid tidy-eval
  df$LBP <- df[[LBP_var]]
  fit <- lm(y ~ LBP + Sex + Age + lifestyle_group_MW, data = df)
  
  co <- summary(fit)$coefficients
  beta <- if ("LBP" %in% rownames(co)) co["LBP", "Estimate"] else NA_real_
  pval <- if ("LBP" %in% rownames(co)) co["LBP", "Pr(>|t|)"] else NA_real_
  
  c(Metabolite = met, Beta = beta, P = pval)
}

# ---- Run across metabolites & prep table ----
res_mat <- do.call(rbind, lapply(metabolite_cols, run_one))
volcano_df <- as.data.frame(res_mat, stringsAsFactors = FALSE)
volcano_df$Beta <- as.numeric(volcano_df$Beta)
volcano_df$P    <- as.numeric(volcano_df$P)
volcano_df$FDR  <- p.adjust(volcano_df$P, method = "fdr")
volcano_df$neglog10P <- -log10(volcano_df$P)

### Thresholds of P
thr_p   <- 0.05
thr_fdr <- 0.05
volcano_df$SigDir <- ifelse(
  volcano_df$P < thr_p & volcano_df$Beta > 0, "Positive (sig)",
  ifelse(volcano_df$P < thr_p & volcano_df$Beta < 0, "Negative (sig)", "NS"))
volcano_df$SigDir <- factor(volcano_df$SigDir,
                            levels = c("Negative (sig)", "NS", "Positive (sig)"))

# ---- Volcano plot ----
volcano_df$label_hit <- volcano_df$P < thr_p # (RAW P-VALUE) 
#volcano_df$label_hit <- volcano_df$FDR < thr_fdr # (FDR P-value)


# make sure thr_fdr is defined (e.g., thr_fdr <- 0.05)

ggplot(volcano_df, aes(x = Beta, y = neglog10P)) +
  geom_point(aes(color = SigDir), size = 2.2, alpha = 0.9) +
  # ↓ add this line to label only significant points
  geom_text(
    data = subset(volcano_df, SigDir != "NS"),
    aes(label = Metabolite, color = SigDir),
    vjust = -0.6, size = 3, show.legend = FALSE, check_overlap = TRUE
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(thr_fdr), linetype = "dotted") +
  scale_color_manual(
    values = c(
      "Negative (sig)" = "#377eb8",  # blue
      "NS"             = "grey75",   # grey
      "Positive (sig)" = "#e41a1c"   # red
    ),
    guide = guide_legend(title = NULL)
  ) +
  labs(
    title = "LBP-associated metabolites (adjusted for Sex, Age, Lifestyle)",
    x = expression(beta[LBP]),
    y = expression(-log[10](p))
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())



####################################################################################################
####################################################################################################
####################################################################################################
####################################################################################################
####################################################################################################
####################################################################################################
#########################################################################################################
## Test for statistical differences in Subclass abundance ## ALL of them
# Load libraries
colnames(Data_for_NMR_ANALYSIS)
# ---- 1. Reshape and annotate all lipoprotein data ----
STAT_data <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(lifestyle_group_MW, Age, Sex, matches("^(XL|L|M|S)_(HDL|LDL|VLDL|IDL)_.+")) %>%
  pivot_longer(cols = matches("^(XL|L|M|S)_(HDL|LDL|VLDL|IDL)_.+"),
    names_to = "Molecule", values_to = "Value"
  ) %>%
  separate(Molecule, into = c("Size", "Lipoprotein", "Component"), sep = "_", remove = FALSE) %>%
  mutate(
    SubClass = case_when(
      Size == "XL" ~ "Extra Large",
      Size == "L"  ~ "Large",
      Size == "M"  ~ "Medium",
      Size == "S"  ~ "Small",
      TRUE ~ NA_character_),
    Lipoprotein = toupper(Lipoprotein),
    Particle = case_when(
      Component == "P"  ~ "No. of Particles",
      Component == "C"  ~ "Cholesterol",
      Component == "TG" ~ "Triglycerides",
      Component == "PL" ~ "Phospholipids",
      Component == "CE" ~ "Cholesterol Ester",
      Component == "FC" ~ "Free Cholesterol",
      Component == "L"  ~ "Total Lipids",
      TRUE ~ "Other"
    ),
    Full_Class = paste(SubClass, Lipoprotein, Particle, sep = "_")) %>%
  filter(!is.na(Value), !is.na(lifestyle_group_MW))
##
levels(STAT_data$lifestyle_group_MW)
STAT_data <- STAT_data %>%
  mutate(lifestyle_group_MW = factor(lifestyle_group_MW, levels = c("Urban", "Non_Urban")))

#### Statas
anova_results <- STAT_data %>%
  group_by(Full_Class) %>%
  group_split() %>%
  map_dfr(function(df) {
    molecule <- unique(df$Full_Class)
    model <- lm(Value ~ lifestyle_group_MW + Age + Sex, data = df)
    
    # Type III ANOVA + robust (HC3) correction
    robcov <- vcovHC(model, type = "HC3")
    robtest <- coeftest(model, vcov = robcov)
    
    tibble(
      Full_Class = molecule,
      coef = robtest["lifestyle_group_MWNon_Urban", "Estimate"],
      t_value = robtest["lifestyle_group_MWNon_Urban", "t value"],
      p_value = robtest["lifestyle_group_MWNon_Urban", "Pr(>|t|)"]
    ) }) %>%
  mutate(p_adj = p.adjust(p_value, method = "bonferroni"))

# ---- Summary: Number of Molecules Tested ----
cat("Number of molecules tested:", nrow(anova_results), "\n")
cat("Number of significant molecules (p < 0.05):", sum(anova_results$p_value < 0.05), "\n")
cat("Number of bonferroni-significant molecules (p_adj < 0.05):", sum(anova_results$p_adj < 0.05), "\n")

# ---- 3. Filter significant features (p < 0.05) ----
sig_features <- anova_results %>% filter(p_value < 0.05) %>% pull(Full_Class)

# ---- Merge and prepare volcano data (use beta) ----
volcano_df <- anova_results %>%
  mutate(NegLogP = -log10(p_value),
         NegLogPadj = -log10(p_adj),
         
         Sig_uncorrected = p_value < 0.05,
         Sig_corrected   = p_adj < 0.05,
         
         Beta_direction = case_when(
           !Sig_corrected ~ "Not Significant",
           coef > 0 ~ "Higher in Non_Urban",
           coef < 0 ~ "Higher in Urban", TRUE ~ "Not Significant"))

# ---- Label Top 20 molecules by |beta| ----
top20_names <- volcano_df %>%
  slice_max(order_by = abs(coef), n = 20, with_ties = FALSE) %>% pull(Full_Class)

volcano_df <- volcano_df %>%
  mutate(Highlight_Label = ifelse(Full_Class %in% top20_names, Full_Class, NA_character_))

# ---- Plot Volcano (beta on x, -log10(p_adj) on y) ----
ggplot(volcano_df, aes(x = coef, y = NegLogPadj, color = Beta_direction)) +
  geom_point(size = 3.5, alpha = 0.85) +
  
  # Label top 20 by |beta|
  ggrepel::geom_text_repel(data = dplyr::filter(volcano_df, !is.na(Highlight_Label)),
    aes(label = Highlight_Label),
    size = 2.8, color = "black", max.overlaps = 50,
    box.padding = 0.3, point.padding = 0.2) +
  
  # Threshold lines: uncorrected p and corrected p (as y = -log10(p))
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  geom_hline(yintercept = -log10(0.05 / nrow(anova_results)), linetype = "dotted", color = "blue") +
  
  # Annotations
  annotate("text", x = 0, y = -log10(0.05) + 0.2,
           label = "Uncorrected p = 0.05", size = 3, color = "blue") +
  annotate("text", x = 0, y = -log10(0.05 / nrow(anova_results)) + 0.2,
           label = "Bonferroni adj p = 0.05", size = 3, color = "blue") +
  
  # Color scheme: Significant = pink/green; Not sig = gray
  scale_color_manual(values = c(
    "Higher in Urban" = URBAN_COLOR, "Higher in Non_Urban" = RURAL_COLOR, "Not Significant" = "gray")) +
  
  labs(title = "Volcano Plot: Lipoprotein Molecules by Lifestyle Group",
       subtitle = paste("N =", nrow(volcano_df), "molecules"),
       x = "Beta (Non_Urban vs Urban; adjusted for Age + Sex)",
       y = "-log10(p-value). bonferroni", color = "Effect Direction") +
  theme_minimal(base_size = 13)

# ---- Boxplot of Top Molecules by Cohen’s D ----
# ---- Boxplot of Top Molecules by Cohen’s D ----# ---- Boxplot of Top Molecules by Cohen’s D ----# ---- Boxplot of Top 5 Molecules by Cohen’s D ----# ---- Boxplot of Top Molecules by Cohen’s D ----# ---- Boxplot of Top 5 Molecules by Cohen’s D ----
top_ones_here <- volcano_df %>%
  slice_max(order_by = abs(coef), n = 30, with_ties = FALSE) %>% pull(Full_Class)

top_ones_data <- STAT_data %>%filter(Full_Class %in% top_ones_here) %>%
  mutate(Full_Class = factor(Full_Class, levels = top_ones_here))

base_plot <- ggplot(top_ones_data, aes(x = lifestyle_group_MW, y = Value, fill = lifestyle_group_MW)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1.5, color = "black") +
  scale_fill_manual(values = LIFESTYLE_COLORS_EXTENDED) +
  labs(
    title = "Top Lipoprotein Molecules by Effect Size (Cohen's d)",
    x = "Lifestyle Group", y = "Scaled Concentration", fill = "Group") +
  theme_minimal(base_size = 13) +
  theme(strip.text = element_text(size = 10, face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))

n_pages <- ceiling(length(top_ones_here) / 9)

for (i in seq_len(n_pages)) {
  p_i <- base_plot + ggforce::facet_wrap_paginate(~ Full_Class, scales = "free_y",
                                 ncol = 3, nrow = 3, page = i)
  print(p_i)
  ggsave(paste0("top_ones_boxplot_page_", i, ".png"), p_i, width = 10, height = 8, dpi = 300)
}
###########################################################################
###########################################################################
###########################################################################
###########################################################################
# Checking for interaction effects
table(Data_for_NMR_ANALYSIS$lifestyle_group_MW)
# --- Evaluate models and store results ---
###########################################################################
# Checking for interaction effects (using the SAME data as the boxplots)
# i.e., STAT_data filtered to top_ones_here (top_ones_data)
###########################################################################
# Use the exact molecules you used for the boxplots
interaction_cols <- top_ones_here

# Data used for interaction testing (same as boxplot data)
interaction_data <- STAT_data %>%
  filter(Full_Class %in% interaction_cols) %>%
  mutate(lifestyle_group_MW = droplevels(lifestyle_group_MW),
    Sex = droplevels(factor(Sex)), Age = as.numeric(Age),
    Value = as.numeric(Value)) %>%
  drop_na(Value, lifestyle_group_MW, Sex, Age)

# --- Evaluate models and store results (LRT: interaction vs no interaction) ---
lrt_summary <- map_dfr(interaction_cols, function(mol) {
  tryCatch({df <- interaction_data %>%
      filter(Full_Class == mol) %>%
      mutate(lifestyle_group_MW = droplevels(lifestyle_group_MW),
        Sex = droplevels(Sex))
    
    if (n_distinct(df$lifestyle_group_MW) < 2 | n_distinct(df$Sex) < 2) {
      stop("Not enough levels in factors for contrasts")}
    
    full_model    <- lm(Value ~ lifestyle_group_MW * Sex + Age, data = df)
    reduced_model <- lm(Value ~ lifestyle_group_MW + Sex + Age, data = df)
    
    lrt   <- anova(reduced_model, full_model)
    p_val <- lrt$`Pr(>F)`[2]
    
    tibble(Full_Class = mol,LRT_p = round(p_val, 6),
      Better_Model = ifelse(p_val < 0.05, "Full (with interaction)", "Reduced (no interaction)"))
  }, error = function(e) {
    message(glue::glue("Skipping {mol} due to error: {e$message}"))
    NULL})
})

# --- Count how many times each model was better ---
full_better    <- sum(lrt_summary$Better_Model == "Full (with interaction)", na.rm = TRUE)
reduced_better <- sum(lrt_summary$Better_Model == "Reduced (no interaction)", na.rm = TRUE)
total <- full_better + reduced_better

cat("\nSummary:\n")
cat(paste("🧪 Full model better in", full_better, "molecules (",
          round(100 * full_better / total, 1), "% )\n"))
cat(paste("⚪ Reduced model better in", reduced_better, "molecules (",
          round(100 * reduced_better / total, 1), "% )\n"))

# --- Plot interaction effects for those where full model was better ---
int_mols <- lrt_summary %>%filter(Better_Model == "Full (with interaction)") %>%
  pull(Full_Class)

interaction_plots <- map(int_mols, function(mol) {df <- interaction_data %>%
    filter(Full_Class == mol) %>%
    mutate(lifestyle_group_MW = droplevels(lifestyle_group_MW),
      Sex = droplevels(Sex))
  
  fit <- lm(Value ~ lifestyle_group_MW * Sex + Age, data = df)
  em  <- emmeans(fit, ~ lifestyle_group_MW * Sex) %>% as.data.frame()
  
  ggplot(em, aes(x = lifestyle_group_MW, y = emmean, colour = Sex, group = Sex)) +
    geom_point(position = position_dodge(0.2), size = 2) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                  width = .1, position = position_dodge(0.2)) +
    geom_line(position = position_dodge(0.2)) +
    scale_colour_manual(values = c(Female = "hotpink", Male = "blue")) +
    labs(title = mol,
         x = "Lifestyle Group", y = "Estimated Mean (±95% CI)", colour = "Sex") +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5, size = 9, face = "bold"),
      legend.position = "none",aspect.ratio = 1,
      panel.border = element_rect(color = "black", fill = NA))
})

# Display plots in 4×4 grid pages
if (length(interaction_plots) == 0) {
  cat("No significant interactions (LRT p < 0.05). Skipping interaction plots.\n")
} else {
  for (i in seq(1, length(interaction_plots), by = 16)) {
    page <- interaction_plots[i:min(i + 15, length(interaction_plots))]
    print(ggarrange(plotlist = page, ncol = 4, nrow = 4))
  }
}
###########################################################################
colnames(Data_for_NMR_ANALYSIS)
table(Data_for_NMR_ANALYSIS$Framingham_10yr_CVD_Risk)
table(Data_for_NMR_ANALYSIS$composite_score)
###########################################################################
# Which metabolites are most strongly associated with cardiovascular risk
# Which metabolites are most strongly associated with cardiovascular risk
# Which metabolites are most strongly associated with cardiovascular risk
# Which metabolites are most strongly associated with cardiovascular risk
###########################################################################
# Initialize result data frames
results_cvd <- data.frame()
results_comp <- data.frame()
###########################################################################
# Run model for each metabolite
for (metabolite in metabolite_cols) {
  current_data <- Data_for_NMR_ANALYSIS %>%
    dplyr::select(Framingham_10yr_CVD_Risk, composite_score, Age, Sex, lifestyle_group_MW, all_of(metabolite)) %>%
    rename(Metabolite = all_of(metabolite)) %>% drop_na()
  if (nrow(current_data) > 6) {
    # ---- Framingham model ----
    model_cvd <- lm(Framingham_10yr_CVD_Risk ~ Metabolite + Age + Sex + lifestyle_group_MW, data = current_data)
    temp_cvd <- tidy(model_cvd) %>% filter(term == "Metabolite") %>%
      mutate(Metabolite = metabolite, N = nrow(current_data), Model = "Framingham",
             corr_r = cor(current_data$Framingham_10yr_CVD_Risk, current_data$Metabolite))
    results_cvd <- bind_rows(results_cvd, temp_cvd)
    # ---- Composite model ----
    model_comp <- glm(composite_score ~ Metabolite + Age + Sex + lifestyle_group_MW,
                      family = quasibinomial(link = "logit"), data = current_data)
    temp_comp <- tidy(model_comp) %>% filter(term == "Metabolite") %>%
      mutate(Metabolite = metabolite, N = nrow(current_data), Model = "Composite",
             corr_r = cor(current_data$composite_score, current_data$Metabolite))
    results_comp <- bind_rows(results_comp, temp_comp)
  } else {
    message(paste("Skipping metabolite:", metabolite, "- insufficient data"))
  }
}
# Combine results
results_combined <- bind_rows(results_cvd, results_comp)
# Adjust p-values and compute confidence intervals
results_combined <- results_combined %>% group_by(Model) %>%
  mutate( FDR = p.adjust(p.value, method = "fdr"), abs_effect = abs(estimate),
    CI_lower = estimate - 1.96 * std.error,
    CI_upper = estimate + 1.96 * std.error) %>% ungroup() %>%
  arrange(Model, desc(abs_effect))
# Split back into separate tables
results_cvd <- results_combined %>% filter(Model == "Framingham")
results_comp <- results_combined %>% filter(Model == "Composite")
# View top predictors for each outcome
head(results_cvd)
head(results_comp)
##
# Extract top 16 metabolite names based on effect size
top16_metabs <- results_comp %>% slice_max(abs_effect, n = 16) %>% pull(Metabolite)
# Subset results_comp for those top metabolites
top_results <- results_comp %>% filter(Metabolite %in% top16_metabs)
# Create plot list using stored model output
plot_list <- lapply(top16_metabs, function(metab) {
  df <- Data_for_NMR_ANALYSIS %>% dplyr::select(composite_score, !!sym(metab)) %>%
    rename(Metabolite = !!sym(metab)) %>% drop_na()
  # Pull corresponding result row
  result_row <- top_results %>% filter(Metabolite == metab)
  beta <- signif(result_row$estimate, 3)
  pval <- signif(result_row$p.value, 3)
  r_val <- signif(result_row$corr_r, 3)
  ##########################################
  ggplot(df, aes(x = Metabolite, y = composite_score)) +
    geom_point(alpha = 0.5) +
    geom_smooth(method = "lm", color = "blue", se = FALSE) +
    labs( title = metab, subtitle = paste0("β = ", beta, ", p = ", pval, ", r = ", r_val),
      x = NULL, y = NULL ) + theme_minimal(base_size = 10) +
    theme(aspect.ratio = 1,
      plot.title = element_text(hjust = 0.5, size = 9, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 8),
      panel.border = element_rect(color = "black", fill = NA))
})
# Display in 4x4 grid
ggarrange(plotlist = plot_list, ncol = 4, nrow = 4)
###########################################################################
# Vector of inflammation biomarker column names and labels
inflammation_map <- c("COLO_C_REACTIVE_PROTEIN_mg/L" = "CRP",
                      "COLO_GLOBULIN_g/L" = "Globulin", "COLO_ALBUMIN_SERUM_g/L" = "Albumin_Kenya_lab",
                      "LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml" = "LBP",
                      "Albumin" = "Albumin_NMR", "GlycA" = "GlycA")
INFLAM_biomarkers <- names(inflammation_map)[names(inflammation_map) %in% colnames(Data_for_NMR_ANALYSIS)]

results <- data.frame(Biomarker = character(), Estimate = numeric(), Std_Error = numeric(), p_value = numeric())

for (biomarker in INFLAM_biomarkers) {
  
  label <- inflammation_map[[biomarker]]  # <-- key fix: label always matches biomarker
  
  df <- Data_for_NMR_ANALYSIS[, c("composite_score", "Age", "Sex", "lifestyle_group_MW", biomarker)]
  df <- na.omit(df)
  
  colnames(df)[colnames(df) == biomarker] <- "BiomarkerValue"  # <-- key fix: clean model term name
  
  model <- glm(composite_score ~ BiomarkerValue + Age + Sex + lifestyle_group_MW,
               family = quasibinomial(link = "logit"), data = df)
  
  coef_info <- summary(model)$coefficients["BiomarkerValue", ]
  
  results <- rbind(results, data.frame(
    Biomarker = label,
    Estimate  = coef_info["Estimate"],
    Std_Error = coef_info["Std. Error"],
    p_value   = coef_info["Pr(>|t|)"]
  ))
}

results <- results[order(results$p_value), ]
results$Lower_CI <- results$Estimate - 1.96 * results$Std_Error
results$Upper_CI <- results$Estimate + 1.96 * results$Std_Error

results$Significance <- cut(results$p_value,
                            breaks = c(-Inf, 0.001, 0.01, 0.05, 0.1, Inf),
                            labels = c("***", "**", "*", ".", "ns"), right = FALSE)

results$Biomarker <- factor(results$Biomarker, levels = results$Biomarker[order(results$p_value)])

ggplot(results, aes(x = Biomarker, y = Estimate)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = Lower_CI, ymax = Upper_CI), width = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_text(aes(label = Significance), vjust = -1.5, size = 5) +
  labs(title = "Inflammation Biomarkers Associated with Composite CVD Score",
       y = "Effect Size (logit scale)", x = "Biomarker",
       caption = "Model: composite_score ~ biomarker + Age + Sex + Lifestyle") +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", hjust = 0.5))


######################################################################################################################################################
######################################################################################################################################################
###########################################################################
###########################################################################
######################################################################################################################################################
###########################################################################
###########################################################################
# Mediattion
# Mediattion
# Mediattion
# Mediattion
# Mediattion
# Mediattion
# Mediattion
# Mediattion
# Define metabolite and inflammation columns
metabolites <- metabolite_cols
inflammations <- inflammation_columns
# Run mediation: Lifestyle → Metabolite → Inflammation
results_mediation_lifestyle_to_inflammation <- list()
for (inflamm in inflammations) {
  message("Analyzing: Lifestyle → ", inflamm, " (mediated by metabolites)")
  inflam_result <- map_dfr(metabolites, function(metab) {
    result <- tryCatch({
      df <- Data_for_NMR_ANALYSIS %>%
        transmute(Inflammation = as.numeric(.data[[inflamm]]),
          Mediator = as.numeric(.data[[metab]]),
          Age,Sex,Lifestyle = lifestyle_group_MW) %>% drop_na()
      if (nrow(df) < 80) {
        message("⚠️ Skipping ", metab, ": too few observations (n = ", nrow(df), ")")
        return(NULL)}
      # Models
      model.M <- lm(Mediator ~ Lifestyle + Age + Sex, data = df)
      model.Y <- lm(Inflammation ~ Mediator + Lifestyle + Age + Sex, data = df)
      # Mediation
      med.out <- mediate(model.M, model.Y, treat = "Lifestyle", mediator = "Mediator",
                         boot = TRUE, sims = 1000)
      # Collect results
      tibble(
        Inflammation     = inflamm,
        Mediator         = metab,
        N                = nrow(df),
        ACME             = med.out$d0,
        ACME_p           = med.out$d0.p,
        ACME_lower       = med.out$d0.ci[1],
        ACME_upper       = med.out$d0.ci[2],
        ADE              = med.out$z0,
        ADE_p            = med.out$z0.p,
        Total_Effect     = med.out$tau.coef,
        Prop_Mediated    = med.out$n0
      )
    }, error = function(e) {
      message("❌ Error for ", metab, " → ", inflamm, ": ", conditionMessage(e))
      return(NULL)
    })
    return(result)
  })
  results_mediation_lifestyle_to_inflammation[[inflamm]] <- inflam_result
}
# Combine all results into one tibble
mediation_all_results <- bind_rows(results_mediation_lifestyle_to_inflammation)
# Add FDR-corrected p-values (Benjamini-Hochberg)
mediation_all_results <- mediation_all_results %>%
  mutate(ACME_p_FDR = p.adjust(ACME_p, method = "fdr"))
dim(mediation_all_results)
# View or save
head(mediation_all_results)
write.csv(mediation_all_results, "Mediation_LifestyleToInflammation.csv", row.names = FALSE)
###########################################################################
# Prepare top hits for plotting
# Prepare top hits for plotting (significant and above effect threshold)
hits_lifestyle <- mediation_all_results %>%
  filter(ACME_p_FDR < 0.05, ACME > 0.05) %>%
  mutate(Pair = paste(Mediator, Inflammation, sep = " → "),
    Label = paste0("p = ", ifelse(ACME_p < .Machine$double.eps,
                     paste0("< ", formatC(.Machine$double.eps, format = "e", digits = 2)),
                     formatC(ACME_p, format = "e", digits = 2)),
      "\nProp. mediated = ", formatC(Prop_Mediated, digits = 2, format = "f")),
    ADE_Direction = ifelse(ADE < 0, "Negative ADE", "Positive ADE")
  )
# Forest plot
ggplot(hits_lifestyle, aes(x = ACME, y = reorder(Pair, ACME))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
  geom_errorbarh(aes(xmin = ACME_lower, xmax = ACME_upper), height = 0.2, color = "gray40") +
  geom_point(aes(color = Inflammation, shape = ADE_Direction), size = 5) +
  geom_text(aes(label = Label), hjust = -0.1, vjust = 0.5, size = 3.5) +
  scale_color_viridis_d(
    option = "D", name = "Inflammation outcome") + scale_shape_manual(
    values = c("Negative ADE" = 17, "Positive ADE" = 16), name = "Direct Effect (ADE)") + 
  labs( title = "Mediation of Lifestyle → Inflammation via Lipoproteins",
    subtitle = "ACME with 95% CI; only ACME > 0.01 & p < 0.05 shown",
    x = "Average Causal Mediation Effect (ACME)",
    y = "Lipoprotein → Inflammation pairs") + theme_minimal(base_size = 14) +
  theme( legend.position = "right",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 11),
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 13)) + expand_limits(x = max(hits_lifestyle$ACME_upper, na.rm = TRUE) * 1.2)
# Filter top 15 for each ADE direction
# NEGATIVE
top_negative_ADE <- hits_lifestyle %>% filter(ADE_Direction == "Negative ADE") %>%
  slice_max(order_by = ACME, n = 35)
# NEGATIVE
ggplot(top_negative_ADE, aes(x = ACME, y = reorder(Pair, ACME))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
  geom_errorbarh(aes(xmin = ACME_lower, xmax = ACME_upper), height = 0.2, color = "gray40") +
  geom_point(aes(color = Inflammation), shape = 17, size = 5) +
  geom_text(aes(label = Label), hjust = -0.1, vjust = 0.5, size = 3.5) +
  scale_color_viridis_d(name = "Inflammation outcome") +
  labs(title = "Top Mediators with Negative ADE",
       subtitle = "ACME with 95% CI; only ACME > 0.01 & p < 0.05 shown",
       x = "Average Causal Mediation Effect (ACME)",
       y = "Lipoprotein → Inflammation pairs") +
  theme_minimal(base_size = 14) +
  theme( legend.position = "right",
         legend.title = element_text(size = 12, face = "bold"),
         legend.text = element_text(size = 11),
         axis.text.y = element_text(size = 11),
         axis.text.x = element_text(size = 11),
         plot.title = element_text(size = 16, face = "bold"),
         plot.subtitle = element_text(size = 13))
# POSITIVE
top_positive_ADE <- hits_lifestyle %>%
  filter(ADE_Direction == "Positive ADE") %>% slice_max(order_by = ACME, n = 30)
#POSITIVE
ggplot(top_positive_ADE, aes(x = ACME, y = reorder(Pair, ACME))) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
  geom_errorbarh(aes(xmin = ACME_lower, xmax = ACME_upper), height = 0.2, color = "gray40") +
  geom_point(aes(color = Inflammation), shape = 16, size = 5) +
  geom_text(aes(label = Label), hjust = -0.1, vjust = 0.5, size = 4.5) +
  scale_color_viridis_d(name = "Inflammation outcome") +
  labs(title = "Top Mediators",
       subtitle = "ACME with 95% CI; only ACME > 0.01 & p < 0.05 shown",
       x = "Average Causal Mediation Effect (ACME)",
       y = "Lipoprotein → Inflammation pairs") +
  theme_minimal(base_size = 14) +
  theme( legend.position = "right",
         legend.title = element_text(size = 18, face = "bold"),
         legend.text = element_text(size = 14),
         axis.text.y = element_text(size = 12),
         axis.text.x = element_text(size = 18),
         plot.title = element_text(size = 25, face = "bold"),
         plot.subtitle = element_text(size = 18))
top_positive_prop <- hits_lifestyle %>% filter(ADE_Direction == "Positive ADE") %>%
  arrange(desc(Prop_Mediated)) %>% slice_head(n = 30)
view(top_positive_prop)
# View or print it
print(top_positive_prop %>% dplyr::select(Pair, ACME, Prop_Mediated, ACME_p, ACME_p_FDR, ADE, ADE_p))

############################################################################################################################
############################################################################################################################
############################################################################################################################

colnames(Data_for_NMR_ANALYSIS)
###########################################################################
table(Data_for_NMR_ANALYSIS$Colombia_C_reactive_protein..mg.L.)
table(Data_for_NMR_ANALYSIS$Colombia_Apolipoprotein_B_..mg.dL.)
table(Data_for_NMR_ANALYSIS$Colombia_albumin__serum..g.dL.)
table(Data_for_NMR_ANALYSIS$Colombia_globulin..g.dL.)
table(Data_for_NMR_ANALYSIS$Colombia_bilirubin_total..mg.dL.)
table(Data_for_NMR_ANALYSIS$Albumin)
table(Data_for_NMR_ANALYSIS$LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml)
table(Data_for_NMR_ANALYSIS$GlycA)
table(Data_for_NMR_ANALYSIS$composite_score)
table(Data_for_NMR_ANALYSIS$Age)
table(Data_for_NMR_ANALYSIS$Sex)
table(Data_for_NMR_ANALYSIS$lifestyle_group_MW)
# Fix LBP values
Data_for_NMR_ANALYSIS$LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml[
  Data_for_NMR_ANALYSIS$LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml < 0
] <- NA
# ---------------------- Visualize Distributions of specific columns of interest ------------------------
# ---------------------- Inflammation Histogram + ANOVA ------------------------
# USE RAW DATA HERE
# Define inflammation biomarkers and display names
inflammation_map <- c("COLO_C_REACTIVE_PROTEIN_mg/L" = "CRP",
  "COLO_GLOBULIN_g/L" = "Globulin", "COLO_ALBUMIN_SERUM_g/L" = "Albumin_Kenya_lab",
  "LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml" = "LBP",
  "Albumin" = "Albumin_NMR", "GlycA" = "GlycA")
# Define custom fill colors for each marker
custom_colors <- c("CRP" = "green", "Globulin" = "gold", "Albumin_Kenya_lab" = "pink",
  "LBP" = "red", "Albumin_NMR" = "steelblue", "GlycA" = "plum1")
# -------------------- Histogram Loop --------------------
for (raw_col in names(inflammation_map)) {
  display_name <- inflammation_map[[raw_col]]
  if (!raw_col %in% colnames(Data_for_NMR_ANALYSIS)) next
  subset_data <- RAW_Data_for_NMR_ANALYSIS %>% dplyr::select(all_of(raw_col)) %>% drop_na()
  if (nrow(subset_data) < 10) next
  p <- ggplot(subset_data, aes(x = .data[[raw_col]])) +
    geom_histogram(bins = 30, fill = custom_colors[display_name], color = "white", alpha = 0.8) +
    labs(title = paste("Distribution of", display_name),
      x = display_name, y = "Frequency") +
    scale_x_continuous(limits = c(0, NA)) +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(size = 14, face = "bold"))
  print(p)
  ggsave(filename = paste0("Histogram_", display_name, ".png"),
    plot = p, width = 4, height = 4, dpi = 300
  )
}
# -------------------- ANOVA or Kruskal-Wallis Loop --------------------
# Initialize results
inflammation_results <- data.frame()
#########
for (raw_col in names(inflammation_map)) {
  name <- inflammation_map[[raw_col]]
  df <- Data_for_NMR_ANALYSIS %>%
    dplyr::select(lifestyle_group_MW, Age, Sex, !!sym(raw_col)) %>% drop_na()
  if (nrow(df) < 10) next
  # Run appropriate test
  if (shapiro.test(df[[raw_col]])$p.value < 0.05) {
    test <- kruskal.test(as.formula(paste0("`", raw_col, "` ~ lifestyle_group_MW")), data = df)
    stat <- unname(test$statistic)
    pval <- test$p.value
    type <- "Kruskal-Wallis"
  } else {
    mod <- lm(as.formula(paste0("`", raw_col, "` ~ lifestyle_group_MW + Age + Sex")), data = df)
    aov_out <- anova(mod)
    stat <- aov_out["lifestyle_group_MW", "F value"]
    pval <- aov_out["lifestyle_group_MW", "Pr(>F)"]
    type <- "ANOVA"
  }
  inflammation_results <- bind_rows(inflammation_results, tibble(
    Molecule = name, Test = type, N = nrow(df),
    Statistic = signif(stat, 4), p_value = signif(pval, 4)
  ))
}
#########
write.csv(inflammation_results, "inflammation_test_summary.csv", row.names = F)
#########
for (i in seq_len(nrow(inflammation_results))) {
  mol <- inflammation_results$Molecule[i]
  raw_col <- names(inflammation_map)[inflammation_map == mol]
  
  df <- Data_for_NMR_ANALYSIS %>%
    dplyr::select(lifestyle_group_MW, !!sym(raw_col)) %>% drop_na()
  
  test_type <- inflammation_results$Test[i]
  stat <- inflammation_results$Statistic[i]
  pval <- inflammation_results$p_value[i]
  
  subtitle_text <- paste0(test_type, ": stat = ", stat, ", p = ", signif(pval, 3))
  
  p <- ggplot(df, aes(x = lifestyle_group_MW, y = .data[[raw_col]], fill = lifestyle_group_MW)) +
    geom_boxplot(alpha = 0.6) +
    scale_fill_manual(values = LIFESTYLE_COLORS_EXTENDED) +
    labs(title = mol,
      subtitle = subtitle_text,
      y = mol, x = "Lifestyle Group") + theme_minimal()
  print(p)
  ggsave(paste0("Boxplot_", mol, ".png"), p, width = 6, height = 4, dpi = 300)
}
#####################################################################################################
# ---------Now I focus on HDL and Inflammation -----------------------------
colnames(Data_for_NMR_ANALYSIS)
# First, define the columns needed for the regression
# Rename specific inflammation columns
HDL_subset_data <- Data_for_NMR_ANALYSIS %>%
  rename(CRP = `COLO_C_REACTIVE_PROTEIN_mg/L`,
    Globulin = `COLO_GLOBULIN_g/L`,
    #Albumin = `Colombia_albumin__serum..g.dL.`,
    #LBP = `LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml`,
    Albumin_NMR = `Albumin`)
#HDL_subset_data <- Data_for_NMR_ANALYSIS %>%
  #rename(Albumin_NMR = `Albumin`)
dim(HDL_subset_data)
# Define inflammation biomarkers
inflammation_cols <- c("GlycA", "Albumin_NMR", "CRP", "Globulin" )
colnames(HDL_subset_data)
# Define metabolite columns based on column indices
metabolite_indices <- c(8:187) ## All of them 
metabolite_cols <- colnames(HDL_subset_data)[metabolite_indices]
# --------------------------- LM Regression with Inflammation phenotypes ------------------------------
# loop to run linear models and collect results
run_lm_models <- function(inflam, metabolite_cols, data) {
  results <- data.frame()
  for (metab in metabolite_cols) {
    if (!metab %in% colnames(data)) next  # Skip if column missing
    # Select only relevant columns and drop NA from them
    df <- data %>% dplyr::select(all_of(c(metab, inflam, "lifestyle_group_MW", "Age", "Sex"))) %>%
      drop_na(.data[[inflam]], .data[[metab]])
    if (nrow(df) < 10) next  # Skip if too few observations
    # Fit model and handle possible errors
    model <- tryCatch(
      lm(as.formula(paste(metab, "~", inflam, "+ lifestyle_group_MW + lifestyle_group_MW:Sex + Age + Sex")), data = df),
      error = function(e) NULL)
    if (!is.null(model)) {
      coefs <- broom::tidy(model) %>% filter(term == inflam) %>%
      results <- bind_rows(results, coefs)
    }
  }
  return(results)
}
##
all_results <- list()
for (inflam in inflammation_cols) {
  cat("Analyzing:", inflam, "\n")
  res <- run_lm_models(inflam, metabolite_cols, HDL_subset_data)
  total_tests <- nrow(res)
  cat("  Total tests:", total_tests, "\n")
  if (total_tests > 0) {
    res$adj_p <- p.adjust(res$p_value, method = "fdr")
    cat("passed fdr:", sum(res$adj_p < 0.05), "\n")
    all_results[[inflam]] <- res  # ✅ Store *all* results, not just significant ones
  } else { all_results[[inflam]] <- data.frame() }
}
##
for (inflam in names(all_results)) {
  neg_hits <- all_results[[inflam]] %>% filter(Beta < 0 & adj_p < 0.05) %>% arrange(Beta)  # Sort from most negative to least negative
  if (nrow(neg_hits) > 0) {
    cat("\n🔽 Negative associations for", inflam, "(adj p < 0.05):\n")
    print(neg_hits %>% dplyr::select(Metabolite, Predictor, Beta, p_value, adj_p))
  } else { cat("\n🔸 No negative associations found for", inflam, "\n")
  }
}
##
##
# ── VENN ────────────────
preds <- c("GlycA", "Albumin_NMR", "CRP", "Globulin")
# ── 2. build a named list of metabolite vectors  ─────────────
set_list <- map(preds, function(pr) {
  all_results[[pr]] %>% filter(Beta < 0, adj_p < 0.05) %>%     # negative-hit criterion
    pull(Metabolite) %>% unique() }) %>% set_names(preds)
# quick peek
str(set_list, max.level = 1)
p_neg <- ggVennDiagram(set_list,label_alpha = 0,label = "count" ) +
  scale_fill_distiller(palette = "Greens") +
  ggtitle("Overlap of negatively associated Lipoproteins")
p_neg$layers[[2]]$aes_params$size <- 10  # 🧠 Region count size
p_neg$layers[[3]]$aes_params$size <- 5  # 🧠 Set label size
p_neg + theme(
  plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
  text = element_text(size = 20),
  legend.text = element_text(size = 13),
  plot.caption = element_text(size = 20)
)
print(intersect(set_list[["GlycA"]], set_list[["Albumin_NMR"]]))
for (inflam in names(all_results)) {
  neg_hits <- all_results[[inflam]] %>% filter(Beta < 0 & adj_p < 0.05)  # Filter by raw p-value
  if (nrow(neg_hits) > 0) {
    cat("\n🔽 Negative associations for", inflam, "(adj_p < 0.05):\n")
    print(neg_hits %>% dplyr::select(Metabolite, Predictor, Beta, p_value, adj_p))
  } else { cat("\n🔸 No negative associations found for", inflam, "\n") }
}
# Save each inflammation marker's results as a separate CSV
for (inflamm in names(all_results)) {
  result_df <- all_results[[inflamm]]
  if (nrow(result_df) > 0) { file_name <- paste0("LM_results_", inflamm, ".csv")
    write_csv(result_df, file_name) }
}
# ── VENN: Positive Associations ────────────────
# Build list of positively associated metabolites per inflammation marker
positive_set_list <- map(preds, function(pr) {
  all_results[[pr]] %>%
    filter(Beta > 0, adj_p < 0.05) %>%
    pull(Metabolite) %>%
    unique()
}) %>% set_names(preds)

# Plot positive Venn
p_pos <- ggVennDiagram(positive_set_list, label = "count", label_alpha = 0) +
  scale_fill_distiller(palette = "Purples") +
  ggtitle("Overlap of positively associated Lipoproteins")

p_pos$layers[[2]]$aes_params$size <- 10  # 🧠 Region count size
p_pos$layers[[3]]$aes_params$size <- 5  # 🧠 Set label size

p_pos + theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    text = element_text(size = 20),
    legend.text = element_text(size = 13),
    plot.caption = element_text(size = 20)
  )
####################################################################################################
plot_neg_associations <- function(inflam, all_results, data) {
  if (inflam == "Albumin_NMR" && !"Albumin_NMR" %in% names(data)) {
    data <- data %>% rename(Albumin_NMR = Albumin)}
  neg_hits <- all_results[[inflam]] %>% filter(Beta < 0 & adj_p < 0.05)
  if (nrow(neg_hits) == 0) {
    message("🔸 No negative associations for ", inflam)
    return(NULL) }
  plots <- list()
  for (i in seq_len(nrow(neg_hits))) {
    metab <- neg_hits$Metabolite[i]
    beta_val <- signif(neg_hits$Beta[i], 3)
    p_val <- signif(neg_hits$p_value[i], 3)
    df <- data %>% dplyr::select(all_of(c(inflam, metab))) %>%
      rename(Inflam = all_of(inflam), Metab = all_of(metab)) %>% drop_na()
    
    color <- if (grepl("HDL", metab)) "green3" else "black"
    
    p <- ggplot(df, aes(x = Inflam, y = Metab)) +
      geom_point(color = color, size = 2, alpha = 0.8) +
      geom_smooth(method = "lm", se = FALSE, color = "red") +
      labs( title = metab, subtitle = paste0("β = ", beta_val, ", p = ", p_val),
        x = inflam, y = metab) + theme_minimal(base_size = 14) +
      theme( plot.title = element_text(size = 16, face = "bold"),
        plot.subtitle = element_text(size = 13),
        axis.title = element_text(size = 14),
        axis.text = element_text(size = 12) ) + coord_fixed()  # keep square aspect ratio
    plots[[i]] <- p
  }
  # Arrange plots in a 3 x 4 grid
  fig <- ggarrange(plotlist = plots, ncol = 4, nrow = 3)
  print(fig)
  return(fig)
}
# One plot per inflammation marker
glyca_plot <- plot_neg_associations("GlycA", all_results, Data_for_NMR_ANALYSIS)
albumin_plot <- plot_neg_associations("Albumin_NMR", all_results, Data_for_NMR_ANALYSIS)
####################################################################################################
## -------------------------------------------- Assessing subclass abundances ----------------------
## -------------------------------------------- HDL Subclass Pie Charts --------------------------
# ---- Select HDL Columns (only) ----
hdl_columns <- grep("^((XL|L|M|S)_)?HDL_", colnames(RAW_Data_for_NMR_ANALYSIS), value = TRUE, perl = TRUE)

additional_cols <- c("lifestyle_group_MW", "Total_C", "Unique.ID", "Age", "Sex")

# ---- Subset ----
HDL_subset_data <- RAW_Data_for_NMR_ANALYSIS %>% dplyr::select(all_of(c(hdl_columns, additional_cols)))

# ---- Figure out which subclass prefixes actually exist (XL/L/M/S) ----
present_prefixes <- c("XL", "L", "M", "S")[c("XL", "L", "M", "S") %in%
                                             sub("^([A-Z]+)_.*$", "\\1", hdl_columns)]

# Build a regex that only matches present subclasses, so missing ones are automatically skipped
if (length(present_prefixes) == 0) {
  message("No HDL subclass columns found with XL/L/M/S prefixes. Skipping HDL pie charts.")
} else {
  
  prefix_regex <- paste0("^(", paste0(present_prefixes, collapse = "|"), ")_HDL_")
  
  # ---- Reshape to Long Format and Annotate ----
  hdl_long <- HDL_subset_data %>%
    dplyr::select(lifestyle_group_MW, matches(prefix_regex)) %>%
    pivot_longer(cols = -lifestyle_group_MW, names_to = "HDL_Type", values_to = "Value") %>%
    mutate(
      SubClass = case_when(
        str_starts(HDL_Type, "XL_") ~ "Extra Large",
        str_starts(HDL_Type, "L_")  ~ "Large",
        str_starts(HDL_Type, "M_")  ~ "Medium",
        str_starts(HDL_Type, "S_")  ~ "Small",
        TRUE ~ NA_character_
      ),
      Particle = case_when(
        str_detect(HDL_Type, "_FC$") ~ "Free Cholesterol",
        str_detect(HDL_Type, "_PL$") ~ "Phospholipids",
        str_detect(HDL_Type, "_CE$") ~ "Cholesterol Ester",
        str_detect(HDL_Type, "_TG$") ~ "Triglycerides",
        str_detect(HDL_Type, "_C$")  ~ "Cholesterol",
        str_detect(HDL_Type, "_P$")  ~ "No. of Particles",
        str_detect(HDL_Type, "_L$")  ~ "Total Lipids",
        TRUE ~ NA_character_
      )
    ) %>% filter(!is.na(SubClass), !is.na(Particle))
  
  # ---- Calculate Summary Stats Per Lifestyle ----
  hdl_summary <- hdl_long %>%
    group_by(lifestyle_group_MW, Particle, SubClass) %>%
    summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    group_by(lifestyle_group_MW, Particle) %>%
    mutate( Total_Mean = sum(Mean_Value),
      Percentage = (Mean_Value / Total_Mean) * 100,
      Label = paste0(round(Percentage, 1), "%")
    ) %>% ungroup()
  
  # ---- Add Whole Population Summary ----
  hdl_whole_summary <- hdl_long %>%
    group_by(Particle, SubClass) %>%
    summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    group_by(Particle) %>%
    mutate( Total_Mean = sum(Mean_Value),
      Percentage = (Mean_Value / Total_Mean) * 100,
      Label = paste0(round(Percentage, 1), "%"),
      lifestyle_group_MW = "WholePopulation") %>% ungroup()
  
  # ---- Combine ----
  hdl_combined_summary <- bind_rows(hdl_summary, hdl_whole_summary) %>%
    mutate(lifestyle_group_MW = as.character(lifestyle_group_MW)) %>%
    filter(!is.na(lifestyle_group_MW))
  
  # ---- Colors (HDL-only) ----
  hdl_colors <- c("Small" = "#8B5FBF", "Medium" = "plum1", "Large" = "#A7BA42", "Extra Large" = "springgreen")
  hdl_colors <- hdl_colors[names(hdl_colors) %in% unique(hdl_combined_summary$SubClass)]
  
  # ---- Loop through each lifestyle group and save a pie chart per group ----
  unique_lifestyles <- unique(hdl_combined_summary$lifestyle_group_MW)
  for (lifestyle in unique_lifestyles) {
    lifestyle_data <- hdl_combined_summary %>% filter(lifestyle_group_MW == lifestyle)
    
    if (nrow(lifestyle_data) == 0) next
    
    lifestyle_data <- lifestyle_data %>% group_by(Particle) %>%
      arrange(desc(SubClass)) %>%
      mutate( ymax = cumsum(Percentage), ymin = lag(ymax, default = 0),
        mid  = (ymin + ymax) / 2) %>% ungroup()
    
    lifestyle_plot <- ggplot(lifestyle_data,
                             aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = SubClass)) +
      geom_rect(color = "white") +
      coord_polar(theta = "y") +
      geom_text(aes(x = 4.5, y = mid, label = Label), size = 3.5) +
      scale_fill_manual(values = hdl_colors) +
      xlim(c(0, 5)) +
      facet_wrap(~Particle) +
      labs(title = paste("HDL Subclass Composition by Lifestyle:", lifestyle),
        fill = "SubClass") +
      theme_void() +
      theme(plot.title = element_text(hjust = 0.5, size = 14),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text = element_text(size = 12))
    print(lifestyle_plot)
    ggsave(
      filename = paste0("HDL_PieChart_", gsub(" ", "_", lifestyle), ".png"),
      plot = lifestyle_plot, width = 10, height = 6, dpi = 300 )
  }
}
####################################################################################################
## -------------------------------------------- LDL Subclass Pie Charts --------------------------
# ---- Select LDL Columns (only; exclude VLDL) ----
ldl_columns <- grep("^((L|M|S)_)?LDL_", colnames(RAW_Data_for_NMR_ANALYSIS), value = TRUE, perl = TRUE)
ldl_columns <- ldl_columns[!grepl("VLDL", ldl_columns)]  # extra safety

additional_cols <- c("lifestyle_group_MW", "Total_C", "Unique.ID", "Age", "Sex")

# ---- Subset ----
LDL_subset_data <- RAW_Data_for_NMR_ANALYSIS %>% dplyr::select(all_of(c(ldl_columns, additional_cols)))

# ---- Figure out which subclass prefixes actually exist (L/M/S) ----
present_prefixes <- c("L", "M", "S")[c("L", "M", "S") %in% sub("^([A-Z]+)_.*$", "\\1", ldl_columns)]

if (length(present_prefixes) == 0) {
  message("No LDL subclass columns found with L/M/S prefixes. Skipping LDL pie charts.")
} else {
  
  prefix_regex <- paste0("^(", paste0(present_prefixes, collapse = "|"), ")_LDL_")
  
  # ---- Reshape to Long Format and Annotate ----
  ldl_long <- LDL_subset_data %>%
    dplyr::select(lifestyle_group_MW, matches(prefix_regex)) %>%
    pivot_longer(cols = -lifestyle_group_MW, names_to = "LDL_Type", values_to = "Value") %>%
    mutate(SubClass = case_when(
        str_starts(LDL_Type, "L_") ~ "Large",
        str_starts(LDL_Type, "M_") ~ "Medium",
        str_starts(LDL_Type, "S_") ~ "Small",
        TRUE ~ NA_character_
      ),Particle = case_when(
        str_detect(LDL_Type, "_FC$") ~ "Free Cholesterol",
        str_detect(LDL_Type, "_PL$") ~ "Phospholipids",
        str_detect(LDL_Type, "_CE$") ~ "Cholesterol Ester",
        str_detect(LDL_Type, "_TG$") ~ "Triglycerides",
        str_detect(LDL_Type, "_C$")  ~ "Cholesterol",
        str_detect(LDL_Type, "_P$")  ~ "No. of Particles",
        str_detect(LDL_Type, "_L$")  ~ "Total Lipids",
        TRUE ~ NA_character_
      )
    ) %>% filter(!is.na(SubClass), !is.na(Particle))
  
  # ---- Calculate Summary Stats Per Lifestyle ----
  ldl_summary <- ldl_long %>%
    group_by(lifestyle_group_MW, Particle, SubClass) %>%
    summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    group_by(lifestyle_group_MW, Particle) %>%
    mutate( Total_Mean = sum(Mean_Value),
      Percentage = (Mean_Value / Total_Mean) * 100,
      Label = paste0(round(Percentage, 1), "%") ) %>% ungroup()
  
  # ---- Add Whole Population Summary ----
  ldl_whole_summary <- ldl_long %>%
    group_by(Particle, SubClass) %>%
    summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    group_by(Particle) %>%
    mutate(Total_Mean = sum(Mean_Value),
      Percentage = (Mean_Value / Total_Mean) * 100,
      Label = paste0(round(Percentage, 1), "%"),
      lifestyle_group_MW = "WholePopulation") %>% ungroup()
  
  # ---- Combine ----
  ldl_combined_summary <- bind_rows(ldl_summary, ldl_whole_summary) %>%
    mutate(lifestyle_group_MW = as.character(lifestyle_group_MW)) %>%
    filter(!is.na(lifestyle_group_MW))
  
  # ---- Colors (LDL-only) ----
  ldl_colors <- c("Small"  = "#1B9E77","Medium" = "#D95F02","Large"  = "cornflowerblue")
  ldl_colors <- ldl_colors[names(ldl_colors) %in% unique(ldl_combined_summary$SubClass)]
  
  # ---- Loop through each lifestyle group and save a pie chart per group ----
  unique_lifestyles <- unique(ldl_combined_summary$lifestyle_group_MW)
  for (lifestyle in unique_lifestyles) {
    lifestyle_data <- ldl_combined_summary %>%
      filter(lifestyle_group_MW == lifestyle)
    if (nrow(lifestyle_data) == 0) next
    lifestyle_data <- lifestyle_data %>%
      group_by(Particle) %>%
      arrange(desc(SubClass)) %>%
      mutate(
        ymax = cumsum(Percentage),
        ymin = lag(ymax, default = 0),
        mid  = (ymin + ymax) / 2) %>% ungroup()
    
    lifestyle_plot <- ggplot(lifestyle_data,
                             aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = SubClass)) +
      geom_rect(color = "white") +
      coord_polar(theta = "y") +
      geom_text(aes(x = 4.5, y = mid, label = Label), size = 3.5) +
      scale_fill_manual(values = ldl_colors) +
      xlim(c(0, 5)) +
      facet_wrap(~Particle) +
      labs(title = paste("LDL Subclass Composition by Lifestyle:", lifestyle), fill = "SubClass") +
      theme_void() +
      theme(plot.title = element_text(hjust = 0.5, size = 14),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text = element_text(size = 12))
    
    print(lifestyle_plot)
    
    ggsave(filename = paste0("LDL_PieChart_", gsub(" ", "_", lifestyle), ".png"),
      plot = lifestyle_plot, width = 10, height = 6, dpi = 300)
  }
}
#########################################################################################################
####################################################################################################
## -------------------------------------------- VLDL Subclass Pie Charts --------------------------
# ---- Select VLDL Columns (only) ----
vldl_columns <- grep("^((XL|L|M|S)_)?VLDL_", colnames(RAW_Data_for_NMR_ANALYSIS), value = TRUE, perl = TRUE)

additional_cols <- c("lifestyle_group_MW", "Total_C", "Unique.ID", "Age", "Sex")

# ---- Subset ----
VLDL_subset_data <- RAW_Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c(vldl_columns, additional_cols)))

# ---- Figure out which subclass prefixes actually exist (XL/L/M/S) ----
present_prefixes <- c("XL", "L", "M", "S")[c("XL", "L", "M", "S") %in% sub("^([A-Z]+)_.*$", "\\1", vldl_columns)]

# Build a regex that only matches present subclasses, so missing ones are automatically skipped
if (length(present_prefixes) == 0) {
  message("No VLDL subclass columns found with XL/L/M/S prefixes. Skipping VLDL pie charts.")
} else {
  
  prefix_regex <- paste0("^(", paste0(present_prefixes, collapse = "|"), ")_VLDL_")
  
  # ---- Reshape to Long Format and Annotate ----
  vldl_long <- VLDL_subset_data %>%
    dplyr::select(lifestyle_group_MW, matches(prefix_regex)) %>%
    pivot_longer(cols = -lifestyle_group_MW, names_to = "VLDL_Type", values_to = "Value") %>%
    mutate(
      SubClass = case_when(
        str_starts(VLDL_Type, "XL_") ~ "Extra Large",
        str_starts(VLDL_Type, "L_")  ~ "Large",
        str_starts(VLDL_Type, "M_")  ~ "Medium",
        str_starts(VLDL_Type, "S_")  ~ "Small",
        TRUE ~ NA_character_
      ),
      Particle = case_when(
        str_detect(VLDL_Type, "_FC") ~ "Free Cholesterol",
        str_detect(VLDL_Type, "_PL") ~ "Phospholipids",
        str_detect(VLDL_Type, "_CE") ~ "Cholesterol Ester",
        str_detect(VLDL_Type, "_TG") ~ "Triglycerides",
        str_detect(VLDL_Type, "_C")  ~ "Cholesterol",
        str_detect(VLDL_Type, "_P")  ~ "No. of Particles",
        str_detect(VLDL_Type, "_L")  ~ "Total Lipids",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(SubClass), !is.na(Particle))
  
  # ---- Calculate Summary Stats Per Lifestyle ----
  vldl_summary <- vldl_long %>%
    group_by(lifestyle_group_MW, Particle, SubClass) %>%
    summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    group_by(lifestyle_group_MW, Particle) %>%
    mutate(
      Total_Mean = sum(Mean_Value),
      Percentage = (Mean_Value / Total_Mean) * 100,
      Label = paste0(round(Percentage, 1), "%")
    ) %>%
    ungroup()
  
  # ---- Add Whole Population Summary ----
  vldl_whole_summary <- vldl_long %>%
    group_by(Particle, SubClass) %>%
    summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    group_by(Particle) %>%
    mutate(
      Total_Mean = sum(Mean_Value),
      Percentage = (Mean_Value / Total_Mean) * 100,
      Label = paste0(round(Percentage, 1), "%"),
      lifestyle_group_MW = "WholePopulation"
    ) %>%
    ungroup()
  
  # ---- Combine ----
  vldl_combined_summary <- bind_rows(vldl_summary, vldl_whole_summary) %>%
    mutate(lifestyle_group_MW = as.character(lifestyle_group_MW)) %>%
    filter(!is.na(lifestyle_group_MW))
  
  # ---- Colors (new set; not your HDL/LDL ones) ----
  vldl_colors <- c(
    "Small"       = "#E69F00",  # amber
    "Medium"      = "#56B4E9",  # sky blue
    "Large"       = "#009E73",  # green
    "Extra Large" = "#CC79A7"   # magenta
  )
  
  # keep only colors for subclasses that exist in your data
  vldl_colors <- vldl_colors[names(vldl_colors) %in% unique(vldl_combined_summary$SubClass)]
  
  # ---- Loop through each lifestyle group and save a pie chart per group ----
  unique_lifestyles <- unique(vldl_combined_summary$lifestyle_group_MW)
  
  for (lifestyle in unique_lifestyles) {
    
    lifestyle_data <- vldl_combined_summary %>%
      filter(lifestyle_group_MW == lifestyle)
    
    if (nrow(lifestyle_data) == 0) next
    
    lifestyle_data <- lifestyle_data %>%
      group_by(Particle) %>%
      arrange(desc(SubClass)) %>%
      mutate(
        ymax = cumsum(Percentage),
        ymin = lag(ymax, default = 0),
        mid  = (ymin + ymax) / 2
      ) %>%
      ungroup()
    
    lifestyle_plot <- ggplot(lifestyle_data,
                             aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = SubClass)) +
      geom_rect(color = "white") +
      coord_polar(theta = "y") +
      geom_text(aes(x = 4.5, y = mid, label = Label), size = 3.5) +
      scale_fill_manual(values = vldl_colors) +
      xlim(c(0, 5)) +
      facet_wrap(~Particle) +
      labs(
        title = paste("VLDL Subclass Composition by Lifestyle:", lifestyle),
        fill = "SubClass"
      ) +
      theme_void() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 14),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text = element_text(size = 12))
    print(lifestyle_plot)
    ggsave(
      filename = paste0("VLDL_PieChart_", gsub(" ", "_", lifestyle), ".png"),
      plot = lifestyle_plot,
      width = 10,
      height = 6,
      dpi = 300
    )
  }
}

#########################################################################################################
#########################################################################################################
#########################################################################################################
##Correlation of Field Values and the NMR values
# Step 1: Define the column names for the molecules
################################################################################
## Correlation plots: Field Total Cholesterol vs NMR Cholesterol components for different subclasses
## For each component separately: _C, _CE, _FC
## Output: 3 PNGs (Top 20 each) in 4 x 5 grids
################################################################################

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(purrr)
library(ggpubr)

# ---- 0. Transform + store as Correlation_data ----
Correlation_data <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(
    Unique.ID, lifestyle_group_MW, Age, Sex,
    `Total.cholesterol.mg.dL.`,
    matches("^(XL|L|M|S)_(HDL|LDL|VLDL|IDL)_.+")
  ) %>%
  mutate(`Total.cholesterol.mg.dL.` = as.numeric(`Total.cholesterol.mg.dL.`)) %>%
  pivot_longer(
    cols = matches("^(XL|L|M|S)_(HDL|LDL|VLDL|IDL)_.+"),
    names_to = "Molecule",
    values_to = "Value"
  ) %>%
  separate(Molecule, into = c("Size", "Lipoprotein", "Component"), sep = "_", remove = FALSE) %>%
  mutate(
    Lipoprotein = toupper(Lipoprotein),
    Value = as.numeric(Value)
  ) %>%
  filter(!is.na(Value), !is.na(`Total.cholesterol.mg.dL.`))

# ---- 1. Helper: Top 20 correlation grid for a given Component ----
plot_top20_component <- function(Correlation_data,
                                 component_keep = c("C", "CE", "FC"),
                                 out_png = "Top20.png",
                                 field_col = "Total.cholesterol.mg.dL.") {
  
  # Compute Spearman per Molecule (within the component)
  corr_tbl <- Correlation_data %>%
    filter(Component %in% component_keep) %>%
    group_by(Molecule) %>%
    summarise(
      rho = suppressWarnings(cor(.data[[field_col]], Value, method = "spearman", use = "complete.obs")),
      n   = sum(complete.cases(.data[[field_col]], Value)),
      .groups = "drop"
    ) %>%
    filter(!is.na(rho), n >= 10) %>%
    mutate(abs_rho = abs(rho)) %>%
    slice_max(order_by = abs_rho, n = 20, with_ties = FALSE)
  
  top_mols <- corr_tbl$Molecule
  
  # Make plots
  plots <- map(top_mols, function(mol) {
    df <- Correlation_data %>%
      filter(Molecule == mol, Component %in% component_keep) %>%
      drop_na(Value, .data[[field_col]])
    
    rho_val <- corr_tbl %>% filter(Molecule == mol) %>% pull(rho)
    
    ggplot(df, aes(x = Value, y = .data[[field_col]])) +
      geom_point(alpha = 0.25) +
      geom_smooth(method = "lm", se = FALSE, color = "black") +
      labs(
        title = mol,
        x = mol,
        y = field_col
      ) +
      annotate(
        "text",
        x = -Inf, y = Inf,
        label = paste0("Spearman ρ = ", round(rho_val, 2)),
        hjust = -0.05, vjust = 1.2,
        size = 3, color = "red"
      ) +
      theme_classic(base_size = 10) +
      theme(
        plot.title = element_text(size = 9),
        axis.title.x = element_text(size = 8),
        axis.title.y = element_text(size = 8),
        axis.text = element_text(size = 7)
      )
  })
  
  # Save grid
  png(out_png, width = 1800, height = 1400, res = 300)
  grid_plot <- ggarrange(plotlist = plots, ncol = 5, nrow = 4)
  print(grid_plot)
  dev.off()
  print(grid_plot)
  return(corr_tbl)
}

# ---- 2. Run 3 separate grids: _C, _CE, _FC ----
top20_C  <- plot_top20_component(
  Correlation_data = Correlation_data,
  component_keep = "C",
  out_png = "TotalChol_Top20_Component_C.png"
)

top20_CE <- plot_top20_component(
  Correlation_data = Correlation_data,
  component_keep = "CE",
  out_png = "TotalChol_Top20_Component_CE.png"
)

top20_FC <- plot_top20_component(
  Correlation_data = Correlation_data,
  component_keep = "FC",
  out_png = "TotalChol_Top20_Component_FC.png"
)

################################################################################
## Make correlation plot grids for:
## 1) HDL field value vs selected HDL NMR molecules (your same structure)
## 2) LDL field value vs selected LDL NMR molecules (same structure)
## 3) Triglycerides field value vs NMR triglyceride content (_TG) top 20 (4 x 5)
################################################################################
subclass_colors <- c(
  "Small" = "#8B5FBF",
  "Medium" = "plum1",        
  "Large" = "#A7BA42",         
  "Extra Large" = "springgreen")
# ------------------------------------------------------------------------------
# A) HDL (Field) vs HDL NMR molecules 
# ------------------------------------------------------------------------------
# ---- Choose HDL molecule columns (edit if needed) ----
hdl_molecule_columns <- c("S_HDL_C","S_HDL_L","S_HDL_P",
  "M_HDL_C","M_HDL_L","M_HDL_P","L_HDL_C","L_HDL_L","L_HDL_P",
  "XL_HDL_C","XL_HDL_L","XL_HDL_P","HDL_P","HDL_L","HDL_C")

HDL_subset_data <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c("HDL.cholesterol.mg.dL", hdl_molecule_columns))) %>%
  mutate(`HDL.cholesterol.mg.dL` = as.numeric(`HDL.cholesterol.mg.dL`)) %>% drop_na()

scaled_HDL <- HDL_subset_data %>%
  mutate(across(c("HDL.cholesterol.mg.dL", all_of(hdl_molecule_columns)), scale))

hdl_plots <- list()

for (molecule in hdl_molecule_columns) {
  
  subclass <- case_when(
    str_starts(molecule, "S_")  ~ "Small",
    str_starts(molecule, "M_")  ~ "Medium",
    str_starts(molecule, "L_")  ~ "Large",
    str_starts(molecule, "XL_") ~ "Extra Large", TRUE ~ "Other")
  
  spearman_corr <- cor(scaled_HDL$HDL.cholesterol.mg.dL, scaled_HDL[[molecule]],
                       method = "spearman", use = "complete.obs")
  
  p <- ggplot(scaled_HDL, aes_string(x = molecule, y = "HDL.cholesterol.mg.dL")) +
    geom_point(alpha = 0.2, color = subclass_colors) +
    geom_smooth(method = "lm", color = "black", se = FALSE) +
    labs(title = paste("Scatter Plot of", molecule),
      x = molecule, y = "HDL (Field)") +
    annotate("text", x = -Inf, y = Inf,
             label = paste0("Spearman: ", round(spearman_corr, 2)),
             hjust = -0.05, vjust = 1.2, color = "red", size = 2) +
    theme_classic() +
    theme(plot.title = element_text(size = 5),
      axis.title.x = element_text(size = 6),
      axis.title.y = element_text(size = 6),
      axis.text = element_text(size = 5))
  
  hdl_plots[[molecule]] <- p
}

png("HDL_Field_vs_NMR_Correlation_Plots.png", width = 1200, height = 1800, res = 300)
print(ggarrange(plotlist = hdl_plots, ncol = 3, nrow = 5))
dev.off()
print(ggarrange(plotlist = hdl_plots, ncol = 3, nrow = 5))

# ------------------------------------------------------------------------------
# B) LDL (Field) vs LDL NMR molecules 
# ------------------------------------------------------------------------------

ldl_molecule_columns <- c(
  "S_LDL_C","S_LDL_L","S_LDL_P","S_LDL_TG","S_LDL_PL","S_LDL_CE","S_LDL_FC",
  "M_LDL_C","M_LDL_L","M_LDL_P","M_LDL_TG","M_LDL_PL","M_LDL_CE","M_LDL_FC",
  "L_LDL_C","L_LDL_L","L_LDL_P","L_LDL_TG","L_LDL_PL","L_LDL_CE","L_LDL_FC",
  "LDL_P","LDL_L","LDL_C","LDL_TG","LDL_PL"
)

# Keep only LDL columns that actually exist in your dataset
ldl_molecule_columns <- ldl_molecule_columns[ldl_molecule_columns %in% colnames(Data_for_NMR_ANALYSIS)]

LDL_subset_data <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c("LDL.cholesterol.mg.dL", ldl_molecule_columns))) %>%
  mutate(`LDL.cholesterol.mg.dL` = as.numeric(`LDL.cholesterol.mg.dL`)) %>% drop_na()

scaled_LDL <- LDL_subset_data %>%
  mutate(across(c("LDL.cholesterol.mg.dL", all_of(ldl_molecule_columns)), scale))

ldl_plots <- list()

for (molecule in ldl_molecule_columns) {
  
  subclass <- case_when(
    str_starts(molecule, "S_") ~ "Small",
    str_starts(molecule, "M_") ~ "Medium",
    str_starts(molecule, "L_") ~ "Large",
    TRUE ~ "Other")
  
  
  spearman_corr <- cor(scaled_LDL$LDL.cholesterol.mg.dL, scaled_LDL[[molecule]],
                       method = "spearman", use = "complete.obs")
  
  p <- ggplot(scaled_LDL, aes_string(x = molecule, y = "LDL.cholesterol.mg.dL")) +
    geom_point(alpha = 0.2, color = subclass_colors) +
    geom_smooth(method = "lm", color = "black", se = FALSE) +
    labs(title = paste("Scatter Plot of", molecule),
      x = molecule, y = "LDL (Field)") +
    annotate("text", x = -Inf, y = Inf,
             label = paste0("Spearman: ", round(spearman_corr, 2)),
             hjust = -0.05, vjust = 1.2, color = "red", size = 2) +
    theme_classic() +
    theme(plot.title = element_text(size = 5),
      axis.title.x = element_text(size = 6),
      axis.title.y = element_text(size = 6),
      axis.text = element_text(size = 5))
  
  ldl_plots[[molecule]] <- p
}

png("LDL_Field_vs_NMR_Correlation_Plots.png", width = 1400, height = 1800, res = 300)
print(ggarrange(plotlist = ldl_plots, ncol = 4, nrow = 6))
dev.off()

print(ggarrange(plotlist = ldl_plots, ncol = 4, nrow = 6))
# ------------------------------------------------------------------------------
# C) Triglycerides (Field) vs NMR TG content: 
# ------------------------------------------------------------------------------
# 1) Build a wide TG-only table (Field TG + all *_TG columns)
TG_subset_data <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c(
    "Triglycerides.mg.dL",
    grep("_TG$", names(Data_for_NMR_ANALYSIS), value = TRUE)
  ))) %>%
  mutate(`Triglycerides.mg.dL` = as.numeric(`Triglycerides.mg.dL`)) %>%
  drop_na()

# (optional) sanity check
colnames(TG_subset_data)

# 2) Pivot to long (now we have Molecule + Value)
TG_long <- TG_subset_data %>%
  tidyr::pivot_longer(
    cols = -`Triglycerides.mg.dL`,
    names_to = "Molecule",
    values_to = "Value"
  ) %>%
  drop_na(Value, `Triglycerides.mg.dL`)

# 3) Compute Spearman correlations + pick Top 20 by |rho|
tg_corr_tbl <- TG_long %>%
  group_by(Molecule) %>%
  summarise(
    rho = suppressWarnings(cor(`Triglycerides.mg.dL`, Value,
                               method = "spearman", use = "complete.obs")),
    n   = sum(complete.cases(`Triglycerides.mg.dL`, Value)),
    .groups = "drop"
  ) %>%
  filter(!is.na(rho), n >= 10) %>%
  mutate(abs_rho = abs(rho)) %>%
  slice_max(order_by = abs_rho, n = 20, with_ties = FALSE)

top_tg_mols <- tg_corr_tbl$Molecule

# 4) Make scatter plots for Top 20
tg_plots <- purrr::map(top_tg_mols, function(mol) {
  
  df <- TG_long %>%
    filter(Molecule == mol) %>%
    drop_na(Value, `Triglycerides.mg.dL`)
  
  rho_val <- tg_corr_tbl %>%
    filter(Molecule == mol) %>%
    pull(rho)
  
  ggplot(df, aes(x = Value, y = `Triglycerides.mg.dL`)) +
    geom_point(alpha = 0.25) +
    geom_smooth(method = "lm", se = FALSE, color = "black") +
    labs(title = mol, x = mol, y = "Triglycerides (Field)") +
    annotate(
      "text",
      x = -Inf, y = Inf,
      label = paste0("Spearman ρ = ", round(rho_val, 2)),
      hjust = -0.05, vjust = 1.2,
      size = 3, color = "red"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(size = 9),
      axis.title.x = element_text(size = 8),
      axis.title.y = element_text(size = 8),
      axis.text = element_text(size = 7)
    )
})

# 5) Save + print grid
png("Triglycerides_Field_vs_NMR_TG_Top20_Correlation_Plots.png",
    width = 1800, height = 1400, res = 300)
print(ggarrange(plotlist = tg_plots, ncol = 5, nrow = 4))
dev.off()

print(ggarrange(plotlist = tg_plots, ncol = 5, nrow = 4))


##
## Working with Distribution of HDL subclasses with another Population
##I found a paper with summary stats from Hong Kong
#The provided data (mean ± SD for each subclass)
# Assign color based on subclass
# Define custom subclass color scheme
subclass_colors <- c(
  "Small" = "#8B5FBF",
  "Medium" = "plum1",        
  "Large" = "#A7BA42",         
  "Extra Large" = "springgreen")
# Input data
hong_kong_data <- data.frame(
  SubClass = c("Extra Large", "Large", "Medium", "Small"),
  Mean_Value = c(0.26, 1.4, 4.9, 15.0),          # Means for each subclass
  SD = c(0.11, 0.9, 1.2, 1.9))
# Calculate percentages and positions
hong_kong_data <- hong_kong_data %>%
  mutate(
    Percentage = Mean_Value / sum(Mean_Value) * 100,
    Label = paste0(round(Percentage, 1), "%"),
    ymax = cumsum(Percentage),
    ymin = c(0, head(ymax, n = -1)),
    mid = (ymax + ymin) / 2)
# Create pie chart with custom colors
pie_chart <- ggplot(hong_kong_data, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = SubClass)) +
  geom_rect(color = "white") +
  coord_polar(theta = "y") +
  geom_text(aes(x = 4.5, y = mid, label = Label), size = 5) +
  xlim(c(0, 5)) +
  scale_fill_manual(values = subclass_colors) +  # Apply custom colors
  labs(title = "HDL Subclass Distribution in the Hong Kong Population") +
  theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 12))
# Save as PNG
print(pie_chart)
ggsave("HDL_Subclass_Distribution_Hong_Kong_PieChart.png", plot = pie_chart, width = 8, height = 6, dpi = 300)

###### LDL subclasses https://pubmed.ncbi.nlm.nih.gov/30911231/
# Create a dataframe for both groups
ldl_data <- data.frame(
  SubClass = rep(c("LDL-1", "LDL-2", "LDL-3", "LDL-4"), 2),
  Mean_Value = c(34.6, 24.9, 5.5, 0.9, 33.8, 15.6, 2.3, 0.04),
  SD = c(10.6, 10.1, 6.7, 2.9, 8.1, 9.5, 3.3, 0.2),
  Group = rep(c("Patients", "Controls"), each = 4))
# Calculate total LDL per group
ldl_data <- ldl_data %>%
  group_by(Group) %>%
  mutate(Total = sum(Mean_Value),
         Percentage = (Mean_Value / Total) * 100,
         Label = paste0(round(Percentage, 1), "%"))
# Create pie chart plot
plot <- ggplot(ldl_data, aes(x = "", y = Percentage, fill = SubClass)) +
  geom_col(width = 1, color = "white") +
  geom_text(aes(label = Label), 
            position = position_stack(vjust = 0.5), 
            color = "white", size = 4) +
  coord_polar(theta = "y") +
  facet_wrap(~ Group) +
  labs(title = "Percentage Distribution of LDL Subclasses by Group", x = NULL, y = NULL) + theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    strip.text = element_text(size = 14),
    legend.title = element_blank(),
    legend.text = element_text(size = 12))
print(plot)

# Save the plot
ggsave("LDL_Subclass_Pie_Distribution_Patients_vs_Controls.png", plot = plot, width = 10, height = 6, dpi = 300)
###############################################################################
###############################################################################
###############################################################################
###############################################################################
# colors you wanted
pal_vec <- LIFESTYLE_COLORS_EXTENDED
# Making a wholeseome location coordinates file
meta_keep <- Cleaned_metadata_file %>%
  dplyr::select(Standardized_name, Y_latitude, X_longitude, county)  # drop Unique.ID
head(meta_keep)

# 1) Dedup ground-truth coords from location_coordinates (one row per Standardized_name)
loc_key <- location_coordinates %>%
  dplyr::select(Standardized_name, Y_latitude, X_longitude, county) %>%
  group_by(Standardized_name) %>%
  summarise(
    Y_latitude  = first(na.omit(Y_latitude)),
    X_longitude = first(na.omit(X_longitude)),
    .groups = "drop"
  )
head(loc_key)
# 2) Bring in any extra names from meta_keep, but prefer ground-truth coords
wholesome_key <- full_join(
  meta_keep %>% dplyr::select(Standardized_name, Y_latitude, X_longitude, county),
  loc_key,
  by = "Standardized_name",
  suffix = c(".meta", ".loc")
) %>%
  mutate(
    Y_latitude  = coalesce(Y_latitude.loc,  Y_latitude.meta),
    X_longitude = coalesce(X_longitude.loc, X_longitude.meta)
  ) %>%
  dplyr::select(Standardized_name, Y_latitude, X_longitude) %>%
  distinct(Standardized_name, .keep_all = TRUE) %>%
  arrange(Standardized_name)
dim(wholesome_key)
# 3) Save for downstream use
write_csv(wholesome_key, "wholesome_location_key.csv")


Key_with_SAMPLING_LOCATION <- All_data %>% dplyr::select(Unique.ID, Sampling.location)

# normalize names once, super simple
norm <- function(x) {
  x %>%
    stringr::str_to_lower() %>% stringi::stri_trans_general("Latin-ASCII") %>%
    stringr::str_replace_all("[^a-z0-9]+", " ") %>% stringr::str_squish()}

meta_n <- wholesome_key %>%
  mutate(name_clean = norm(Standardized_name)) %>% distinct(name_clean, .keep_all = TRUE)

key_n <- Key_with_SAMPLING_LOCATION %>% mutate(name_clean = norm(Sampling.location))

# fuzzy link at ~90% similarity (Jaro–Winkler: distance <= 0.10)
linked <- stringdist_left_join(
  key_n, meta_n, by = c("name_clean" = "name_clean"),
  method = "jw", max_dist = 0.10, distance_col = "dist") %>%
  group_by(Unique.ID) %>% slice_min(dist, with_ties = FALSE) %>% ungroup()

# bring lifestyle (or anything else) from your raw table
raw_min <- RAW_Data_for_NMR_ANALYSIS %>% dplyr::select(Unique.ID, lifestyle_group_MW)

dat_map <- linked %>% left_join(raw_min, by = "Unique.ID")

# final file (same columns as before)
participants_for_temp <- dat_map %>%
  transmute(
    Unique.ID,
    date    = str_extract(Unique.ID, "\\d{4}-\\d{2}-\\d{2}"),
    seq_num = as.integer(str_extract(Unique.ID, "(?<=_)\\d+$")),
    tz      = "Africa/Nairobi",
    lat     = as.numeric(Y_latitude),
    lon     = as.numeric(X_longitude),
    Standardized_name,
    lifestyle = lifestyle_group_MW
  )
dim(participants_for_temp)
# write the file you feed to Python
write_csv(participants_for_temp,
          "/Users/bm0211/RegEx/Water_Energy/HILIC_ms_analysis/participants_for_temp.csv",
          na = "")
dim(participants_for_temp)
###############################################################################
###############################################################################
# 2) counts per location x lifestyle
counts_loc <- dat_map %>%
  dplyr::filter(!is.na(X_longitude), !is.na(Y_latitude),
                !is.na(Standardized_name), !is.na(lifestyle_group_MW)) %>%
  dplyr::mutate(lifestyle_group_MW = factor(lifestyle_group_MW,
                                            levels = c("Non_Urban","Urban"))) %>%
  dplyr::count(Standardized_name, X_longitude, Y_latitude, lifestyle_group_MW, name = "n") %>%
  tidyr::pivot_wider(names_from = lifestyle_group_MW, values_from = n, values_fill = 0) %>%
  dplyr::mutate(total = Non_Urban + Urban,
                prop_urban = ifelse(total > 0, Urban/total, NA_real_))

scale_px <- function(x) 1 + 2.5*sqrt(pmax(as.numeric(x), 0))

m <- leaflet(counts_loc) %>%
  addProviderTiles(providers$CartoDB.Positron) %>%
  addCircleMarkers(
    lng = ~X_longitude, lat = ~Y_latitude,
    radius = ~scale_px(Non_Urban),
    color = unname(pal_vec["Non_Urban"]), fillColor = unname(pal_vec["Non_Urban"]),
    fillOpacity = 0.7, weight = 1
  ) %>%
  addCircleMarkers(
    lng = ~X_longitude, lat = ~Y_latitude,
    radius = ~scale_px(Urban),
    color = unname(pal_vec["Urban"]), fillColor = unname(pal_vec["Urban"]),
    fillOpacity = 0.9, weight = 1
  ) %>%
  addLegend("bottomright", colors = unname(pal_vec), labels = names(pal_vec),
            title = "Lifestyle", opacity = 1)
m

saveWidget(m, "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/Turkana_lifestyle_circles.html",
           selfcontained = FALSE)

# 1) Universe = ALL rows from All_data (keep everything)
all_base <- All_data %>%
  distinct(Unique.ID, Sampling.location) %>%
  mutate(Sampling.location = na_if(str_squish(Sampling.location), ""))

# 2) Bring in Python output (has Standardized_name/lat/lon/etc.)
pyt <- read_csv(csv_path, show_col_types = FALSE)

# 3) LEFT JOIN (All_data → Python). No drops. Compute effective availability flags.
joined <- all_base %>%
  left_join(
    pyt %>% dplyr::select(Unique.ID, Standardized_name, lat, lon, county, lifestyle, date, seq_num),
    by = "Unique.ID"
  ) %>%
  mutate(
    has_name   = !is.na(Standardized_name),
    has_coords = !is.na(lat) & !is.na(lon)
  )

# ---------- A) Record-level list: rows missing name OR coords ----------
rows_missing_any <- joined %>%
  filter(!has_name | !has_coords) %>%
  dplyr::select(Unique.ID, Sampling.location, Standardized_name, lat, lon, county, lifestyle, date, seq_num)

write_csv(
  rows_missing_any,
  "/Users/bm0211/RegEx/Water_Energy/HILIC_ms_analysis/participants_ROWS_missing_name_or_coords_FROM_ALL_BASE.csv",
  na = ""
)
cat("✓ wrote participants_ROWS_missing_name_or_coords_FROM_ALL_BASE.csv\n")

# ---------- B) Location-level status (by Sampling.location) ----------
# For the rollup, keep NA/blank locations as their own bucket so you can see counts.
loc_status <- joined %>%
  group_by(Sampling.location) %>%
  summarise(
    n = n(),
    have_any_name   = any(has_name,   na.rm = TRUE),
    have_any_coords = any(has_coords, na.rm = TRUE),
    all_missing_name   = all(!has_name | is.na(has_name)),
    all_missing_coords = all(!has_coords | is.na(has_coords)),
    n_missing_both = sum((!has_name | is.na(has_name)) & (!has_coords | is.na(has_coords))),
    .groups = "drop"
  )

# Strict: locations where NO row has a standardized name AND NO row has coords
loc_missing_both <- loc_status %>%
  filter(all_missing_name & all_missing_coords) %>%
  arrange(desc(n))

# Add a few example IDs + counties for context
examples <- joined %>%
  filter((!has_name | !has_coords)) %>%
  group_by(Sampling.location) %>%
  summarise(
    example_IDs = paste(head(Unique.ID, 5), collapse = "; "),
    counties    = paste(unique(na.omit(county)), collapse = "; "),
    .groups = "drop"
  )

loc_missing_both_aug <- loc_missing_both %>%
  left_join(examples, by = "Sampling.location")

write_csv(
  loc_missing_both_aug,
  "/Users/bm0211/RegEx/Water_Energy/HILIC_ms_analysis/Sampling_locations_missing_STANDARDIZED_and_COORDS_FROM_ALL_BASE.csv",
  na = ""
)
cat("✓ wrote Sampling_locations_missing_STANDARDIZED_and_COORDS_FROM_ALL_BASE.csv\n")

# Sanity: sizes (joined should equal All_data rows)
cat("\nUniverse sizes:\n")
cat("  All_data rows:     ", nrow(all_base), "\n")
cat("  Python output rows:", nrow(pyt), "\n")
cat("  Joined rows:       ", nrow(joined), " (should equal All_data rows)\n\n")

cat("Sampling.locations with NO standardized name AND NO coordinates:\n")
print(loc_missing_both_aug, n = 50)

###Map with heat data ,,,download the python ran thing..
# ---------- paths ----------
csv_path  <- "/Users/bm0211/RegEx/Water_Energy/HILIC_ms_analysis/participants_with_temp.csv"
out_html  <- "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/temperature_pie_map.html"

# ---------- load & prep ----------
df <- read_csv(csv_path, show_col_types = FALSE) %>%
  filter(!is.na(lat), !is.na(lon), !is.na(t2m_C), !is.na(Standardized_name))
dim(df)
colnames(df)
# bin temps: <20 (blue), 20–28 (green), >28 (red)
df <- df %>%
  mutate(temp_bin = case_when(
    t2m_C < 20    ~ "below20",
    t2m_C <= 30   ~ "mid20_30",
    TRUE          ~ "above30"
  )) %>%
  mutate(temp_bin = factor(temp_bin, levels = c("below20","mid20_30","above30")))

# aggregate per location (median coords), then proportions
sites <- df %>%
  group_by(Standardized_name) %>%
  summarise(
    lon   = median(lon, na.rm = TRUE),
    lat   = median(lat, na.rm = TRUE),
    cold  = sum(temp_bin == "below20",   na.rm = TRUE),
    mild  = sum(temp_bin == "mid20_30",  na.rm = TRUE),
    hot   = sum(temp_bin == "above30",   na.rm = TRUE),
    total = n(),
    .groups = "drop"
  ) %>%
  mutate(
    cold = cold / pmax(total, 1),
    mild = mild / pmax(total, 1),
    hot  = hot  / pmax(total, 1)
  )

# ---------- map styling ----------
pal_temp <- c(below20 = "#2B8CBE", mid20_30 = "#41AB5D", above30 = "#E34A33")
scale_px <- function(n) pmin(70, 18 + 3.2 * sqrt(pmax(n, 0)))  # size by sample size

# matrix for pies (order matches colors below)
chart_mat <- as.matrix(sites[, c("cold","mild","hot")])

# ---------- build map ----------
m <- leaflet(data = sites) %>%
  addProviderTiles(providers$CartoDB.Positron) %>%
  leaflet.minicharts::addMinicharts(
    lng = sites$lon, lat = sites$lat,
    chartdata = chart_mat,
    type  = "pie",
    color = unname(pal_temp[c("below20","mid20_30","above30")]),
    width  = scale_px(sites$total),
    height = scale_px(sites$total),
    opacity = 0.95
  )

# popups (show % + n)
pct <- function(x) sprintf("%.0f%%", 100*x)
popup_txt <- paste0(
  "<b>", sites$Standardized_name, "</b><br/>",
  "n = ", sites$total, "<br/>",
  "<span style='color:", pal_temp['below20'], "'>&lt;20°C</span>: ", pct(sites$cold), "<br/>",
  "<span style='color:", pal_temp['mid20_30'], "'>20–30°C</span>: ", pct(sites$mild), "<br/>",
  "<span style='color:", pal_temp['above30'], "'>&gt;30°C</span>: ", pct(sites$hot)
)

m <- m %>%
  addCircleMarkers(lng = ~lon, lat = ~lat, radius = 6,
                   stroke = TRUE, color = "#555", weight = 1,
                   fill = FALSE, opacity = 0.0, popup = popup_txt) %>%
  addLegend("bottomright",
            colors = unname(pal_temp),
            labels = c("<20°C", "20–30°C", ">30°C"),
            title  = "Temperature bins",
            opacity = 1)

# ---------- view & save ----------
m
dir.create(dirname(out_html), recursive = TRUE, showWarnings = FALSE)
saveWidget(m, out_html, selfcontained = FALSE)
###############################################################################
###############################################################################
# Correlate my data with Thomas
TEMPA <- import("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/temperature.csv")
head(TEMPA)
TEMPA <- dplyr::select(TEMPA, c(1,4,5))
names(TEMPA)[2]<- "HEAT"
names(TEMPA)[3]<- "HEAT_2m"

# 1) pick your heat column (prefer t2m_mean_C, else t2m_C), one row per UID
df_heat <- df %>%
  transmute(Unique.ID, HEAT_df = dplyr::coalesce(t2m_C)) %>%
  filter(!is.na(HEAT_df)) %>%
  group_by(Unique.ID) %>%
  summarise(HEAT_df = mean(HEAT_df, na.rm = TRUE), .groups = "drop")

# 2) ensure TEMPA has one value per UID for HEAT_2m
tempa_heat <- TEMPA %>%
  dplyr::select(Unique.ID, HEAT_2m) %>%
  filter(!is.na(HEAT_2m)) %>%
  group_by(Unique.ID) %>%
  summarise(HEAT_2m = mean(HEAT_2m, na.rm = TRUE), .groups = "drop")

# 3) intersect by UID and run correlations
paired <- inner_join(df_heat, tempa_heat, by = "Unique.ID")

cat("Common UIDs:", nrow(paired), "\n")

pearson <- cor.test(paired$HEAT_df, paired$HEAT_2m, method = "pearson")
spearman <- cor.test(paired$HEAT_df, paired$HEAT_2m, method = "spearman")

print(pearson)
print(spearman)

ggplot(paired, aes(HEAT_df, HEAT_2m)) +
  geom_point(alpha = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_smooth(method = "lm", se = FALSE) +
  labs(x = "Your heat (t2m_mean_C / t2m_C)", y = "HEAT_2m (TEMPA)")

head(df_heat)
###############################################################################
###############################################################################
################################################################################################
################################################################################
################################################################################

################################################################################
# ----Comparing different lifestyle metrics effect on metabolites
# List of lifestyle variables
colnames(Data_for_NMR_ANALYSIS)
lifestyle_vars <- c("lifestyle_group_MW","TA_score_TL_108")
# Store results
signif_counts <- list()
signif_sets <- list()
full_results <- list()
# Loop over lifestyle variables
for (lv in lifestyle_vars) {
  all_coeffs <- data.frame()
  for (metab in metabolite_cols) {
    df <- Data_for_NMR_ANALYSIS %>%
      dplyr::select(all_of(c(lv, "Sex", "Age", metab))) %>%
      rename(Lifestyle = !!lv, Metabolite = !!metab) %>%
      drop_na()
    if (nrow(df) > 6) {
      fit <- lm(Metabolite ~ Lifestyle + Sex + Age, data = df)
      temp <- broom::tidy(fit, conf.int = TRUE) %>%
        mutate(Metabolite = metab)
      if (lv == "lifestyle_group_MW") {
        # Only calculate effect size for lifestyle_group_MW if it's a 2-level factor
        comparison_data <- df %>%
          filter(Lifestyle %in% c("Urban", "Non_Urban")) %>%
          droplevels()
        if (n_distinct(comparison_data$Lifestyle) == 2) {
          eff <- cohen.d(Metabolite ~ Lifestyle, data = comparison_data, hedges.correction = TRUE)
          d_val <- round(eff$estimate, 3)
          d_low <- round(eff$conf.int[1], 3)
          d_high <- round(eff$conf.int[2], 3)
        } else {
          d_val <- NA
          d_low <- NA
          d_high <- NA
        }
        temp <- temp %>%
          mutate(EffectSize_d = ifelse(term == "LifestyleUrban", d_val, NA),
                 CI_d_lower = ifelse(term == "LifestyleUrban", d_low, NA),
                 CI_d_upper = ifelse(term == "LifestyleUrban", d_high, NA))
      } else {
        temp <- temp %>% mutate(EffectSize_d = NA, CI_d_lower = NA, CI_d_upper = NA)
      }
      all_coeffs <- bind_rows(all_coeffs, temp)
    }
  }
  str(all_coeffs)
  if (nrow(all_coeffs) == 0) {
    message("No valid data for ", lv, " — skipping...")
    next
  }
  all_coeffs <- all_coeffs %>%
    mutate(adj_p = p.adjust(p.value, method = "fdr")) %>%
    mutate(Lifestyle_Var = lv)
  # Significant metabolites for Lifestyle terms
  sig_hits <- all_coeffs %>%
    filter(str_detect(term, "Lifestyle")) %>%
    filter(adj_p < 0.05)
  signif_counts[[lv]] <- nrow(sig_hits)
  signif_sets[[lv]] <- unique(sig_hits$Metabolite)
  full_results[[lv]] <- all_coeffs
}
print(all_coeffs, N = 20)
# --- Barplot of significant hits ---
bar_df <- tibble(
  Lifestyle_Var = names(signif_counts),
  Significant_Metabolites = unlist(signif_counts))
##
ggplot(bar_df, aes(x = reorder(Lifestyle_Var, -Significant_Metabolites), y = Significant_Metabolites)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  labs(x = "Lifestyle Variable", y = "FDR-significant Metabolites", title = "Number of Significant Associations") +
  theme_minimal() +
  coord_flip()
# --- Venn diagram for top 4 lifestyle variables ---
top4 <- names(sort(unlist(signif_counts), decreasing = TRUE))[1:4]
ggvenn(signif_sets[top4],
       fill_color = c("#E69F00", "white", "green", "#56B4E9"),
       stroke_size = 0.5, set_name_size = 4)
# --- UpSet plot for selected variables ---
valid_sets <- signif_sets[sapply(signif_sets, length) > 0]
# Get union of all metabolites
all_metabs <- unique(unlist(valid_sets))
# Create binary presence/absence matrix
venn_df <- data.frame(Metabolite = all_metabs)
for (lv in names(valid_sets)) {
  venn_df[[lv]] <- ifelse(venn_df$Metabolite %in% valid_sets[[lv]], 1, 0)
}
# Run UpSet plot
upset(venn_df, sets = names(valid_sets), keep.order = TRUE, sets.bar.color = "#6A5ACD")
# --- Violin plots for shared metabolites across lifestyle variables ---
# --- Define the subset of lifestyle variables to focus on ---
# --- Define the subset of lifestyle variables to focus on ---
selected_lifestyle_vars <- c("lifestyle_group_MW","TA_score_TL_108")
# --- Extract the overlapping metabolites across selected lifestyle variables ---
selected_signif_sets <- signif_sets[selected_lifestyle_vars]
shared_metabs <- Reduce(intersect, selected_signif_sets)
# Prepare data for plotting
plot_data <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(lifestyle_group_MW, Sex, Age, all_of(shared_metabs)) %>%
  drop_na() %>%
  pivot_longer(cols = all_of(shared_metabs), names_to = "Metabolite", values_to = "Value") %>%
  rename(Lifestyle = lifestyle_group_MW)
# Get label information from results table
labels_df <- full_results[["lifestyle_group_MW"]] %>%
  filter(term == "LifestyleUrban", Metabolite %in% shared_metabs) %>%
  dplyr::select(Metabolite, EffectSize_d, adj_p) %>%
  mutate(label = paste0("d = ", round(EffectSize_d, 2),
                        "\nFDR p = ", signif(adj_p, 2)))

# Get model-based predicted means for both groups
mean_ci_df <- full_results[["lifestyle_group_MW"]] %>%
  filter(term %in% c("(Intercept)", "LifestyleUrban"), Metabolite %in% shared_metabs) %>%
  dplyr::select(Metabolite, term, estimate, conf.low, conf.high) %>%
  pivot_wider(names_from = term, values_from = c(estimate, conf.low, conf.high)) %>%
  mutate(
    Non_Urban_mean = .data[["estimate_(Intercept)"]],
    Non_Urban_low  = .data[["conf.low_(Intercept)"]],
    Non_Urban_high = .data[["conf.high_(Intercept)"]],
    Urban_mean     = .data[["estimate_(Intercept)"]] + .data[["estimate_LifestyleUrban"]],
    Urban_low      = .data[["conf.low_(Intercept)"]] + .data[["conf.low_LifestyleUrban"]],
    Urban_high     = .data[["conf.high_(Intercept)"]] + .data[["conf.high_LifestyleUrban"]]
  ) %>% dplyr::select(Metabolite, Urban_mean, Urban_low, Urban_high,
                      Non_Urban_mean, Non_Urban_low, Non_Urban_high)
# Define fill colors
fill_colors <- LIFESTYLE_COLORS_EXTENDED
# Generate violin plots per metabolite with annotation and model-predicted CI
all_violin_plots <- lapply(shared_metabs, function(metab) {
  label_info <- labels_df %>% filter(Metabolite == metab) %>% pull(label)
  mean_ci_row <- mean_ci_df %>% filter(Metabolite == metab)
  # Data for connecting line
  line_df <- data.frame(x = 1, xend = 2,
                        y = mean_ci_row$Non_Urban_mean, yend = mean_ci_row$Urban_mean)
  # Plot
  ggplot(plot_data %>% filter(Metabolite == metab),
         aes(x = factor(Lifestyle, levels = c("Non_Urban", "Urban")), y = Value, fill = Lifestyle)) +
    # Violin and jitter
    geom_violin(trim = FALSE, color = "black") +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.6) +
    # Cyan line connecting model-predicted means
    geom_segment(data = line_df, 
                 aes(x = x, xend = xend, y = y, yend = yend), 
                 color = "cyan", size = 0.7, inherit.aes = FALSE) +
    # Predicted mean & CI for Urban
    geom_pointrange(data = data.frame(Lifestyle = "Urban", 
                                      Value = mean_ci_row$Urban_mean,
                                      ymin = mean_ci_row$Urban_low,
                                      ymax = mean_ci_row$Urban_high),
                    aes(x = Lifestyle, y = Value, ymin = ymin, ymax = ymax),
                    color = "cyan", size = 1, shape = 18, inherit.aes = FALSE) +
    # Predicted mean & CI for Non_Urban
    geom_pointrange(data = data.frame(Lifestyle = "Non_Urban", 
                                      Value = mean_ci_row$Non_Urban_mean,
                                      ymin = mean_ci_row$Non_Urban_low,
                                      ymax = mean_ci_row$Non_Urban_high),
                    aes(x = Lifestyle, y = Value, ymin = ymin, ymax = ymax),
                    color = "cyan", size = 1, shape = 18, inherit.aes = FALSE) +
    # Aesthetic settings
    scale_fill_manual(values = fill_colors, na.value = "gray") +
    labs(x = "Lifestyle Group", y = metab) +
    annotate("text", x = 1.5, y = min(plot_data$Value[plot_data$Metabolite == metab], na.rm = TRUE),
             label = label_info, hjust = 0.5, vjust = 1.2, size = 2.5) +
    theme_minimal(base_size = 10) +
    theme(
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 30, hjust = 1),
      panel.border = element_rect(color = "black", fill = NA),
      legend.position = "none",
      aspect.ratio = 1
    )
})
# Display in 4×4 grids in terminal
for (i in seq(1, length(all_violin_plots), by = 16)) {
  page <- all_violin_plots[i:min(i + 15, length(all_violin_plots))]
  print(ggpubr::ggarrange(plotlist = page, ncol = 4, nrow = 4))
}
###############################################################################
###############################################################################
################################################################################################
################################################################################
################################################################################
