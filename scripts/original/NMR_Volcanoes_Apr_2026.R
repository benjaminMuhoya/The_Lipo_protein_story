################################################################################
## Script to run:
##  - Lifestyle volcano (Cohen's d, Bonferroni)
##  - Lifestyle × Sex interaction scan + plots
## - correlate field values and NMR values
## - The Abundance of the different Subclasses
## - Correlate the NMR subclasses with Diet, Inflammation and Activity
## using Data_for_NMR_ANALYSIS + some other metabolite_cols
################################################################################

## ─────────────────────────── Setup ─────────────────────────────────────────
setwd("/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/NMR_metabolomics/")
## Packages
library(rio)
library(dplyr)
library(tidyr)  
library(purrr)  
library(tibble)   
library(ggplot2)  
library(ggrepel)  
library(emmeans)
library(ggpubr)    
library(glue)       
library(stringr)
library(sandwich)
library(lmtest)   
library(scales)
library(patchwork)
library(mediation)
library(splines)
library(forcats)
library(lme4)
library(lmerTest)
library(ggsci)
library(zCompositions)
library(compositions)
library(vegan)

# =========================================================
## Color Scheme
# =========================================================
# =========================================================
## Color Scheme
# =========================================================
subclass_order <- c(
  "XXL_VLDL", "XL_VLDL", "L_VLDL", "M_VLDL", "S_VLDL", "XS_VLDL",
  "IDL","L_LDL", "M_LDL", "S_LDL",
  "XL_HDL", "L_HDL", "M_HDL", "S_HDL")

subclass_colors <- c(
  "XXL_VLDL" = "#646E3B",
  "XL_VLDL"  = "#8B9E9B",
  "L_VLDL"   = "#C4C1A4",
  "M_VLDL"   = "#EBC999",
  "S_VLDL"   = "#B9885A",
  "XS_VLDL"  = "#446455",
  
  "IDL"      = "#D3DDDC",
  
  "L_LDL"    = "#FDD262",
  "M_LDL"    = "#C7B19C",
  "S_LDL"    = "#EAD3BF",
  
  "XL_HDL"   = "#35A08E",
  "L_HDL"    = "#72BDA3",
  "M_HDL"    = "#B8CCBE",
  "S_HDL"    = "#FCDCBF"
)

vldl_colors <- subclass_colors[c(
  "XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL")]

ldl_colors <- subclass_colors[c("L_LDL","M_LDL","S_LDL")]
names(ldl_colors) <- c("Large_LDL","Medium_LDL","Small_LDL")

HDL_subclass_colors <- subclass_colors[c("XL_HDL","L_HDL","M_HDL","S_HDL")]
names(HDL_subclass_colors) <- c("Extra Large","Large","Medium","Small")

vldl_fill_colors <- c(
  "Extra Extra Large" = unname(subclass_colors["XXL_VLDL"]),
  "Extra Large"       = unname(subclass_colors["XL_VLDL"]),
  "Large"             = unname(subclass_colors["L_VLDL"]),
  "Medium"            = unname(subclass_colors["M_VLDL"]),
  "Small"             = unname(subclass_colors["S_VLDL"]),
  "Extra Small"       = unname(subclass_colors["XS_VLDL"]))

################################################################################
## Load data
################################################################################
RAW_Data_for_NMR_ANALYSIS <- import(
  "/Users/bm0211/RegEx/Water_Energy/2025_Metabolomic_Analysis/RAW_Data_for_NMR_ANALYSIS.csv")
# Keep only rows with valid lifestyle info
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>%
  filter(!is.na(MW_scores_lifestyle), MW_scores_lifestyle != "")
# Collapse lifestyle: Pastoralist + PeriUrban = Rural, Urban = Urban and LEVEL
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>%
  mutate(lifestyle_group_MW = ifelse(MW_scores_lifestyle %in% c("Pastoralist", "PeriUrban"),
      "Rural", "Urban"))

RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW <- factor(
  RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW, levels = c("Rural", "Urban"))

# =========================================================
# Write Nightingale NMR metabolite name key
# =========================================================

nmr_full_names <- colnames(RAW_Data_for_NMR_ANALYSIS)[
  stringr::str_detect(colnames(RAW_Data_for_NMR_ANALYSIS), "^Nightingale_NMR_")
]

nmr_name_key <- tibble(
  Nightingale_NMR_Name = nmr_full_names,
  Clean_Name = stringr::str_remove(nmr_full_names, "^Nightingale_NMR_")
) %>%
  mutate(
    Subclass = case_when(
      str_detect(Clean_Name, "^XXL_") ~ "Extra Extra Large",
      str_detect(Clean_Name, "^XL_")  ~ "Extra Large",
      str_detect(Clean_Name, "^L_")   ~ "Large",
      str_detect(Clean_Name, "^M_")   ~ "Medium",
      str_detect(Clean_Name, "^S_")   ~ "Small",
      str_detect(Clean_Name, "^XS_")  ~ "Extra Small",
      str_detect(Clean_Name, "^(HDL|LDL|VLDL|IDL)_") ~ "Whole",
      TRUE ~ NA_character_
    ),
    
    Lipoprotein = case_when(
      str_detect(Clean_Name, "VLDL") ~ "VLDL",
      str_detect(Clean_Name, "(^|_)LDL") ~ "LDL",
      str_detect(Clean_Name, "HDL") ~ "HDL",
      str_detect(Clean_Name, "IDL") ~ "IDL",
      TRUE ~ NA_character_
    ),
    
    Component = case_when(
      str_detect(Clean_Name, "_P$")  ~ "Particle Concentration",
      str_detect(Clean_Name, "_C$")  ~ "Cholesterol",
      str_detect(Clean_Name, "_TG$") ~ "Triglycerides",
      str_detect(Clean_Name, "_PL$") ~ "Phospholipids",
      str_detect(Clean_Name, "_CE$") ~ "Cholesteryl Esters",
      str_detect(Clean_Name, "_FC$") ~ "Free Cholesterol",
      str_detect(Clean_Name, "_L$")  ~ "Total Lipids",
      TRUE ~ NA_character_
    ),
    
    Pretty_Label = case_when(
      !is.na(Subclass) & !is.na(Lipoprotein) & !is.na(Component) ~
        paste(Subclass, Lipoprotein, Component),
      TRUE ~ Clean_Name
    )
  ) %>%
  dplyr::select(
    Nightingale_NMR_Name,
    Clean_Name,
    Pretty_Label
  )

write.csv(
  nmr_name_key,
  "Nightingale_NMR_metabolite_name_key.csv",
  row.names = FALSE
)

head(nmr_name_key)
################################################################################
## Subset to NMR + key covariates and preprocess
################################################################################
colnames(RAW_Data_for_NMR_ANALYSIS)
# Same column selection you used in the main script
columns_to_keep <- c(1,25,31,590, 49,600,602,875, 888,890,891, 892, 903, 905, 625:874, 589,489:509,404,403)
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>% dplyr::select(all_of(columns_to_keep))
# Remove Nightingale prefix from NMR variables
colnames(RAW_Data_for_NMR_ANALYSIS) <- gsub("^Nightingale_NMR_", "", colnames(RAW_Data_for_NMR_ANALYSIS))
# Drop percentage columns
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>% dplyr::select(-matches("_pct$"), -matches("(?i)\\.PCT$"))
# Numeric columns to log+scale (MAKE SURE same indices in the DATA)
columns_to_process <- c(8:11, 13:192, 195:204)
# Ensure covariates are in the right format
RAW_Data_for_NMR_ANALYSIS <- RAW_Data_for_NMR_ANALYSIS %>%
  mutate(lifestyle_group_MW = dplyr::recode(MW_scores_lifestyle,
                                     "Pastoralist" = "Rural",
                                     "PeriUrban"   = "Rural",
                                     "Urban"       = "Urban") |> 
           factor(levels = c("Rural", "Urban")))
RAW_Data_for_NMR_ANALYSIS$Sex <- as.factor(RAW_Data_for_NMR_ANALYSIS$Sex)
RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW <- as.factor(
  RAW_Data_for_NMR_ANALYSIS$lifestyle_group_MW)
## convert selected columns to numeric
convert_to_numeric <- function(df, columns) {
  for (col in columns) {
    nm <- colnames(df)[col]
    df[[nm]] <- as.numeric(as.character(df[[nm]]))}
  df}

RAW_Data_for_NMR_ANALYSIS <- convert_to_numeric(RAW_Data_for_NMR_ANALYSIS, columns_to_process)

## function to remove outliers via IQR rule
remove_outliers_iqr <- function(df, columns) {
  for (col in columns) {
    nm <- colnames(df)[col]
    if (is.numeric(df[[nm]])) {
      Q1 <- quantile(df[[nm]], 0.25, na.rm = TRUE)
      Q3 <- quantile(df[[nm]], 0.75, na.rm = TRUE)
      IQR <- Q3 - Q1
      lower <- Q1 - 1.5 * IQR
      upper <- Q3 + 1.5 * IQR
      df[[nm]][df[[nm]] < lower | df[[nm]] > upper] <- NA
    }
  }
  df}
#Apply the function on raw data then later on scaled data
RAW_Data_for_NMR_ANALYSIS <- remove_outliers_iqr(RAW_Data_for_NMR_ANALYSIS, columns_to_process)
## Log10-transform and z-score for comparability across multiple traits #:))))
standardize_columns <- function(df, columns) {
  for (col in columns) {
    nm <- colnames(df)[col]
    log_values <- log10(df[[nm]])
    df[[nm]] <- scale(log_values, center = TRUE, scale = TRUE)
  }
  df}

Data_for_NMR_ANALYSIS <- standardize_columns(RAW_Data_for_NMR_ANALYSIS, columns_to_process)

# Outlier removal on transformed data
Data_for_NMR_ANALYSIS <- remove_outliers_iqr(Data_for_NMR_ANALYSIS, columns_to_process)
# Make sure Age is numeric and Sex is factor in the final analysis object
Data_for_NMR_ANALYSIS$Age <- as.numeric(Data_for_NMR_ANALYSIS$Age)
Data_for_NMR_ANALYSIS$Sex <- factor(Data_for_NMR_ANALYSIS$Sex)
################################################################################
## Define metabolite columns
################################################################################
colnames(Data_for_NMR_ANALYSIS)
# These are the metabolites you scan for lifestyle/sex/age effects
metabolite_cols <- names(Data_for_NMR_ANALYSIS[, c(9:11, 15:54, 56:86,89:187, 189:192, 195, 197:200)]) # I excluded Inflammation
################################################################################
## analysis block
################################################################################
## lock lifestyle order again just to make sure (Level1 = Rural, Level2 = Urban)
Data_for_NMR_ANALYSIS$lifestyle_group_MW <- factor(
  Data_for_NMR_ANALYSIS$lifestyle_group_MW, levels = c("Rural", "Urban"))
## Test for statistical differences in Subclass abundance ## ALL of them
## Test for statistical differences in Subclass abundance ## ALL of them
## Test for statistical differences in Subclass abundance ## ALL of them
colnames(Data_for_NMR_ANALYSIS)
# -----------------------------
# choose correction method once
# -----------------------------
p_adjust_method <- "bonferroni"   # or "fdr"
# -----------------------------
# Reshape and annotate all lipoprotein data
# -----------------------------
STAT_data <- Data_for_NMR_ANALYSIS %>%
  dplyr::select( lifestyle_group_MW, Age, Sex,
    matches("^(XL|L|M|S)_(HDL|LDL|VLDL|IDL)_.+"),                # prefixed molecules
    matches("^(HDL|LDL|VLDL|IDL)_(FC|PL|CE|TG|C|P|L)$"),        # non-prefixed molecules
    any_of(c("HDL.cholesterol.mg.dL", "LDL.cholesterol.mg.dL",
             "COLO_APOLIPOPROTEINS_A1_g/L",
             "COLO_APOLIPOPROTEIN_B_g/L"))) %>%
  pivot_longer(cols = -c(lifestyle_group_MW, Age, Sex),
    names_to = "Molecule", values_to = "Value") %>%
  mutate(
    # subclass
    SubClass = case_when(
      str_detect(Molecule, "^XXL_") ~ "Extra Extra Large",
      str_detect(Molecule, "^XL_") ~ "Extra Large",
      str_detect(Molecule, "^L_")  ~ "Large",
      str_detect(Molecule, "^M_")  ~ "Medium",
      str_detect(Molecule, "^S_")  ~ "Small",
      str_detect(Molecule, "^XS_") ~ "Extra Small",
      Molecule %in% c("HDL.cholesterol.mg.dL", "LDL.cholesterol.mg.dL") ~ "Field",
      Molecule == "COLO_APOLIPOPROTEINS_A1_g/L" ~ "ApoA1",
      Molecule == "COLO_APOLIPOPROTEIN_B_g/L" ~ "ApoB",
      str_detect(Molecule, "^(HDL|LDL|VLDL|IDL)_") ~ "Whole",
      TRUE ~ NA_character_
    ),
    
    # lipoprotein class
    Lipoprotein = case_when(
      Molecule == "HDL.cholesterol.mg.dL" ~ "HDL",
      Molecule == "LDL.cholesterol.mg.dL" ~ "LDL",
      Molecule == "COLO_APOLIPOPROTEINS_A1_g/L" ~ "HDL",
      Molecule == "COLO_APOLIPOPROTEIN_B_g/L" ~ "LDL",
      str_detect(Molecule, "VLDL") ~ "VLDL",
      str_detect(Molecule, "(^|_)LDL") ~ "LDL",
      str_detect(Molecule, "HDL") ~ "HDL",
      str_detect(Molecule, "IDL") ~ "IDL",
      TRUE ~ NA_character_
    ),
    
    # particle/content type
    Particle = case_when(
      str_detect(Molecule, "_P$")  ~ "No. of Particles",
      str_detect(Molecule, "_C$")  ~ "Cholesterol",
      str_detect(Molecule, "_TG$") ~ "Triglycerides",
      str_detect(Molecule, "_PL$") ~ "Phospholipids",
      str_detect(Molecule, "_CE$") ~ "Cholesterol Ester",
      str_detect(Molecule, "_FC$") ~ "Free Cholesterol",
      str_detect(Molecule, "_L$")  ~ "Total Lipids",
      Molecule == "HDL.cholesterol.mg.dL" ~ "Field HDL",
      Molecule == "LDL.cholesterol.mg.dL" ~ "Field LDL",
      Molecule == "COLO_APOLIPOPROTEINS_A1_g/L" ~ "ApoA1",
      Molecule == "COLO_APOLIPOPROTEIN_B_g/L" ~ "ApoB",
      TRUE ~ "Other"
    ),
    
    Full_Class = case_when(
      Molecule == "HDL.cholesterol.mg.dL" ~ "Field_HDL",
      Molecule == "LDL.cholesterol.mg.dL" ~ "Field_LDL",
      Molecule == "COLO_APOLIPOPROTEINS_A1_g/L" ~ "ApoA1",
      Molecule == "COLO_APOLIPOPROTEIN_B_g/L" ~ "ApoB",
      !is.na(SubClass) & !is.na(Lipoprotein) & !is.na(Particle) ~
        paste(SubClass, Lipoprotein, Particle, sep = "_"),
      TRUE ~ Molecule)) %>%
  filter(!is.na(Value), !is.na(lifestyle_group_MW), !is.na(Full_Class))

STAT_data <- STAT_data %>%
  mutate(lifestyle_group_MW = factor(lifestyle_group_MW, levels = c("Urban", "Rural")))

# quick check
table(STAT_data$Lipoprotein)

# -----------------------------
# Stats
# -----------------------------
anova_results <- STAT_data %>% group_by(Full_Class) %>%
  group_split() %>% map_dfr(function(df) {
    molecule <- unique(df$Full_Class)
    # keep only complete cases for the model
    df_model <- df %>%
      dplyr::select(Value, lifestyle_group_MW, Age, Sex) %>%
      drop_na()
    # counts used in this analysis
    N_total <- nrow(df_model)
    n_by_group <- table(df_model$lifestyle_group_MW)
    n_urban <- if ("Urban" %in% names(n_by_group)) unname(n_by_group["Urban"]) else 0
    n_Rural <- if ("Rural" %in% names(n_by_group)) unname(n_by_group["Rural"]) else 0
    # skip impossible models
    if (N_total < 5 || n_urban < 2 || n_Rural < 2) {
      return(tibble(
        Full_Class   = molecule,
        coef         = NA_real_,
        t_value      = NA_real_,
        p_value      = NA_real_,
        N            = N_total,
        n_Urban      = n_urban,
        n_Rural  = n_Rural
      ))
    }
    ## The actual Model
    model <- lm(Value ~ lifestyle_group_MW + ns(Age, df = 3) + Sex, data = df_model)
    robcov <- vcovHC(model, type = "HC3")
    robtest <- coeftest(model, vcov = robcov)
    
    tibble(
      Full_Class   = molecule,
      coef         = robtest["lifestyle_group_MWRural", "Estimate"],
      t_value      = robtest["lifestyle_group_MWRural", "t value"],
      p_value      = robtest["lifestyle_group_MWRural", "Pr(>|t|)"],
      N            = N_total,
      n_Urban      = n_urban,
      n_Rural  = n_Rural
    )
  }) %>%
  mutate(p_adj = p.adjust(p_value, method = p_adjust_method))
# -----------------------------
# Summary
# -----------------------------
cat("Number of molecules tested:", nrow(anova_results), "\n")
cat("Number of significant molecules (raw p < 0.05):", sum(anova_results$p_value < 0.05), "\n")
cat("Number of adjusted significant molecules (p_adj < 0.05):", sum(anova_results$p_adj < 0.05), "\n")

# -----------------------------
# Volcano data
# -----------------------------
volcano_df <- anova_results %>%
  mutate(NegLogP = -log10(p_value),
    Sig_corrected = p_adj < 0.05,
    Beta_direction = case_when(
      !Sig_corrected ~ "Not Significant",
      coef > 0 ~ "Rural",
      coef < 0 ~ "Urban",
      TRUE ~ "Not Significant"
    )
  )

# --------------------------------------------------
# Build plot-ready annotations from volcano_df
# --------------------------------------------------
plot_df <- volcano_df %>%
  mutate(
    Lipoprotein = case_when(
      Full_Class == "ApoA1" ~ "HDL",
      Full_Class == "ApoB"  ~ "LDL",
      str_detect(Full_Class, "VLDL") ~ "VLDL",
      str_detect(Full_Class, "LDL")  ~ "LDL",
      str_detect(Full_Class, "HDL")  ~ "HDL",
      TRUE ~ "Other"
    ),
    SubClass = case_when(
      Full_Class == "ApoA1" ~ "ApoA1",
      Full_Class == "ApoB" ~ "ApoB",
      str_detect(Full_Class, "^Extra Extra Large_") ~ "XXL",
      str_detect(Full_Class, "^Extra Large_")       ~ "XL",
      str_detect(Full_Class, "^Large_")             ~ "L",
      str_detect(Full_Class, "^Medium_")            ~ "M",
      str_detect(Full_Class, "^Small_")             ~ "S",
      str_detect(Full_Class, "^Extra Small_")       ~ "XS",
      str_detect(Full_Class, "^Whole_")             ~ "Whole",
      str_detect(Full_Class, "^Field_")             ~ "Field",
      TRUE ~ "Whole"
    ),
    LabelMe = Sig_corrected
  ) %>%
  filter(Lipoprotein %in% c("VLDL", "LDL", "HDL"))
# label strongest corrected hits
label_df <- plot_df %>% filter(Sig_corrected)
# optional: only label strongest corrected hits if too crowded
#label_df <- plot_df %>% filter(LabelMe) %>% arrange(p_adj) %>% slice_head(n = 40)

# --------------------------------------------------
# Threshold labels
# --------------------------------------------------
raw_cutoff <- 0.05

if (p_adjust_method == "bonferroni") {
  corrected_raw_cutoff <- 0.05 / nrow(anova_results)
  corrected_label <- paste0("Bonferroni p = ", signif(corrected_raw_cutoff, 2))
} else if (p_adjust_method == "fdr") {
  sig_raw_p <- plot_df$p_value[plot_df$p_adj < 0.05]
  if (length(sig_raw_p) > 0) {
    corrected_raw_cutoff <- max(sig_raw_p, na.rm = TRUE)
    corrected_label <- paste0("FDR p = ", signif(corrected_raw_cutoff, 2))
  } else {
    corrected_raw_cutoff <- NA_real_
    corrected_label <- "No FDR-significant hits"
  }
}

# --------------------------------------------------
# Dummy legend entry for model
# --------------------------------------------------
model_legend_df <- tibble(
  x = 0, xend = 0,
  y = 0, yend = 0,
  Model = "Model: Lipoprotein ~ lifestyle + Age + Sex"
)

# --------------------------------------------------
# Tidy volcano
# --------------------------------------------------
tidy_volcano_shapes <- ggplot(plot_df,
  aes(x = coef, y = NegLogP, color = Beta_direction, shape = Lipoprotein)) +
  geom_point(size = 3.6, alpha = 0.9, stroke = 0.7) +
  
  ggrepel::geom_text_repel(data = label_df,
    aes(label = SubClass), color = "black", size = 4,
    max.overlaps = 12, box.padding = 0.3, point.padding = 0.2,
    min.segment.length = 0) +
  
  # middle vertical line at beta = 0
  geom_vline(xintercept = 0, linetype = "solid",
    color = "black", linewidth = 0.5) +
  # raw p = 0.05 line
  geom_hline(yintercept = -log10(raw_cutoff),
    linetype = "dashed", color = "blue", linewidth = 0.7) +
  
  # corrected line if available
  {
    if (!is.na(corrected_raw_cutoff)) {
      geom_hline(yintercept = -log10(corrected_raw_cutoff),
        linetype = "dotted", color = "blue", linewidth = 0.7)
    }
  } +
  # invisible layer just to show model in legend
  geom_segment(data = model_legend_df,
    aes(x = x, xend = xend, y = y, yend = yend, linetype = Model),
    inherit.aes = FALSE, alpha = 0) +
  
  annotate("text", x = 0, y = -log10(raw_cutoff) + 0.18,
    label = "Raw p = 0.05", color = "blue", size = 3) +
  
  {
    if (!is.na(corrected_raw_cutoff)) {
      annotate("text", x = 0, y = -log10(corrected_raw_cutoff) + 0.18,
        label = corrected_label, color = "blue", size = 3)
    }
  } +
  
  scale_color_manual(values = LIFESTYLE_DIRECTION_COLORS,
    breaks = c("Urban", "Rural", "Not Significant"),
    name = "Higher in:") +
  
  scale_shape_manual( values = c( "VLDL" = 10, "LDL"  = 17, "HDL"  = 19 ),
    name = "Lipoprotein"  ) +
  
  scale_linetype_manual(values = c("Model: Lipoprotein ~ lifestyle + Age + Sex" = "blank"),
    name = NULL  ) +
  
  labs(title = "NMR Derived Lipoprotein Values",
    subtitle = paste("N =", nrow(plot_df), "Molecules"),
    x = "Beta coefficient",
    y = expression(-log[10](raw~p-value))) +
  guides( color = guide_legend( order = 1, nrow = 1,
      override.aes = list(shape = 16, size = 4)),
    shape = guide_legend(order = 2, nrow = 1),
    linetype = guide_legend( order = 3,
      override.aes = list(linewidth = 13))) +
  
  theme_minimal(base_size = 13) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 15),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(face = "bold")
  )
tidy_volcano_shapes
ggsave( "Tidy_volcano_shapes_subclass_labels.png",
  plot = tidy_volcano_shapes, width = 6, height = 10,
  dpi = 500)

###########################################################################
###########################################################################
###########################################################################
###########################################################################
###########################################################################
# Checking for interaction effects
table(Data_for_NMR_ANALYSIS$lifestyle_group_MW)
# --- Evaluate models and store results ---
# Evaluate models and store results, skipping problematic ones
lrt_summary <- map_dfr(metabolite_cols, function(metab) {
  tryCatch({df <- Data_for_NMR_ANALYSIS %>%
      dplyr::select(Metabolite = !!sym(metab), lifestyle_group_MW, Sex, Age) %>%
      drop_na()
    # Check factor levels
    if (n_distinct(df$lifestyle_group_MW) < 2 || n_distinct(df$Sex) < 2) {
      stop("Not enough levels in factors for contrasts")
    }
    reduced_model <- lm(Metabolite ~ lifestyle_group_MW + Sex + ns(Age, df = 3),
      data = df)
    
    full_model <- lm(Metabolite ~ lifestyle_group_MW * Sex + ns(Age, df = 3),
      data = df)
    
    model_test <- anova(reduced_model, full_model)
    p_val <- model_test$`Pr(>F)`[2]
    
    tibble( Metabolite = metab, LRT_p = round(p_val, 6),
      Better_Model = ifelse( p_val < 0.05,
        "Full (with interaction)",
        "Reduced (no interaction)"))
  }, error = function(e) {
    message(glue::glue("Skipping {metab} due to error: {e$message}"))
    NULL
  })
})

# Count how many times each model was better ---
full_better <- sum(lrt_summary$Better_Model == "Full (with interaction)")
reduced_better <- sum(lrt_summary$Better_Model == "Reduced (no interaction)")
total <- full_better + reduced_better
cat("\nSummary:\n")
cat(paste("🧪 Full model better in", full_better, "metabolites (",
          round(100 * full_better / total, 1), "% )\n"))
cat(paste("⚪ Reduced model better in", reduced_better, "metabolites (",
          round(100 * reduced_better / total, 1), "% )\n"))

# --- Plot interaction effects for those where full model was better ---
int_metabs <- lrt_summary %>%
  filter(Better_Model == "Full (with interaction)") %>% pull(Metabolite)
em_all <- map_dfr(int_metabs, function(metab) {
  df <- Data_for_NMR_ANALYSIS %>%
    dplyr::select(Metabolite = !!sym(metab), lifestyle_group_MW, Sex, Age) %>% drop_na()
  fit <- lm(Metabolite ~ lifestyle_group_MW * Sex + Age, data = df)
  em <- emmeans(fit, ~ lifestyle_group_MW * Sex) %>% as.data.frame()
  em %>% mutate(Metabolite = metab)})
# Generate list of ggplots for significant interactions
interaction_plots <- map(int_metabs, function(metab) {
  df <- Data_for_NMR_ANALYSIS %>%
    dplyr::select(Metabolite = !!sym(metab), lifestyle_group_MW, Sex, Age) %>%
    drop_na()
  
  fit <- lm(Metabolite ~ lifestyle_group_MW * Sex + Age, data = df)
  em  <- emmeans(fit, ~ lifestyle_group_MW * Sex) %>% as.data.frame()
  
  ggplot(em, aes(x = lifestyle_group_MW, y = emmean, colour = Sex, group = Sex)) +
    geom_point(position = position_dodge(0.2), size = 2) +
    geom_errorbar(
      aes(ymin = lower.CL, ymax = upper.CL),
      width = 0.1,
      position = position_dodge(0.2) ) +
    geom_line(position = position_dodge(0.2)) +
    scale_colour_manual(values = c(Female = "hotpink", Male = "blue")) +
    labs(  title = metab,
      x = NULL, y = NULL, colour = "Sex") +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 9, face = "bold"),
      legend.position = "none",
      aspect.ratio = 1,
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.text.x = element_text(size = 8),
      axis.text.y = element_text(size = 8),
      plot.margin = margin(4, 4, 4, 4)
    )
})

# Display/save plots in 4x4 grid pages with shared axes
for (i in seq(1, length(interaction_plots), by = 16)) {
  
  page <- interaction_plots[i:min(i + 15, length(interaction_plots))]
  
  p_grid <- ggarrange(
    plotlist = page,
    ncol = 4, nrow = 4,
    align = "hv")
  
  p_page <- annotate_figure(p_grid,
    left   = text_grob("Estimated Mean (±95% CI)", rot = 90, size = 14),
    bottom = text_grob("Lifestyle Group", size = 14))
  
  print(p_page)
  
  ggsave(
    filename = paste0("Interaction_Lifestyle_Sex_Page_", i, ".png"),
    plot = p_page, width = 12,
    height = 12,
    dpi = 300, bg = "white")
}
#####################################################################################################
# Checking for Lifestyle × Age interaction
#####################################################################################################
table(Data_for_NMR_ANALYSIS$lifestyle_group_MW)
# --- Evaluate models and store results (Lifestyle × Age) ---
lrt_summary_age <- map_dfr(metabolite_cols, function(metab) {
  tryCatch({
    df <- Data_for_NMR_ANALYSIS %>%
      dplyr::select(Metabolite = !!sym(metab), lifestyle_group_MW, Sex, Age) %>%
      drop_na()
    # Check factor levels / variation
    if (n_distinct(df$lifestyle_group_MW) < 2 || var(df$Age, na.rm = TRUE) == 0) {
      stop("Not enough information in lifestyle or age for contrasts")
    }
    # Reduced: no interaction
    reduced_model <- lm(Metabolite ~ lifestyle_group_MW + Sex + ns(Age, df =3), data = df)
    # Full: with Lifestyle × Age interaction
    full_model    <- lm(Metabolite ~ lifestyle_group_MW * ns(Age, df =3) + Sex, data = df)
    
    lrt   <- anova(reduced_model, full_model)
    p_val <- lrt$`Pr(>F)`[2]
    
    tibble(
      Metabolite   = metab,
      LRT_p_age    = round(p_val, 6),
      Better_Model = ifelse(p_val < 0.05,
                            "Full (with L×Age interaction)",
                            "Reduced (no L×Age interaction)")
    )
  }, error = function(e) {
    message(glue::glue("Skipping {metab} (Age×Lifestyle) due to error: {e$message}"))
    NULL
  })
})

# --- Count how many times each model was better (Age × Lifestyle) ---
full_better_age    <- sum(lrt_summary_age$Better_Model == "Full (with L×Age interaction)")
reduced_better_age <- sum(lrt_summary_age$Better_Model == "Reduced (no L×Age interaction)")
total_age          <- full_better_age + reduced_better_age

cat("\nLifestyle × Age interaction summary:\n")
cat(paste("🧪 Full model (with L×Age) better in", full_better_age, "metabolites (",
          round(100 * full_better_age / total_age, 1), "% )\n"))
cat(paste("⚪ Reduced model (no L×Age) better in", reduced_better_age, "metabolites (",
          round(100 * reduced_better_age / total_age, 1), "% )\n"))

# --- Metabolites with evidence for Lifestyle × Age interaction ---
int_metabs_age <- lrt_summary_age %>%
  filter(Better_Model == "Full (with L×Age interaction)") %>%
  pull(Metabolite)


# --- Generate plots for significant Lifestyle × Age interactions ---
interaction_plots_age <- map(int_metabs_age, function(metab) {
  df <- Data_for_NMR_ANALYSIS %>%
    dplyr::select(Metabolite = !!sym(metab), lifestyle_group_MW, Sex, Age) %>%
    drop_na()
  
  # Fit model with Lifestyle × Age interaction
  fit <- lm(Metabolite ~ lifestyle_group_MW * Age + Sex, data = df)
  
  # Age range (5th–95th percentile) for smooth curves
  age_seq <- seq(
    quantile(df$Age, 0.05, na.rm = TRUE),
    quantile(df$Age, 0.95, na.rm = TRUE),
    length.out = 100)
  
  # Fix Sex at reference (e.g., Female) to visualize Lifestyle × Age
  ref_sex <- levels(df$Sex)[1]
  
  newd <- expand.grid(Age = age_seq,
    lifestyle_group_MW = levels(df$lifestyle_group_MW),
    Sex = factor(ref_sex, levels = levels(df$Sex)))
  
  pred <- as.data.frame(predict(fit, newdata = newd, interval = "confidence"))
  newd <- cbind(newd, pred)
  
  ggplot( newd,
    aes( x = Age, y = fit,
      color = lifestyle_group_MW,
      fill = lifestyle_group_MW,
      group = lifestyle_group_MW)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = LIFESTYLE_COLORS) +
    scale_fill_manual(values = LIFESTYLE_COLORS) +
    labs(title = metab, x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 9, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 7),
      legend.position = "none",
      aspect.ratio = 1,
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      axis.text.x = element_text(size = 8),
      axis.text.y = element_text(size = 8),
      plot.margin = margin(4, 4, 4, 4)
    )
})

# Display/save Lifestyle × Age interaction plots in 4×4 grid pages
for (i in seq(1, length(interaction_plots_age), by = 16)) {
  
  page <- interaction_plots_age[i:min(i + 15, length(interaction_plots_age))]
  
  p_grid <- ggarrange(plotlist = page,
    ncol = 4,nrow = 4, align = "hv")
  
  p_page <- annotate_figure(p_grid,
    left = text_grob("Estimated mean (±95% CI)", rot = 90, size = 14),
    bottom = text_grob("Age", size = 14))
  
  print(p_page)
  
  ggsave(
    filename = paste0("Interaction_Lifestyle_Age_Page_", i, ".png"),
    plot = p_page,width = 12, height = 12, dpi = 300, bg = "white"  )
}
# -------------------------------------------------------------------
# -------------------------------------------------------------------
write.csv(plot_df, "Volcano_Plot_Data_FULL.csv", row.names = FALSE)
# -------------------------------------------------------------------
# -------------------------------------------------------------------
# Correlate FIELD HDL with NMR HDL molecules
# Correlate FIELD HDL with NMR HDL molecules
# Correlate FIELD HDL with NMR HDL molecules
# Correlate FIELD HDL with NMR HDL molecules
# ----------------------------
# Define which columns to use
# ----------------------------
field_col <- "HDL.cholesterol.mg.dL"   # <-- field HDL column name in the dataset

molecule_columns <- c(
  "S_HDL_C","S_HDL_L","S_HDL_P",
  #"HDL_P","HDL_L","HDL_C",
  "M_HDL_C","M_HDL_L","M_HDL_P",
  #"XL_HDL_C","XL_HDL_L","XL_HDL_P",
  "L_HDL_C","L_HDL_L","L_HDL_P")

# Build the correlation dataframe
needed_cols <- c(field_col, molecule_columns)
missing <- setdiff(needed_cols, colnames(Data_for_NMR_ANALYSIS))
if (length(missing) > 0) stop("Missing columns in Data_for_NMR_ANALYSIS: ", 
                        paste(missing, collapse = ", "))

corr_df <- Data_for_NMR_ANALYSIS %>% dplyr::select(all_of(needed_cols)) %>%
  mutate(across(everything(), as.numeric)) %>%
  filter(!is.na(.data[[field_col]])) %>% drop_na()

# Plot: Field HDL vs each NMR HDL molecule
# # ggsci
# HDL_subclass_colors <- ggsci::pal_npg("nrc")(4)
# HDL_subclass_colors <- setNames(HDL_subclass_colors, c("Small","Medium","Large","Extra Large"))

plots <- list()
for (molecule in molecule_columns) {
  subclass <- case_when(
    str_starts(molecule, "S_")  ~ "Small",
    str_starts(molecule, "M_")  ~ "Medium",
    str_starts(molecule, "L_")  ~ "Large",
    str_starts(molecule, "XL_") ~ "Extra Large",
    TRUE ~ "Other")
  pearson_corr <- cor(
    Data_for_NMR_ANALYSIS[[field_col]],
    Data_for_NMR_ANALYSIS[[molecule]],
    method = "pearson", use = "complete.obs" )
  
  plot_df <- Data_for_NMR_ANALYSIS %>%
    mutate(subclass_plot = subclass)
  
  p <- ggplot(plot_df, aes(x = .data[[molecule]], y = .data[[field_col]], color = subclass_plot)) +
    geom_point(alpha = 1.2, size = 2.5) +
    geom_smooth(method = "lm", se = FALSE, color = "black") +
    scale_color_manual(values = HDL_subclass_colors, drop = FALSE) +
    labs(title = molecule,
      subtitle = paste0("r = ", round(pearson_corr, 2)),
      x = NULL, y = NULL) +
    theme_classic(base_size = 9) +
    theme( plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 15, face = "bold"),
      legend.position = "none")
  plots[[molecule]] <- p
}

print(ggarrange(plotlist = plots, ncol = 3, nrow = 3))

# Save to file
# ---- Combine with shared axes ----
p_grid <- ggarrange( plotlist = plots,
  ncol = 3, nrow = 3, align = "hv")

p_final <- annotate_figure(p_grid,
  left   = text_grob("Field HDL (scaled)", rot = 90, size = 14),
  bottom = text_grob("NMR HDL (scaled)", size = 14))

print(p_final)

# Save
ggsave("HDL_Field_vs_NMR_Correlation_Plots.png",
  plot = p_final, width = 8,
  height = 8, dpi = 300, bg = "white")
# Abundance of the subclasses 
# Abundance of the subclasses 
# Abundance of the subclasses 
hdl_columns <- grep("_HDL_", colnames(RAW_Data_for_NMR_ANALYSIS), value = TRUE)
# drop the accidental "non_HDL_C"
hdl_columns <- setdiff(hdl_columns, "non_HDL_C")

additional_cols <- c("lifestyle_group_MW", "Total_C", "Unique.ID", "Age", "Sex")

HDL_subset_data <- RAW_Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c(hdl_columns, additional_cols)))

hdl_long <- HDL_subset_data %>%
  dplyr::select(lifestyle_group_MW, matches("^(XL|L|M|S)_HDL_")) %>%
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

hdl_summary <- hdl_long %>%
  group_by(lifestyle_group_MW, Particle, SubClass) %>%
  summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
  group_by(lifestyle_group_MW, Particle) %>%
  mutate(Total_Mean = sum(Mean_Value),
    Percentage = (Mean_Value / Total_Mean) * 100,
    Label = paste0(round(Percentage, 1), "%")
  ) %>% ungroup()

hdl_whole_summary <- hdl_long %>%
  group_by(Particle, SubClass) %>%
  summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
  group_by(Particle) %>%
  mutate(Total_Mean = sum(Mean_Value),
    Percentage = (Mean_Value / Total_Mean) * 100,
    Label = paste0(round(Percentage, 1), "%"),
    lifestyle_group_MW = "WholePopulation"
  ) %>% ungroup()

hdl_combined_summary <- bind_rows(hdl_summary, hdl_whole_summary) %>%
  mutate(lifestyle_group_MW = as.character(lifestyle_group_MW)) %>%
  filter(!is.na(lifestyle_group_MW))

for (lifestyle in unique(hdl_combined_summary$lifestyle_group_MW)) {
  lifestyle_data <- hdl_combined_summary %>%
    filter(lifestyle_group_MW == lifestyle) %>%
    group_by(Particle) %>%
    arrange(desc(SubClass)) %>%
    mutate( ymax = cumsum(Percentage),
      ymin = lag(ymax, default = 0),
      mid  = (ymin + ymax) / 2) %>% ungroup()
  
  p <- ggplot(lifestyle_data, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = SubClass)) +
    geom_rect(color = "white") +
    scale_fill_manual(values = HDL_subclass_colors) +
    coord_polar(theta = "y") +
    geom_text(aes(x = 4.5, y = mid, label = Label), size = 3.5) +
    xlim(c(0, 5)) +
    facet_wrap(~Particle) +
    labs(title = paste("HDL Subclass Composition:", lifestyle), fill = "SubClass") +
    theme_void()
  
  ggsave(paste0("HDL_PieChart_", gsub(" ", "_", lifestyle), ".png"),
         p, width = 10, height = 6, dpi = 300)
  print(p)
}

# ------------------------ LDL subclass abundance ------------------------
#exclude VLDL, keep clinical
ldl_columns <- grep("^((?!VLDL).)*LDL_", colnames(RAW_Data_for_NMR_ANALYSIS),
                    value = TRUE, perl = TRUE)

additional_cols <- c("lifestyle_group_MW", "Total_C", "Unique.ID", "Age", "Sex")

LDL_subset_data <- RAW_Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c(ldl_columns, additional_cols)))

# ---- Reshape to long + annotate ----
ldl_long <- LDL_subset_data %>%
  dplyr::select(lifestyle_group_MW, matches("^(L|M|S)_LDL_")) %>%
  pivot_longer(cols = -lifestyle_group_MW,
               names_to = "LDL_Type",
               values_to = "Value") %>%
  mutate(
    SubClass = case_when(
      str_starts(LDL_Type, "L_LDL") ~ "Large_LDL",
      str_starts(LDL_Type, "M_LDL") ~ "Medium_LDL",
      str_starts(LDL_Type, "S_LDL") ~ "Small_LDL",
      TRUE ~ NA_character_
    ),
    Particle = case_when(
      str_detect(LDL_Type, "_FC$") ~ "Free Cholesterol",
      str_detect(LDL_Type, "_PL$") ~ "Phospholipids",
      str_detect(LDL_Type, "_CE$") ~ "Cholesterol Ester",
      str_detect(LDL_Type, "_TG$") ~ "Triglycerides",
      str_detect(LDL_Type, "_C$")  ~ "Cholesterol",
      str_detect(LDL_Type, "_P$")  ~ "No. of Particles",
      str_detect(LDL_Type, "_L$")  ~ "Total Lipids",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(SubClass), !is.na(Particle))

# ---- Summaries ----
ldl_summary <- ldl_long %>%
  group_by(lifestyle_group_MW, Particle, SubClass) %>%
  summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
  group_by(lifestyle_group_MW, Particle) %>%
  mutate(
    Total_Mean = sum(Mean_Value),
    Percentage = 100 * Mean_Value / Total_Mean,
    Label = paste0(round(Percentage, 1), "%")
  ) %>% ungroup()

ldl_whole_summary <- ldl_long %>%
  group_by(Particle, SubClass) %>%
  summarise(Mean_Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
  group_by(Particle) %>%
  mutate(
    Total_Mean = sum(Mean_Value),
    Percentage = 100 * Mean_Value / Total_Mean,
    Label = paste0(round(Percentage, 1), "%"),
    lifestyle_group_MW = "WholePopulation"
  ) %>% ungroup()

ldl_combined_summary <- bind_rows(ldl_summary, ldl_whole_summary) %>%
  mutate(lifestyle_group_MW = as.character(lifestyle_group_MW)) %>%
  filter(!is.na(lifestyle_group_MW))

# # ---- LDL color palette ----
# ldl_colors <- c("Small_LDL"  = "#1B9E77",
#   "Medium_LDL" = "#D95F02", 
#   "Large_LDL"  = "yellow",
#   "LDL"        = "black")

# ---- Plot loop ----
for (lifestyle in unique(ldl_combined_summary$lifestyle_group_MW)) {
  
  lifestyle_data <- ldl_combined_summary %>%
    filter(lifestyle_group_MW == lifestyle) %>%
    group_by(Particle) %>%
    arrange(desc(SubClass)) %>%
    mutate(
      ymax = cumsum(Percentage),
      ymin = lag(ymax, default = 0),
      mid  = (ymin + ymax) / 2
    ) %>% ungroup()
  
  p <- ggplot(lifestyle_data,
              aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = SubClass)) +
    geom_rect(color = "white") +
    coord_polar(theta = "y") +
    geom_text(aes(x = 4.5, y = mid, label = Label), size = 3.5) +
    scale_fill_manual(values = ldl_colors) +
    xlim(c(0, 5)) +
    facet_wrap(~Particle) +
    labs(title = paste("LDL Subclass Composition:", lifestyle),
         fill = "SubClass") +
    theme_void()
  
  ggsave(
    paste0("LDL_PieChart_", gsub(" ", "_", lifestyle), ".png"),
    p, width = 10, height = 6, dpi = 300
  )
  print(p)
}


## --------------------------------- VLDL Subclass Pie Charts --------------------------
# Select VLDL Columns (only) ----
vldl_columns <- grep("^((XXL|XL|L|M|S|XS)_)?VLDL_", colnames(RAW_Data_for_NMR_ANALYSIS), value = TRUE, perl = TRUE)
additional_cols <- c("lifestyle_group_MW", "Total_C", "Unique.ID", "Age", "Sex")
# ---- Subset ----
VLDL_subset_data <- RAW_Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c(vldl_columns, additional_cols)))
# ---- Figure out which subclass prefixes actually exist (XL/L/M/S) ----
present_prefixes <- c("XXL","XL", "L", "M", "S", "XS")[c("XXL","XL", "L", "M", "S", "XS") %in% sub("^([A-Z]+)_.*$", "\\1", vldl_columns)]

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
        str_starts(VLDL_Type, "XXL_") ~ "Extra Extra Large",
        str_starts(VLDL_Type, "XL_") ~ "Extra Large",
        str_starts(VLDL_Type, "L_")  ~ "Large",
        str_starts(VLDL_Type, "M_")  ~ "Medium",
        str_starts(VLDL_Type, "S_")  ~ "Small",
        str_starts(VLDL_Type, "XS_") ~ "Extra Small",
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
    ) %>% ungroup()
  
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
    ) %>% ungroup()
  
  # ---- Combine ----
  vldl_combined_summary <- bind_rows(vldl_summary, vldl_whole_summary) %>%
    mutate(lifestyle_group_MW = as.character(lifestyle_group_MW)) %>%
    filter(!is.na(lifestyle_group_MW))
  
  # # ---- Colors
  # vldl_colors <- c(
  #   "Extra Small" = "red",
  #   "Small"       = "#E69F00",
  #   "Medium"      = "#56B4E9",
  #   "Large"       = "#009E73",
  #   "Extra Large" = "#CC79A7",
  #   "Extra Extra Large" = "cyan")
  
  # keep only colors for subclasses that exist in your data
 # vldl_colors <- vldl_colors[names(vldl_colors) %in% unique(vldl_combined_summary$SubClass)]
  
  #Loop through each lifestyle group and save a pie chart per group ----
  unique_lifestyles <- unique(vldl_combined_summary$lifestyle_group_MW)
  
  for (lifestyle in unique_lifestyles) {
    lifestyle_data <- vldl_combined_summary %>%
      filter(lifestyle_group_MW == lifestyle)
    
    if (nrow(lifestyle_data) == 0) next
    lifestyle_data <- lifestyle_data %>%
      group_by(Particle) %>%
      arrange(desc(SubClass)) %>%
      mutate(ymax = cumsum(Percentage),
        ymin = lag(ymax, default = 0),
        mid  = (ymin + ymax) / 2) %>% ungroup()
    
    lifestyle_plot <- ggplot(lifestyle_data,
                             aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = SubClass)) +
      geom_rect(color = "white") +
      coord_polar(theta = "y") +
      geom_text(aes(x = 4.5, y = mid, label = Label), size = 3.5) +
      scale_fill_manual(values = vldl_fill_colors) +
      xlim(c(0, 5)) + facet_wrap(~Particle) +
      labs(
        title = paste("VLDL Subclass Composition by Lifestyle:", lifestyle),
        fill = "SubClass") + theme_void() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 14),
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        strip.text = element_text(size = 12))
    print(lifestyle_plot)
    ggsave(
      filename = paste0("VLDL_PieChart_", gsub(" ", "_", lifestyle), ".png"),
      plot = lifestyle_plot, width = 10,
      height = 6, dpi = 300)}
  }

# =========================
# Correlate FIELD LDL with NMR LDL molecules
# =========================
# ---- field LDL column ----
field_col <- "LDL.cholesterol.mg.dL"

# NMR LDL molecules (subclass sizes + total LDL)
molecule_columns <- c("S_LDL_C","S_LDL_L","S_LDL_P",
  "M_LDL_C","M_LDL_L","M_LDL_P",
  #"LDL_P","LDL_L","LDL_C",
  "L_LDL_C","L_LDL_L","L_LDL_P")

# Build correlation data frame
needed_cols <- c(field_col, molecule_columns)
missing <- setdiff(needed_cols, colnames(Data_for_NMR_ANALYSIS))
if (length(missing) > 0) stop("Missing columns in Data_for_NMR_ANALYSIS: ", paste(missing, collapse = ", "))

corr_df <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(needed_cols)) %>%
  mutate(across(everything(), as.numeric)) %>%
  filter(!is.na(.data[[field_col]])) %>%
  tidyr::drop_na()

# LDL COLOR palette

# ldl_colors <- c(
#   "Small_LDL"  = "#1B9E77",
#   "Medium_LDL" = "#D95F02", 
#   "Large_LDL"  = "yellow",
#   "LDL"        = "black"
# )
# ---- Plot loop ----
plots <- list()

for (molecule in molecule_columns) {
  subclass <- dplyr::case_when(
    stringr::str_starts(molecule, "S_")   ~ "Small_LDL",
    stringr::str_starts(molecule, "M_")   ~ "Medium_LDL",
    stringr::str_starts(molecule, "L_")   ~ "Large_LDL",
    stringr::str_starts(molecule, "LDL_") ~ "LDL",
    TRUE                                  ~ "Other"
  )
  
  pt_col <- if (subclass %in% names(ldl_colors)) ldl_colors[[subclass]] else "grey60"
  
  pearson_corr <- cor(
    corr_df[[field_col]],
    corr_df[[molecule]],
    method = "pearson",
    use = "complete.obs")
  
  p <- ggplot(corr_df, aes(x = .data[[molecule]], y = .data[[field_col]])) +
    geom_point(alpha = 1.2, color = pt_col, size = 2.5) +
    geom_smooth(method = "lm", se = FALSE, color = "black") +
    labs( title = molecule,
      subtitle = paste0("r = ", round(pearson_corr, 2)),
      x = NULL, y = NULL) +
    theme_classic(base_size = 9) +
    theme( plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 15, face = "bold"))
  
  plots[[molecule]] <- p
}

# ---- Save ----
p_grid <- ggarrange(plotlist = plots,
  ncol = 3, nrow = 3, align = "hv")

p_final <- annotate_figure(p_grid,
  left   = text_grob("LDL (Field, scaled)", rot = 90, size = 14),
  bottom = text_grob("NMR LDL (scaled)", size = 14))

print(p_final)

ggsave("LDL_Field_vs_NMR_Correlation_Plots.png",
  plot = p_final, width = 8,
  height = 8, dpi = 300, bg = "white")

# =========================
# Correlate FIELD Triglycerides with NMR VLDL molecules
# =========================

field_col <- "Triglycerides.mg.dL"

molecule_columns <- c(
  #"XS_VLDL_C","XS_VLDL_L","XS_VLDL_P",
  "S_VLDL_C","S_VLDL_L","S_VLDL_P",
  "M_VLDL_C","M_VLDL_L","M_VLDL_P",
  "L_VLDL_C","L_VLDL_L","L_VLDL_P",
  "XL_VLDL_C","XL_VLDL_L","XL_VLDL_P"
  #"XXL_VLDL_C","XXL_VLDL_L","XXL_VLDL_P"
)

needed_cols <- c(field_col, molecule_columns)
missing <- setdiff(needed_cols, colnames(Data_for_NMR_ANALYSIS))
if (length(missing) > 0) {
  message("Missing VLDL columns for TG correlation: ", paste(missing, collapse = ", "))
}

molecule_columns_use <- setdiff(molecule_columns, missing)

corr_df <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c(field_col, molecule_columns_use))) %>%
  mutate(across(everything(), as.numeric)) %>%
  filter(!is.na(.data[[field_col]])) %>%
  tidyr::drop_na()


plots_tg_vldl <- list()

results_tg_vldl <- purrr::map_dfr(molecule_columns_use, function(molecule) {
  
  subclass <- dplyr::case_when(
    stringr::str_starts(molecule, "XXL_") ~ "XXL_VLDL",
    stringr::str_starts(molecule, "XL_")  ~ "XL_VLDL",
    stringr::str_starts(molecule, "L_")   ~ "L_VLDL",
    stringr::str_starts(molecule, "M_")   ~ "M_VLDL",
    stringr::str_starts(molecule, "S_")   ~ "S_VLDL",
    stringr::str_starts(molecule, "XS_")  ~ "XS_VLDL",
    TRUE ~ "Other"
  )
  
  pt_col <- if (subclass %in% names(vldl_colors)) vldl_colors[[subclass]] else "grey60"
  
  test_df <- corr_df %>%
    dplyr::select(all_of(c(field_col, molecule))) %>%
    tidyr::drop_na()
  
  pearson_test <- cor.test(
    test_df[[field_col]],
    test_df[[molecule]],
    method = "pearson"
  )
  
  p <- ggplot(test_df, aes(x = .data[[molecule]], y = .data[[field_col]])) +
    geom_point(alpha = 1.2, color = pt_col, size = 2.5) +
    geom_smooth(method = "lm", se = FALSE, color = "black") +
    labs(
      title = molecule,
      subtitle = paste0("r = ", round(pearson_test$estimate, 2)),
      x = NULL, y = NULL
    ) +
    theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 15, face = "bold")
    )
  
  plots_tg_vldl[[molecule]] <<- p
  
  tibble(
    Field_Measure = "Triglycerides.mg.dL",
    NMR_Molecule = molecule,
    VLDL_Subclass = subclass,
    N = nrow(test_df),
    Pearson_r = unname(pearson_test$estimate),
    p_value = pearson_test$p.value
  )
})

results_tg_vldl <- results_tg_vldl %>%
  mutate(p_adj = p.adjust(p_value, method = "fdr"))

write.csv(results_tg_vldl,
          "Triglycerides_Field_vs_NMR_VLDL_Correlation_Results.csv",
          row.names = FALSE)

p_grid_tg_vldl <- ggpubr::ggarrange(
  plotlist = plots_tg_vldl,
  ncol = 3,
  nrow = ceiling(length(plots_tg_vldl) / 3),
  align = "hv"
)

p_final_tg_vldl <- ggpubr::annotate_figure(
  p_grid_tg_vldl,
  left   = ggpubr::text_grob("Field Triglycerides (scaled)", rot = 90, size = 14),
  bottom = ggpubr::text_grob("NMR VLDL (scaled)", size = 14)
)

print(p_final_tg_vldl)

ggsave(
  "Triglycerides_Field_vs_NMR_VLDL_Correlation_Plots.png",
  plot = p_final_tg_vldl,
  width = 10,
  height = 10,
  dpi = 300,
  bg = "white"
)


# =========================
# Correlate FIELD LDL with NMR VLDL molecules
# =========================

field_col <- "LDL.cholesterol.mg.dL"

needed_cols <- c(field_col, molecule_columns)
missing <- setdiff(needed_cols, colnames(Data_for_NMR_ANALYSIS))
if (length(missing) > 0) {
  message("Missing VLDL columns for LDL correlation: ", paste(missing, collapse = ", "))
}

molecule_columns_use <- setdiff(molecule_columns, missing)

corr_df <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(c(field_col, molecule_columns_use))) %>%
  mutate(across(everything(), as.numeric)) %>%
  filter(!is.na(.data[[field_col]])) %>%
  tidyr::drop_na()

plots_ldl_vldl <- list()

results_ldl_vldl <- purrr::map_dfr(molecule_columns_use, function(molecule) {
  
  subclass <- dplyr::case_when(
    stringr::str_starts(molecule, "XXL_") ~ "XXL_VLDL",
    stringr::str_starts(molecule, "XL_")  ~ "XL_VLDL",
    stringr::str_starts(molecule, "L_")   ~ "L_VLDL",
    stringr::str_starts(molecule, "M_")   ~ "M_VLDL",
    stringr::str_starts(molecule, "S_")   ~ "S_VLDL",
    stringr::str_starts(molecule, "XS_")  ~ "XS_VLDL",
    TRUE ~ "Other"
  )
  
  pt_col <- if (subclass %in% names(vldl_colors)) vldl_colors[[subclass]] else "grey60"
  
  test_df <- corr_df %>%
    dplyr::select(all_of(c(field_col, molecule))) %>%
    tidyr::drop_na()
  
  pearson_test <- cor.test(
    test_df[[field_col]],
    test_df[[molecule]],
    method = "pearson"
  )
  
  p <- ggplot(test_df, aes(x = .data[[molecule]], y = .data[[field_col]])) +
    geom_point(alpha = 1.2, color = pt_col, size = 2.5) +
    geom_smooth(method = "lm", se = FALSE, color = "black") +
    labs(
      title = molecule,
      subtitle = paste0("Pearson r = ", round(pearson_test$estimate, 2)),
      x = NULL, y = NULL
    ) +
    theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 15, face = "bold")
    )
  
  plots_ldl_vldl[[molecule]] <<- p
  
  tibble(
    Field_Measure = "LDL.cholesterol.mg.dL",
    NMR_Molecule = molecule,
    VLDL_Subclass = subclass,
    N = nrow(test_df),
    Pearson_r = unname(pearson_test$estimate),
    p_value = pearson_test$p.value
  )
})

results_ldl_vldl <- results_ldl_vldl %>%
  mutate(p_adj = p.adjust(p_value, method = "fdr"))

write.csv(results_ldl_vldl,
          "LDL_Field_vs_NMR_VLDL_Correlation_Results.csv",
          row.names = FALSE)

p_grid_ldl_vldl <- ggpubr::ggarrange(
  plotlist = plots_ldl_vldl,
  ncol = 3,
  nrow = ceiling(length(plots_ldl_vldl) / 3),
  align = "hv"
)

p_final_ldl_vldl <- ggpubr::annotate_figure(
  p_grid_ldl_vldl,
  left   = ggpubr::text_grob("Field LDL (scaled)", rot = 90, size = 14),
  bottom = ggpubr::text_grob("NMR VLDL (scaled)", size = 14)
)

print(p_final_ldl_vldl)

ggsave(
  "LDL_Field_vs_NMR_VLDL_Correlation_Plots.png",
  plot = p_final_ldl_vldl,
  width = 10,
  height = 10,
  dpi = 300,
  bg = "white"
)

# =========================
# Save combined VLDL correlation results
# =========================
combined_vldl_corr_results <- bind_rows(
  results_tg_vldl,
  results_ldl_vldl
)

write.csv(
  combined_vldl_corr_results,
  "Combined_Field_vs_NMR_VLDL_Correlation_Results.csv",
  row.names = FALSE
)

## Fatty Acids by Lifestyle
## Fatty Acids by Lifestyle
## Fatty Acids by Lifestyle
## Fatty Acids by Lifestyle + regression annotation
fa_vars <- c("SFA", "MUFA", "PUFA", "DHA", "LA",  "Omega_3","Omega_6", "Unsaturation")
# define colors
Rural_col <- RURAL_COLOR
urban_col <- URBAN_COLOR
# make sure covariates are in the right format
fa_model_df <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(all_of(fa_vars), lifestyle_group_MW, Age, Sex) %>%
  mutate(
    lifestyle_group_MW = factor(lifestyle_group_MW, levels = c("Rural", "Urban")),
    Age = as.numeric(Age), Sex = factor(Sex) )
# -----------------------------
# Long format for plotting
# -----------------------------
fa_plot_long <- fa_model_df %>%
  pivot_longer( cols = all_of(fa_vars),
    names_to = "FattyAcid", values_to = "value") %>%
  mutate(value = suppressWarnings(as.numeric(as.character(value)))) %>%
  filter(!is.na(value), !is.na(lifestyle_group_MW), !is.na(Age), !is.na(Sex))

fa_plot_long$FattyAcid <- factor(fa_plot_long$FattyAcid, levels = fa_vars)

# -----------------------------
# Regression results per fatty acid
# lifestyle effect = Urban vs Rural
# -----------------------------
fa_reg_results <- map_dfr(fa_vars, function(v) {
  
  dfv <- fa_model_df %>%
    dplyr::select(value = all_of(v), lifestyle_group_MW, Age, Sex) %>%
    mutate(value = suppressWarnings(as.numeric(as.character(value)))) %>%
    filter(!is.na(value), !is.na(lifestyle_group_MW), !is.na(Age), !is.na(Sex))
  
  fit <- lm(value ~ lifestyle_group_MW + Age + Sex, data = dfv)
  tid <- broom::tidy(fit)
  
  lifestyle_row <- tid %>%filter(term == "lifestyle_group_MWUrban")
  
  tibble(FattyAcid = v,
    beta = lifestyle_row$estimate,
    p_value = lifestyle_row$p.value )
})

# pretty labels
fa_reg_results <- fa_reg_results %>%
  mutate( label = paste0(
      "β = ", sprintf("%.2f", beta),
      "\np = ", format.pval(p_value, digits = 2, eps = 0.001) ))

# get label positions per facet
fa_label_pos <- fa_plot_long %>% group_by(FattyAcid) %>%
  summarise(
    y_pos = max(value, na.rm = TRUE) + 0.10 * diff(range(value, na.rm = TRUE)),
    .groups = "drop")

fa_ann <- left_join(fa_reg_results, fa_label_pos, by = "FattyAcid")

# -----------------------------
# Plot
# -----------------------------
p_fa <- ggplot(fa_plot_long,
  aes(x = lifestyle_group_MW, y = value, fill = lifestyle_group_MW)) +
  geom_violin(trim = FALSE, alpha = 0.7, color = NA) +
  geom_boxplot( width = 0.15,
    outlier.shape = NA,  alpha = 0.9, color = "black" ) +
  geom_jitter(  width = 0.12, alpha = 0.20, size = 0.7) +
  geom_text(data = fa_ann,
    aes(x = 1.5, y = y_pos, label = label),
    inherit.aes = FALSE, size = 3.2,
    fontface = "bold") +
  facet_wrap(~FattyAcid, scales = "free_y", ncol = 4) +
  scale_fill_manual(
    values = c("Rural" = Rural_col, "Urban" = urban_col) ) +
  labs( title = "Fatty Acids by Lifestyle",
    x = NULL,y = "Scaled concentration",
    fill = "Lifestyle" ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    legend.position = "bottom" )

print(p_fa)

ggsave("FattyAcids_by_Lifestyle_Regression_Annotated.png",
  plot = p_fa, width = 10,
  height = 6,dpi = 300, bg = "white")

#####################################################################################################
## Repeat Amanda's 2020 Analysis
####################################################################################################
## Purpose:
##   1. Compute bootstrap estimates (β ± CI, p<0.05 proportion) for LDL, HDL, Chol and Trig
##   2. Display one combined bar plot showing effects of each predictor on each biomarker
##   3. Generate interaction plots only for significant interaction terms
## Notes:
##  ####################################################################################################
set.seed(42)

## ── Utility functions ───────────────────────────────────────────────────────────

# Effect size (Cohen’s d) for two-group comparisons
cohens_d_2group <- function(y, g) {
  g <- droplevels(g)
  x <- y[g == levels(g)[1]]
  z <- y[g == levels(g)[2]]
  sp <- sqrt(((length(x) - 1) * var(x) + (length(z) - 1) * var(z)) / (length(x) + length(z) - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (mean(z) - mean(x)) / sp
}

# Keep non-outliers using IQR rule
iqr_keep <- function(v) {
  q1 <- quantile(v, 0.25, na.rm = TRUE)
  q3 <- quantile(v, 0.75, na.rm = TRUE)
  i  <- IQR(v, na.rm = TRUE)
  (v >= q1 - 1.5 * i) & (v <= q3 + 1.5 * i)
}

# Overall model-term p-value from the full model using drop1
overall_term_p <- function(fit, term_label) {
  d1 <- drop1(fit, test = "F")
  rn <- rownames(d1)
  
  term_map <- c(
    "Lifestyle" = "Lifestyle",
    "Sex" = "Sex",
    "Age" = "ns(Age, df = 3)",
    "Lifestyle×Age" = "Lifestyle:Age",
    "Lifestyle×Sex" = "Lifestyle:Sex"
  )
  
  target <- unname(term_map[term_label])
  
  if (is.na(target) || !(target %in% rn)) return(NA_real_)
  d1[target, "Pr(>F)"]
}

## ── Bootstrap for any linear model formula ──────────────────────────────────────
bootstrap_formula_one <- function(bm, dat, form, coef_keys,
                                  lifestyle_levels = c("Rural", "Urban"),
                                  sex_levels = c("Female", "Male"),
                                  B = 10000, n_target = 700) {
  
  # Build filtered dataset
  base <- dat %>%
    transmute(
      y = as.numeric(.data[[bm]]),
      Lifestyle = factor(.data[["lifestyle_group_MW"]], levels = lifestyle_levels),
      Sex = factor(.data[["Sex"]], levels = sex_levels),
      Age = as.numeric(.data[["Age"]])
    ) %>%
    filter(is.finite(y), is.finite(Age)) %>%
    filter(iqr_keep(y))
  
  # Skip biomarkers with insufficient data
  if (nrow(base) < 50 || var(base$y) == 0 ||
      nlevels(base$Lifestyle) < 2 || nlevels(base$Sex) < 2) {
    return(tibble(
      Biomarker = bm,
      N_available = nrow(base),
      Model = deparse(form),
      Term = names(coef_keys),
      beta_median = NA_real_,
      beta_L = NA_real_,
      beta_U = NA_real_,
      prop_p_lt_0.05 = NA_real_,
      nominal_p = NA_real_,
      bootstrap_p = NA_real_
    ))
  }
  
  # Full-data model once: nominal p-values from full data
  fit_full <- lm(form, data = base)
  nominal_p_vec <- sapply(names(coef_keys), function(lbl) overall_term_p(fit_full, lbl))
  names(nominal_p_vec) <- names(coef_keys)
  
  # Mirror the original cohort mix
  base$Stratum <- interaction(base$Lifestyle, base$Sex, drop = TRUE)
  tab <- table(base$Stratum)
  str_names <- names(tab)
  
  # Extract Lifestyle
  L <- vapply(strsplit(str_names, "\\."), `[`, "", 1)
  
  # Target Lifestyle counts that mirror the original cohort mix
  L_tot <- tapply(tab, L, sum)
  propL <- L_tot / sum(L_tot)
  target_per_L <- setNames(as.integer(round(propL * n_target)), names(L_tot))
  
  # Fix rounding so targets sum exactly to n_target
  diffN <- n_target - sum(target_per_L)
  if (diffN != 0) {
    j <- names(which.max(L_tot))
    target_per_L[j] <- target_per_L[j] + diffN
  }
  
  # Ensure at least 1 per Lifestyle
  target_per_L <- setNames(pmax(1L, target_per_L), names(target_per_L))
  
  # Allocate to strata: within each Lifestyle, keep Sex proportions
  n_per <- as.integer(round(tab / L_tot[L] * target_per_L[L]))
  
  # Ensure at least 1 from any existing stratum
  n_per <- pmax(1L, n_per)
  
  # Fix rounding so each Lifestyle sums exactly to its target
  for (Lv in intersect(lifestyle_levels, names(target_per_L))) {
    idx <- which(L == Lv)
    if (length(idx) == 0) next
    diff_L <- target_per_L[Lv] - sum(n_per[idx])
    if (diff_L != 0) {
      j <- idx[which.max(tab[idx])]
      n_per[j] <- n_per[j] + diff_L
    }
  }
  names(n_per) <- str_names
  
  print(list(bm = bm, L_tot = L_tot, target_per_L = target_per_L))
  
  # Bootstrap loop
  out <- replicate(B, {
    idx <- unlist(lapply(names(n_per), function(slv) {
      pool <- which(base$Stratum == slv)
      size <- n_per[slv]
      sample(pool, size = size, replace = TRUE)
    }))
    
    s <- base[idx, , drop = FALSE]
    
    if (var(s$y) == 0 ||
        nlevels(droplevels(s$Lifestyle)) < 2 ||
        nlevels(droplevels(s$Sex)) < 2) {
      v <- rep(NA_real_, length(coef_keys) * 2)
      names(v) <- c(names(coef_keys), paste0("p_", names(coef_keys)))
      return(v)
    }
    
    fit <- lm(form, data = s)
    co  <- summary(fit)$coefficients
    
    # Keep beta extraction structure the same
    betas <- sapply(coef_keys, function(nm) {
      if (nm %in% rownames(co)) co[nm, "Estimate"] else NA_real_
    })
    
    # Overall p-values for each plotted term
    pvals <- sapply(names(coef_keys), function(lbl) overall_term_p(fit, lbl))
    
    names(betas) <- names(coef_keys)
    names(pvals) <- paste0("p_", names(coef_keys))
    
    c(betas, pvals)
  })
  
  bx <- out[names(coef_keys), , drop = FALSE]
  px <- out[paste0("p_", names(coef_keys)), , drop = FALSE]
  
  tibble(
    Biomarker = bm,
    N_available = nrow(base),
    Model = deparse(form),
    Term = names(coef_keys),
    beta_median = apply(bx, 1, function(v) median(v, na.rm = TRUE)),
    beta_L = apply(bx, 1, function(v) quantile(v, 0.025, na.rm = TRUE)),
    beta_U = apply(bx, 1, function(v) quantile(v, 0.975, na.rm = TRUE)),
    prop_p_lt_0.05 = sapply(rownames(px), function(rn) mean(px[rn, ] < 0.05, na.rm = TRUE)),
    nominal_p = nominal_p_vec[names(coef_keys)],
    bootstrap_p = sapply(rownames(px), function(rn) mean(px[rn, ] < 0.05, na.rm = TRUE))
  )
}

# Wrapper to run bootstrap for all biomarkers
bootstrap_formula_all <- function(biomarkers, dat, form, coef_keys,
                                  B = 10000, n_target = 700) {
  do.call(rbind, lapply( biomarkers,
    bootstrap_formula_one,
    dat = dat, form = form, coef_keys = coef_keys,
    B = B, n_target = n_target  ))
}

## ── Define models ───────────────────────────────────────────────────────────────
form_base <- y ~ Lifestyle + Sex + Age
coef_base <- c( "Lifestyle" = "LifestyleUrban",
  "Sex" = "SexMale", "Age" = "Age")

form_LxA <- y ~ Lifestyle * Age + Sex
coef_LxA <- c( coef_base,
  "Lifestyle×Age" = "LifestyleUrban:Age")

form_LxS <- y ~ Lifestyle * Sex + Age
coef_LxS <- c(coef_base,
  "Lifestyle×Sex" = "LifestyleUrban:SexMale")

forms <- list(
  Base = list(form = form_base, coef = coef_base),
  LxA  = list(form = form_LxA,  coef = coef_LxA),
  LxS  = list(form = form_LxS,  coef = coef_LxS)
)

## ── Run bootstrap for all models ────────────────────────────────────────────────

TO_BOOT_STRAP <- Data_for_NMR_ANALYSIS %>%
  mutate(
    lifestyle_group_MW = factor(lifestyle_group_MW, levels = c("Rural", "Urban")),
    Sex = factor(Sex, levels = c("Female", "Male")),
    Age = as.numeric(Age) )

biomarkers <- c( "Total.cholesterol.mg.dL.",
  "HDL.cholesterol.mg.dL",
  "LDL.cholesterol.mg.dL",
  "Triglycerides.mg.dL",
  "COLO_APOLIPOPROTEINS_A1_g/L",
  "COLO_APOLIPOPROTEIN_B_g/L"
)

all_models <- bind_rows(lapply(names(forms), function(m) {
  bootstrap_formula_all( biomarkers, TO_BOOT_STRAP,
    forms[[m]]$form, forms[[m]]$coef,
    B = 10000, n_target = 700 ) %>%
    mutate(ModelTag = m)
}))

write.csv( all_models,
  "Bootstrap_AllModels_Lifestyle_Sex_Age_and_Interactions.csv",
  row.names = FALSE)
colnames(all_models)
head(all_models)
## ── Combined bar plot: predictors × biomarkers ──────────────────────────────────
plot_terms_all <- function(tab) {
  tab_plot <- tab %>%
    dplyr::filter( (ModelTag == "Base" & Term %in% c("Lifestyle", "Sex", "Age")) |
        (ModelTag == "LxA"  & Term == "Lifestyle×Age") |
        (ModelTag == "LxS"  & Term == "Lifestyle×Sex") ) %>%
    dplyr::mutate(
      Sig = ifelse(prop_p_lt_0.05 >= 0.95, "*", ""),
      
      Biomarker = dplyr::recode(
        Biomarker,
        "HDL.cholesterol.mg.dL"    = "HDL Cholesterol",
        "LDL.cholesterol.mg.dL"    = "LDL Cholesterol",
        "Total.cholesterol.mg.dL." = "Total Cholesterol",
        "Triglycerides.mg.dL"      = "Triglycerides",
        "APOLIPOPROTEINS_A1_g/L"   = "ApoA1",
        "APOLIPOPROTEIN_B_g/L"     = "ApoB" ),
      
      Biomarker = factor( Biomarker,
        levels = c( "HDL Cholesterol", "LDL Cholesterol",
          "Total Cholesterol", "Triglycerides",
          "ApoA1", "ApoB"  )  ),
      
      Term = factor(Term,
        levels = c("Lifestyle", "Sex", "Age", "Lifestyle×Age", "Lifestyle×Sex") ),
      TermColor = ifelse(Term == "Lifestyle", "black", "grey70")  ) %>%
    dplyr::filter(!is.na(Biomarker), !is.na(Term))
  
  span <- with(tab_plot, max(beta_U, na.rm = TRUE) - min(beta_L, na.rm = TRUE))
  
  # Show p-values only for LIFESTYLE, and only from Base model
  p_lab <- tab_plot %>%
    dplyr::filter(Term == "Lifestyle", ModelTag == "Base") %>%
    dplyr::mutate( p_label = paste0(
        "Nom p = ", formatC(nominal_p, format = "e", digits = 2),
        "\nBoot p = ", formatC(bootstrap_p, format = "f", digits = 3))  )
  
  # Shade the interaction rows
  band_df <- data.frame(ymin = 0.5, ymax = 2.5, xmin = -Inf, xmax = Inf)
  
  ggplot(tab_plot, aes(y = Term)) +
    geom_rect( data = band_df,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = "grey93", alpha = 0.12) +
    
    geom_vline( xintercept = 0, linetype = "dashed",
      linewidth = 0.4, color = "grey55" ) +
    
    ggplot2::geom_errorbarh(
      aes(xmin = beta_L, xmax = beta_U, color = TermColor),
      height = 0,   linewidth = 1 ) +
    
    geom_point( aes(x = beta_median, color = TermColor), size = 2.8) +
    
    geom_text( aes( x = beta_U + 0.03 * span,  label = Sig,
        color = ifelse(Term == "Lifestyle", "black", "grey70") ),
      fontface = "bold",  size = 15, na.rm = TRUE ) +
    
    # lifestyle p-values inside top-right of each facet
    geom_text(data = p_lab,
      aes(x = Inf, y = "Lifestyle",  label = p_label),
      inherit.aes = FALSE, hjust = 1.05, vjust = 1.2,
      size = 5.5, color = "black", lineheight = 1.0) +
    
    facet_wrap(~ Biomarker, ncol = 2, scales = "free_x") +
    
    scale_color_identity() +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.08))) +
    scale_y_discrete(limits = rev(levels(tab_plot$Term))) +
    
    labs(subtitle = "N = 2400; bootstrap resampled to N = 700 (10k iterations)",
      x = "Median β (95% CI)", y = NULL) +
    
    coord_cartesian(clip = "off") +
    
    theme_minimal(base_size = 14) +
    theme(
      strip.text = element_text(face = "bold", size = 18),
      strip.background = element_rect(fill = "white", color = "grey70"),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "grey55", fill = NA, linewidth = 0.6),
      panel.spacing = unit(10, "pt"),
      axis.text.y = element_text(size = 20, color = "black"),
      axis.text.x = element_text(size = 20),
      axis.title.x = element_text(size = 22, face = "bold"),
      plot.title = element_text(face = "bold", size = 22, hjust = 0.5),
      plot.subtitle = element_text(size = 16, color = "grey30"),
      plot.margin = margin(10, 18, 10, 10),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA) )
}

all_models$Biomarker <- sub("^COLO_", "", all_models$Biomarker)

p_all <- plot_terms_all(all_models)
print(p_all)
ggsave(filename = "BOOTSTRAP_HDL_APO1.png",
  plot = p_all, width = 10, height = 8, dpi = 500)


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
      Lifestyle = factor(.data[["lifestyle_group_MW"]], levels = c("Rural","Urban")),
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

################################################################################
## PHYSICAL ACTIVITY
################################################################################
table(Data_for_NMR_ANALYSIS$How.much.of.your.day.is.spent.finding.carrying.or.retrieving.water.)
table(Data_for_NMR_ANALYSIS$How.often.do.you.retrieve.water.)
################################################################################
## Clean the Fetch Water column
################################################################################
Data_for_NMR_ANALYSIS <- Data_for_NMR_ANALYSIS %>%
  mutate(
    # ---- Frequency score ----
    freq_score = case_when(
      How.often.do.you.retrieve.water. %in% c("Everyday", "Everyday|Rarely") ~ 3,
      How.often.do.you.retrieve.water. %in% c(">2 Times Per Week", "1-2 Times Per Week") ~ 2,
      How.often.do.you.retrieve.water. %in% c("Rarely", "Never") ~ 1,
      TRUE ~ NA_real_),
    #### ---- Time score ----
    time_score = case_when(
      How.much.of.your.day.is.spent.finding.carrying.or.retrieving.water. %in% c("Most Of The Day", "Half The Day") ~ 3,
      How.much.of.your.day.is.spent.finding.carrying.or.retrieving.water. %in% c("A Few Hours", "<1 Hour|A Few Hours") ~ 2,
      How.much.of.your.day.is.spent.finding.carrying.or.retrieving.water. == "<1 Hour" ~ 1,
      TRUE ~ NA_real_),
    #### ---- Combined score ----
    water_activity_score = freq_score * time_score,
    #### ---- Final category ----
    water_activity_level = case_when(
      water_activity_score == 0-2 ~ "Light",
      water_activity_score %in% c(3, 4,5,6) ~ "Moderate",
      water_activity_score >= 7 ~ "Extreme" ) )

# Vector of stuff to correlate with
inflammation_and_diet_ish_cols <- names(Data_for_NMR_ANALYSIS)[c(13, 87, 88, 56, 57,60:64)]
inflammation_and_diet_ish_cols <- c(inflammation_and_diet_ish_cols, "water_activity_score")
################################################################################

# =========================================================
# Accelerometer vs water activity
# =========================================================
###Import the Accelerometer Data
Accelerometer_data <- import("/Users/bm0211/Downloads/turkana_mvpa_8Mar2024.txt")
# Process the data
Accelerometer_data <- Accelerometer_data %>%
  separate(unique_id, into = c("Barcode", "ID", "Date"), sep = "_") %>%
  mutate(ID = sprintf("%02d", as.numeric(ID)),
         Unique.ID = paste(Date, Barcode, ID, sep = "_"))
# View the data
Accelerometer_data <- dplyr::select(Accelerometer_data, c(Unique.ID, AD_MVPA_E5S_B1M80._T100_ENMO_0.24hr))
head(Accelerometer_data)
names(Accelerometer_data)[2] <- "MVPA"
dim(Accelerometer_data)

plot_df <- Data_for_NMR_ANALYSIS %>%
  filter(!is.na(water_activity_score), !is.na(lifestyle_group_MW))

ggplot(plot_df, aes(x = lifestyle_group_MW, y = water_activity_score, fill = lifestyle_group_MW)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.15, outlier.shape = NA, color = "black") +
  stat_summary(fun = mean, geom = "point", size = 3, color = "black") +
  scale_fill_manual(values = LIFESTYLE_COLORS) +
  labs(x = NULL,
    y = "Water Activity Score (0–4)",
    title = "Water Collection Activity Across Lifestyles") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none")

wilcox.test(water_activity_score ~ lifestyle_group_MW, data = plot_df)

ggplot(plot_df, aes(x = lifestyle_group_MW, y = water_activity_score, fill = lifestyle_group_MW)) +
  geom_violin(trim = FALSE, alpha = 0.6) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  stat_compare_means(method = "wilcox.test", label = "p.format") +
  scale_fill_manual(values = LIFESTYLE_COLORS) +
  theme_minimal()
ggplot(plot_df, aes(x = water_activity_score, fill = lifestyle_group_MW)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = LIFESTYLE_COLORS) +
  labs(x = "Water Activity Score",
    y = "Proportion",
    title = "Distribution Shift in Water Activity by Lifestyle") +
  theme_minimal()

merged_mvpa <- Data_for_NMR_ANALYSIS %>%
  dplyr::select(Unique.ID, water_activity_score, lifestyle_group_MW) %>%
  inner_join(Accelerometer_data, by = "Unique.ID") %>%
  filter(!is.na(water_activity_score), !is.na(MVPA))

nrow(merged_mvpa)
summary(merged_mvpa$MVPA)

cor.test(merged_mvpa$water_activity_score,
         merged_mvpa$MVPA,
         method = "spearman")

ggplot(merged_mvpa, aes(x = water_activity_score, y = MVPA, color = lifestyle_group_MW)) +
  geom_jitter(width = 0.2, height = 0, alpha = 0.6, size = 1.8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1) +
  scale_color_manual(values = LIFESTYLE_COLORS) +
  labs( x = "Water Activity Score (0–4)",
    y = "MVPA (Accelerometer)",
    title = "Validation of Water Activity Score Against MVPA",
    color = "Lifestyle" ) +
  theme_minimal(base_size = 14)


# =========================================================
# LOOKING AT THE STRUCTURE AND COMPOSITION OF EACH SUBCLASS
# =========================================================
# Also looking at the distribution of the different contents inside of each subclass
# =========================================================
# Create New Data_frame
# =========================================================
dframing_again <- RAW_Data_for_NMR_ANALYSIS
# =========================================================
# DEFINE SUBCLASS ORDER + COLORS
# =========================================================
subclass_order <- c("XXL_VLDL", "XL_VLDL", "L_VLDL", "M_VLDL", "S_VLDL", "XS_VLDL",
  "IDL","L_LDL", "M_LDL", "S_LDL",
  "XL_HDL", "L_HDL", "M_HDL", "S_HDL")

# 
# # ---- color logic----
# subclass_colors <- c(
#   "XXL_VLDL" = "cyan", "XL_VLDL"  = "#CC79A7",   
#   "L_VLDL"   = "#009E73", "M_VLDL"   = "#56B4E9",   
#   "S_VLDL"   = "#E69F00", "XS_VLDL"  = "red",   
#   
#   "IDL"      = "black", "L_LDL"    = "yellow",
#   "M_LDL"    = "#D95F02", "S_LDL"    = "#1B9E77",        
#   
#   "XL_HDL"   = "springgreen", "L_HDL"    = "#A7BA42",        
#   "M_HDL"    = "plum1", "S_HDL"    = "#8B5FBF"    )
# =========================================================
# LIPID COLUMNS
# =========================================================
lipid_cols <- names(dframing_again)[str_detect(names(dframing_again),
  "^(XXL_VLDL|XL_VLDL|L_VLDL|M_VLDL|S_VLDL|XS_VLDL|IDL|L_LDL|M_LDL|S_LDL|XL_HDL|L_HDL|M_HDL|S_HDL)_(CE|FC|PL|TG)$")]
# ====================================================
# 3. LONG FORMAT
# ====================================================
lipid_long <- dframing_again %>%
  mutate(.sample_id = row_number()) %>%
  dplyr::select(.sample_id, all_of(lipid_cols)) %>%
  pivot_longer(cols = -.sample_id,
    names_to = "feature", values_to = "value") %>%
  mutate(
    subclass = str_remove(feature, "_(CE|FC|PL|TG)$"),
    lipid = str_extract(feature, "(CE|FC|PL|TG)$"),
    family = case_when(
      str_detect(subclass, "VLDL") ~ "VLDL",
      subclass == "IDL" ~ "IDL/LDL",
      str_detect(subclass, "LDL") ~ "IDL/LDL",
      str_detect(subclass, "HDL") ~ "HDL",
      TRUE ~ NA_character_ ),
    subclass = factor(subclass, levels = subclass_order),
    family = factor(family, levels = c("VLDL", "IDL/LDL", "HDL")),
    lipid = factor(lipid, levels = c("TG", "CE", "FC", "PL"))) %>%
  filter(!is.na(family), !is.na(lipid), !is.na(subclass))
# =========================================================
# LIPID COMPOSITION
# =========================================================
comp_long <- lipid_long %>%
  group_by(.sample_id, subclass) %>%
  mutate(total_subclass_lipid = sum(value, na.rm = TRUE),
    pct = 100 * value / total_subclass_lipid) %>% ungroup()

# =========================================================
# STATS FOR LIPID COMPOSITION FIGURE
# Paste this AFTER comp_long is created
# =========================================================

# make sure factors are in the intended order
comp_long <- comp_long %>%
  mutate( subclass = factor(subclass, levels = subclass_order),
    family   = factor(family, levels = c("VLDL", "IDL/LDL", "HDL")),
    lipid    = factor(lipid, levels = c("TG", "CE", "FC", "PL")))

# ---------------------------------------------------------
# A. FAMILY-LEVEL TESTS
# answers: does VLDL differ from IDL/LDL or HDL for TG, CE, FC, PL?
# ---------------------------------------------------------
family_model_results <- list()
family_pairwise_results <- list()

for (lip in levels(comp_long$lipid)) {
  
  df_lip <- comp_long %>% filter(lipid == lip) %>%
    group_by(.sample_id, family, lipid) %>%
    summarise(  pct_family = mean(pct, na.rm = TRUE), 
      .groups = "drop" )
  
  fit_family <- lmer(pct_family ~ family + (1 | .sample_id), data = df_lip)
  
  family_model_results[[lip]] <- anova(fit_family) %>%
    as.data.frame() %>%  tibble::rownames_to_column("term") %>%
    mutate(lipid = lip)
  
  emm_family <- emmeans(fit_family, ~ family)
  
  family_pairwise_results[[lip]] <- pairs(emm_family, adjust = "fdr") %>%
    as.data.frame() %>% mutate(lipid = lip)
}

family_model_table <- bind_rows(family_model_results)
family_pairwise_table <- bind_rows(family_pairwise_results)

write.csv(family_model_table,
          "Composition_Family_Level_Overall_Tests.csv",
          row.names = FALSE)

write.csv(family_pairwise_table,
          "Composition_Family_Level_Pairwise_FDR.csv",
          row.names = FALSE)

# ---------------------------------------------------------
# B. SUBCLASS-LEVEL TESTS
# answers: XL_HDL vs S_HDL, XL_VLDL vs XL_HDL, etc.
# ---------------------------------------------------------
subclass_model_results <- list()
subclass_pairwise_results <- list()

for (lip in levels(comp_long$lipid)) {
  
  df_lip <- comp_long %>%  filter(lipid == lip)
  
  fit_subclass <- lmer(pct ~ subclass + (1 | .sample_id), data = df_lip)
  
  subclass_model_results[[lip]] <- anova(fit_subclass) %>%
    as.data.frame() %>% tibble::rownames_to_column("term") %>%
    mutate(lipid = lip)
  
  emm_subclass <- emmeans(fit_subclass, ~ subclass)
  
  subclass_pairwise_results[[lip]] <- pairs(emm_subclass, adjust = "fdr") %>%
    as.data.frame() %>% mutate(lipid = lip)
}

subclass_model_table <- bind_rows(subclass_model_results)
subclass_pairwise_table <- bind_rows(subclass_pairwise_results)

write.csv(subclass_model_table, "Composition_Subclass_Overall_Tests.csv",
          row.names = FALSE)

write.csv(subclass_pairwise_table, "Composition_Subclass_Pairwise_FDR.csv",
          row.names = FALSE)

# ---------------------------------------------------------
# C. KEEP ONLY SIGNIFICANT PAIRS
# ---------------------------------------------------------
sig_family_pairs <- family_pairwise_table %>% filter(p.value < 0.05)

sig_subclass_pairs <- subclass_pairwise_table %>% filter(p.value < 0.05)

write.csv(sig_family_pairs, "Composition_Family_Level_Significant_Pairs.csv",
          row.names = FALSE)

write.csv(sig_subclass_pairs, "Composition_Subclass_Significant_Pairs.csv",
          row.names = FALSE)
# =========================================================
# LIPID DISTRIBUTION
# =========================================================
dist_long <- lipid_long %>%
  group_by(.sample_id, lipid) %>%
  mutate(total_lipid_across_subclasses = sum(value, na.rm = TRUE),
    pct = 100 * value / total_lipid_across_subclasses) %>% ungroup()
# =========================================================
# PLOT: LIPID COMPOSITION
# =========================================================
p_comp <- ggplot(comp_long, aes(x = subclass, y = pct, fill = subclass)) +
  geom_boxplot(width = 0.72, outlier.size = 0.18, alpha = 0.90) +
  facet_grid(lipid ~ family, scales = "free_x", space = "free_x", switch = "y") +
  scale_fill_manual(values = subclass_colors, drop = FALSE) +
  scale_y_continuous(
    position = "right",
    labels = label_percent(scale = 1),
    limits = c(0, 100),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Lipid composition of lipoprotein subclasses",
    x = NULL, y = "%"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"),
    strip.background = element_rect(fill = "white", colour = "black"),
    strip.text = element_text(face = "bold", size = 20),
    strip.placement = "outside",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold", size = 15),
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0)
  )

p_comp
# =========================================================
# PLOT: LIPID DISTRIBUTION
# =========================================================
p_dist <- ggplot(dist_long, aes(x = subclass, y = pct, fill = subclass)) +
  geom_boxplot(width = 0.72, outlier.size = 0.18, alpha = 0.90) +
  facet_grid(lipid ~ family, scales = "free_x", space = "free_x", switch = "y") +
  scale_fill_manual(values = subclass_colors, drop = FALSE) +
  scale_y_continuous(
    position = "right",
    labels = label_percent(scale = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Lipid distribution along lipoprotein subclasses",
    x = NULL, y = "%"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"),
    strip.background = element_rect(fill = "white", colour = "black"),
    strip.text = element_text(face = "bold", size = 20),
    strip.placement = "outside",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "bold", size = 15),
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0)
  )

p_dist
# =========================================================
# SAVE
# =========================================================
ggsave("Lipoprotein_Lipid_Composition_Boxplots.png", p_comp,
       width = 7, height = 12, dpi = 500)

ggsave("Lipoprotein_Lipid_Distribution_Boxplots.png", p_dist,
       width = 7, height = 12, dpi = 500)

# =========================================================
# =========================================================
# =========================================================
# =========================================================
# COMPOSITIONAL ANALYSIS OF TG, CE, FC, PL ACROSS SUBCLASSES
# =========================================================
# ---------------------------------------------------------
# 1. WIDE COMPOSITION TABLE: one row per sample_id x subclass
# ---------------------------------------------------------
comp_wide <- lipid_long %>%
  dplyr::select(.sample_id, subclass, family, lipid, value) %>%
  tidyr::pivot_wider(names_from = lipid, values_from = value) %>%
  dplyr::filter(!is.na(TG), !is.na(CE), !is.na(FC), !is.na(PL)) %>%
  mutate( subclass = factor(subclass, levels = subclass_order),
          family   = factor(family, levels = c("VLDL", "IDL/LDL", "HDL")))

# ---------------------------------------------------------
# 2. ZERO REPLACEMENT
# replaces 0s with small compositionally-valid values
# ---------------------------------------------------------
comp_parts <- as.matrix(comp_wide[, c("TG", "CE", "FC", "PL")])

if (sum(comp_parts == 0, na.rm = TRUE) > 0) {
  
  comp_repl <- zCompositions::cmultRepl(
    comp_parts, label = 0,
    method = "CZM", output = "p-counts" )
  
  colnames(comp_repl) <- c("TG", "CE", "FC", "PL")
  
  comp_wide_repl <- bind_cols(
    comp_wide %>% dplyr::select(.sample_id, subclass, family),
    as.data.frame(comp_repl)
  )
  
} else {
  
  comp_wide_repl <- comp_wide %>%
    dplyr::select(.sample_id, subclass, family, TG, CE, FC, PL)
}

# ---------------------------------------------------------
# CLOSURE TO PROPORTIONS
# ---------------------------------------------------------
comp_wide_repl <- comp_wide_repl %>%
  mutate(total = TG + CE + FC + PL) %>%
  mutate( TG = TG / total,
          CE = CE / total,
          FC = FC / total,
          PL = PL / total
  ) %>% dplyr::select(-total)

# ---------------------------------------------------------
# OVERALL COMPOSITION TEST USING CLR + PERMANOVA
# ---------------------------------------------------------
clr_mat <- compositions::clr(as.matrix(comp_wide_repl[, c("TG", "CE", "FC", "PL")]))

clr_df <- bind_cols(
  comp_wide_repl %>% dplyr::select(.sample_id, subclass, family),
  as.data.frame(clr_mat))

# overall test: does full composition differ across subclasses?
adonis_overall <- vegan::adonis2(
  clr_mat ~ subclass, data = clr_df,
  permutations = 999,
  method = "euclidean",
  strata = clr_df$.sample_id)

print(adonis_overall)

# save result
write.csv( as.data.frame(adonis_overall),
           "Compositional_Overall_Subclass_PERMANOVA.csv")

# ---------------------------------------------------------
# PAIRWISE COMPOSITION TESTS BETWEEN SUBCLASSES
# ---------------------------------------------------------
subclasses_present <- levels(droplevels(clr_df$subclass))

pairwise_comp_results <- combn(subclasses_present, 2, simplify = FALSE) %>%
  purrr::map_dfr(function(pair) {
    
    df_sub <- clr_df %>%
      filter(subclass %in% pair) %>% droplevels()
    
    clr_sub <- as.matrix(df_sub[, c("TG", "CE", "FC", "PL")])
    
    test <- vegan::adonis2(
      clr_sub ~ subclass,
      data = df_sub,
      permutations = 999,
      method = "euclidean",
      strata = df_sub$.sample_id )
    tibble(
      group1 = pair[1],
      group2 = pair[2],
      F_value = test$F[1],
      R2 = test$R2[1],
      p_value = test$`Pr(>F)`[1]
    )
  })

pairwise_comp_results <- pairwise_comp_results %>%
  mutate(p_adj_fdr = p.adjust(p_value, method = "fdr")) %>%
  arrange(p_adj_fdr, p_value)

write.csv(pairwise_comp_results,
          "Compositional_Pairwise_Subclass_PERMANOVA_FDR.csv",
          row.names = FALSE)

# ---------------------------------------------------------
# TG-ENRICHMENT ANALYSIS USING THE SAME FOUR-PART CLR SCALE
# ---------------------------------------------------------
comp_wide_repl <- comp_wide_repl %>%
  mutate( TG_vs_rest = log(TG / ((TG * CE * FC * PL)^(1/4))) )

fit_tg_ratio <- lmer(TG_vs_rest ~ subclass + (1 | .sample_id), data = comp_wide_repl)

tg_ratio_overall <- anova(fit_tg_ratio)
tg_ratio_pairs <- emmeans(fit_tg_ratio, pairwise ~ subclass, adjust = "fdr")

write.csv(as.data.frame(tg_ratio_overall),
          "TG_vs_Rest_Logratio_Overall_Test.csv")

write.csv( as.data.frame(tg_ratio_pairs$contrasts),
           "TG_vs_Rest_Logratio_Pairwise_FDR.csv",row.names = FALSE)

print(tg_ratio_overall)
print(tg_ratio_pairs$contrasts)

# CLR PCA / dispersion QC
clr_pca <- prcomp(clr_mat, center = TRUE, scale. = FALSE)

pca_df <- cbind(clr_df[, c(".sample_id", "subclass", "family")],
                as.data.frame(clr_pca$x[, 1:2]))

ggplot(pca_df, aes(PC1, PC2, color = family)) +
  geom_point(alpha = 0.35, size = 1.2) +
  facet_wrap(~ family) + theme_classic()

# dispersion test
dist_clr <- dist(clr_mat)
bd <- betadisper(dist_clr, group = clr_df$subclass)
anova(bd)
permutest(bd)

plot(bd)

# ---------------------------------------------------------
# heatmap
# x-axis = reference subclass
# y-axis = compared subclass
# ---------------------------------------------------------
make_logratio_heatmap <- function(pairwise_obj, title_text, out_file) {
  
  subclass_levels <- subclass_order
  
  # same spaced positions for x and y
  pos_df <- tibble(subclass = subclass_levels,
                   pos = c(1:6, 8:11, 13:16) )
  
  df <- as.data.frame(pairwise_obj$contrasts) %>%
    separate(contrast, into = c("group1", "group2"), sep = " - ") %>%
    mutate(
      group1 = str_trim(group1),
      group2 = str_trim(group2),
      group1 = factor(group1, levels = subclass_levels),
      group2 = factor(group2, levels = subclass_levels),
      i1 = as.numeric(group1),
      i2 = as.numeric(group2),
      sig = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        TRUE ~ ""
      )  ) %>%
    # keep visual upper triangle
    filter(i1 < i2) %>%
    left_join(pos_df %>% rename(group1 = subclass, y_plot = pos), by = "group1") %>%
    left_join(pos_df %>% rename(group2 = subclass, x_plot = pos), by = "group2")
  
  p <- ggplot(df, aes(x = x_plot, y = y_plot, fill = estimate)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sig), size = 3) +
    
    scale_fill_gradient2(
      low = "navy",
      mid = "white",
      high = "firebrick",
      midpoint = 0,
      name = "CLR difference"  ) +
    
    scale_x_continuous( breaks = pos_df$pos,
                        labels = pos_df$subclass, expand = c(0, 0) ) +
    scale_y_continuous( trans = "reverse",
                        breaks = pos_df$pos, labels = pos_df$subclass,
                        expand = c(0, 0) ) +
    
    coord_fixed(clip = "off") +
    
    labs(  title = title_text,
           x = "Reference subclass",
           y = "Compared subclass" ) +
    
    # family labels above columns
    annotate("text", x = mean(c(1, 6)),   y = 0, label = "VLDL",    fontface = "bold", size = 6) +
    annotate("text", x = mean(c(8, 11)),  y = 0, label = "IDL/LDL", fontface = "bold", size = 5) +
    annotate("text", x = mean(c(13, 16)), y = 0, label = "HDL",     fontface = "bold", size = 6) +
    
    theme_minimal(base_size = 11) +
    theme( panel.grid = element_blank(),
           axis.text.x = element_text(size = 14, angle = 75, hjust = 1, vjust = 0.5, face = "bold"),
           axis.text.y = element_text(size = 14, face = "bold"),
           plot.title = element_text(face = "bold", hjust = 0.5),
           plot.subtitle = element_text(hjust = 0.5),
           axis.title.x = element_text(size = 18, face = "bold", margin = margin(t = 40)),
           axis.title.y = element_text(size = 18, face = "bold"),
           legend.position = "right",
           plot.margin = margin(35, 20, 35, 20) )
  
  print(p)
  ggsave(out_file, p, width = 9, height = 8, dpi = 400)
  return(p)
}

# ---------------------------------------------------------
# TG HEATMAP
# ---------------------------------------------------------
tg_pairs_df <- as.data.frame(tg_ratio_pairs$contrasts) %>%
  separate(contrast, into = c("group1", "group2"), sep = " - ") %>%
  mutate(group1 = str_trim(group1),
         group2 = str_trim(group2),
         group1 = factor(group1, levels = subclass_order),
         group2 = factor(group2, levels = subclass_order),
         sig = case_when(
           p.value < 0.001 ~ "***",
           p.value < 0.01  ~ "**",
           p.value < 0.05  ~ "*",
           TRUE ~ ""  )
  )

p_tg_heatmap <- make_logratio_heatmap(
  tg_ratio_pairs, "Trigrycerides (TG)",
  "TG_vs_rest_pairwise_heatmap.png")

# ---------------------------------------------------------
# 5B. OTHER ENRICHMENT ANALYSES
# each lipid relative to the geometric mean of the same four-part composition
# ---------------------------------------------------------
comp_wide_repl <- comp_wide_repl %>%
  mutate(
    CE_vs_rest = log(CE / ((TG * CE * FC * PL)^(1/4))),
    FC_vs_rest = log(FC / ((TG * CE * FC * PL)^(1/4))),
    PL_vs_rest = log(PL / ((TG * CE * FC * PL)^(1/4)))  )

# ---------------------------------------------------------
# FIT MODELS
# ---------------------------------------------------------
fit_ce_ratio <- lmer(CE_vs_rest ~ subclass + (1 | .sample_id), data = comp_wide_repl)
fit_fc_ratio <- lmer(FC_vs_rest ~ subclass + (1 | .sample_id), data = comp_wide_repl)
fit_pl_ratio <- lmer(PL_vs_rest ~ subclass + (1 | .sample_id), data = comp_wide_repl)

ce_ratio_overall <- anova(fit_ce_ratio)
fc_ratio_overall <- anova(fit_fc_ratio)
pl_ratio_overall <- anova(fit_pl_ratio)

ce_ratio_pairs <- emmeans(fit_ce_ratio, pairwise ~ subclass, adjust = "fdr")
fc_ratio_pairs <- emmeans(fit_fc_ratio, pairwise ~ subclass, adjust = "fdr")
pl_ratio_pairs <- emmeans(fit_pl_ratio, pairwise ~ subclass, adjust = "fdr")

# ---------------------------------------------------------
# SAVE TABLES
# ---------------------------------------------------------
write.csv(as.data.frame(ce_ratio_overall),
          "CE_vs_Rest_Logratio_Overall_Test.csv")

write.csv(as.data.frame(ce_ratio_pairs$contrasts),
          "CE_vs_Rest_Logratio_Pairwise_FDR.csv",
          row.names = FALSE)

write.csv(as.data.frame(fc_ratio_overall),
          "FC_vs_Rest_Logratio_Overall_Test.csv")

write.csv(as.data.frame(fc_ratio_pairs$contrasts),
          "FC_vs_Rest_Logratio_Pairwise_FDR.csv",
          row.names = FALSE)

write.csv(as.data.frame(pl_ratio_overall),
          "PL_vs_Rest_Logratio_Overall_Test.csv")

write.csv(as.data.frame(pl_ratio_pairs$contrasts),
          "PL_vs_Rest_Logratio_Pairwise_FDR.csv",
          row.names = FALSE)

print(ce_ratio_overall)
print(ce_ratio_pairs$contrasts)

print(fc_ratio_overall)
print(fc_ratio_pairs$contrasts)

print(pl_ratio_overall)
print(pl_ratio_pairs$contrasts)

# ---------------------------------------------------------
# PLOT HEATMAPS
# ---------------------------------------------------------
p_ce_heatmap <- make_logratio_heatmap(
  ce_ratio_pairs, "Cholesterol Esters (CE)",
  "CE_vs_rest_pairwise_heatmap.png")

p_fc_heatmap <- make_logratio_heatmap(
  fc_ratio_pairs,  "Free Cholesterol (FC)",
  "FC_vs_rest_pairwise_heatmap.png")

p_pl_heatmap <- make_logratio_heatmap(
  pl_ratio_pairs, "Phospholipids (PL)",
  "PL_vs_rest_pairwise_heatmap.png")

################################################################################
# Shared HDL subclass color palette
# # Keep this identical across Turkana, Finland, Hong Kong, and any other cohort
# # ggsci
# HDL_subclass_colors <- ggsci::pal_npg("nrc")(4)
# HDL_subclass_colors <- setNames(HDL_subclass_colors, c("Small","Medium","Large","Extra Large"))
################################################################################
################################################################################
# FINNISH COHORT
# Source: https://doi.org/10.1093/ije/dyab156
# Data used here averaged male and female values to obtain one
# approximate cohort-level abundance value per subclass for plotting.
################################################################################
finnish_data <- data.frame(
  SubClass = c("Extra Large", "Large", "Medium", "Small"),
  Male_P   = c(3.07e-7, 9.65e-7, 2.33e-6, 5.66e-6),
  Female_P = c(5.32e-7, 1.63e-6, 2.55e-6, 5.45e-6)) %>%
  mutate(Mean_Value = (Male_P + Female_P) / 2,
    SubClass = factor(SubClass, levels = c("Extra Large", "Large", "Medium", "Small")),
    Percentage = Mean_Value / sum(Mean_Value) * 100,
    Label = paste0(round(Percentage, 1), "%")) %>%
  arrange(SubClass) %>%
  mutate(ymax = cumsum(Percentage),
    ymin = lag(ymax, default = 0),
    mid  = (ymin + ymax) / 2)
################################################################################
# HONG KONG COHORT
# Summary statistics extracted from the Hong Kong paper
# were used directly to calculate relative subclass proportions.
################################################################################
hong_kong_data <- data.frame(
  SubClass   = c("Extra Large", "Large", "Medium", "Small"),
  Mean_Value = c(0.26, 1.4, 4.9, 15.0),
  SD = c(0.11, 0.9, 1.2, 1.9)) %>%
  mutate(
    SubClass = factor(SubClass, levels = c("Extra Large", "Large", "Medium", "Small")),
    Percentage = Mean_Value / sum(Mean_Value) * 100,
    Label = paste0(round(Percentage, 1), "%")) %>% arrange(SubClass) %>%
  mutate(ymax = cumsum(Percentage),
    ymin = lag(ymax, default = 0),
    mid  = (ymin + ymax) / 2)
################################################################################
# Plot function so both cohort pies match perfectly
################################################################################
make_hdl_pie <- function(df, title_text, show_legend = TRUE) {
  ggplot(df, aes(ymax = ymax, ymin = ymin, xmax = 4, xmin = 2, fill = SubClass)) +
    geom_rect(color = "white") + coord_polar(theta = "y") +
    geom_text(aes(x = 4.5, y = mid, label = Label), size = 5) +
    xlim(c(0, 5)) +
    scale_fill_manual(values = HDL_subclass_colors, drop = FALSE) +
    labs(title = title_text, fill = "Subclass") +
    theme_void() +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 12),
      legend.position = if (show_legend) "right" else "none",
      plot.background = element_rect(color = "grey40", fill = "white", linewidth = 0.8),
      plot.margin = margin(8, 8, 8, 8))
}
################################################################################
# TURKANA COHORT (_P only = No. of Particles)
# Extract subclass abundance for HDL particle number only
# from the Turkana NMR summary already created EARLIER above
################################################################################
turkana_p_data <- hdl_combined_summary %>%
  filter(lifestyle_group_MW == "WholePopulation",
    Particle == "No. of Particles") %>%
  dplyr::select(SubClass, Mean_Value, Percentage, Label) %>%
  mutate(SubClass = factor(SubClass, 
                levels = c("Extra Large", "Large", "Medium", "Small"))) %>%
  arrange(SubClass) %>%
  mutate(ymax = cumsum(Percentage),
    ymin = lag(ymax, default = 0),
    mid  = (ymin + ymax) / 2)
################################################################################
# Build the pies
################################################################################
pie_chart_finland <- make_hdl_pie(
  finnish_data, "Finnish Cohort", show_legend = FALSE)

pie_chart_hongkong <- make_hdl_pie(
  hong_kong_data, "Hong Kong Cohort", show_legend = FALSE)

pie_chart_turkana <- make_hdl_pie(
  turkana_p_data, "Turkana Cohort (P only)", show_legend = TRUE)
################################################################################
# Combine side by side
################################################################################
combined_pies <- pie_chart_finland + pie_chart_hongkong + pie_chart_turkana +
  plot_layout(ncol = 3)
print(combined_pies)
ggsave("HDL_Subclass_Distribution_Finland_vs_HongKong.png",
  plot = combined_pies,
  width = 14, height = 6, dpi = 300, bg = "white")

################################################################################
## JOINT HEATMAPS: HDL, LDL, and VLDL vs inflammation/diet/physical activity
################################################################################

################################################################################
## 1. Define / check marker columns
################################################################################
# already defined 
# inflammation_and_diet_ish_cols <- c(inflammation_and_diet_ish_cols, "water_activity_score")
# Make sure marker columns exist in the dataset
inflammation_and_diet_ish_cols <- intersect(
  inflammation_and_diet_ish_cols,
  names(Data_for_NMR_ANALYSIS))

################################################################################
## 2. Define lipoprotein molecule sets
################################################################################
# ---------------- HDL ----------------
HDL_cols <- grep("^(S|M|L|XL)_HDL_(FC|PL|CE|TG|C|P|L)",
  names(Data_for_NMR_ANALYSIS), value = TRUE)

# include field HDL if you want it in the same heatmap
HDL_cols <- unique(c(HDL_cols, "HDL.cholesterol.mg.dL"))
HDL_cols <- HDL_cols[HDL_cols %in% names(Data_for_NMR_ANALYSIS)]

# ---------------- LDL ----------------
LDL_cols <- grep("^(S|M|L|XL)_LDL_(FC|PL|CE|TG|C|P|L)",
  names(Data_for_NMR_ANALYSIS), value = TRUE)

# remove VLDL-contaminated matches just in case
LDL_cols <- LDL_cols[!str_detect(LDL_cols, "VLDL")]
LDL_cols <- unique(c(LDL_cols, "LDL.cholesterol.mg.dL"))
LDL_cols <- LDL_cols[LDL_cols %in% names(Data_for_NMR_ANALYSIS)]

# ---------------- VLDL ----------------
VLDL_cols <- grep("^(XS|S|M|L|XL)_VLDL_(FC|PL|CE|TG|C|P|L)",
  names(Data_for_NMR_ANALYSIS), value = TRUE)

VLDL_cols <- unique(VLDL_cols)
VLDL_cols <- VLDL_cols[VLDL_cols %in% names(Data_for_NMR_ANALYSIS)]

cat("HDL columns found:", length(HDL_cols), "\n")
cat("LDL columns found:", length(LDL_cols), "\n")
cat("VLDL columns found:", length(VLDL_cols), "\n")

################################################################################
## Function: run correlations for one lipoprotein family
################################################################################

make_lipoprotein_cor_df <- function(data, lipid_cols, marker_cols,
                                    method = "spearman",
                                    p_adjust_method = "bonferroni",
                                    family_name = "HDL") {
  
  res <- do.call(rbind, lapply(lipid_cols, function(xcol) {
    
    x_raw <- data[[xcol]]
    x <- suppressWarnings(as.numeric(as.character(x_raw)))
    
    do.call(rbind, lapply(marker_cols, function(ycol) {
      
      y_raw <- data[[ycol]]
      y <- suppressWarnings(as.numeric(as.character(y_raw)))
      
      ok <- complete.cases(x, y)
      
      if (sum(ok) < 5 || sd(x[ok]) == 0 || sd(y[ok]) == 0) {
        return(data.frame(
          Lipoprotein = xcol,
          Marker = ycol,
          N = sum(ok),
          r = NA_real_,
          p = NA_real_,
          Family = family_name,
          stringsAsFactors = FALSE
        ))
      }
      
      ct <- suppressWarnings(cor.test(x[ok], y[ok], method = method))
      
      data.frame(
        Lipoprotein = xcol,
        Marker = ycol,
        N = sum(ok),
        r = unname(ct$estimate),
        p = ct$p.value,
        Family = family_name,
        stringsAsFactors = FALSE
      )
    }))
  }))
  
  res$adj_p <- p.adjust(res$p, method = p_adjust_method)
  res <- res[order(res$adj_p, -abs(res$r)), ]
  
  return(res)
}

################################################################################
## Function: pretty ordering of lipoprotein rows
################################################################################

order_lipoproteins <- function(x) {
  subclass_rank <- case_when(
    str_starts(x, "XS_") ~ 1,
    str_starts(x, "S_")  ~ 2,
    str_starts(x, "M_")  ~ 3,
    str_starts(x, "L_")  ~ 4,
    str_starts(x, "XL_") ~ 5,
    TRUE ~ 6
  )
  
  component_rank <- case_when(
    str_detect(x, "_P$")  ~ 1,
    str_detect(x, "_L$")  ~ 2,
    str_detect(x, "_C$")  ~ 3,
    str_detect(x, "_CE$") ~ 4,
    str_detect(x, "_FC$") ~ 5,
    str_detect(x, "_PL$") ~ 6,
    str_detect(x, "_TG$") ~ 7,
    TRUE ~ 8
  )
  
  tibble(name = x, subclass_rank = subclass_rank, component_rank = component_rank) %>%
    arrange(subclass_rank, component_rank, name) %>%
    pull(name)
}

################################################################################
## function: plot one heatmap
################################################################################

plot_lipoprotein_heatmap <- function(cor_df,
                                     title_text,
                                     width = 10,
                                     height = 8,
                                     file_name = NULL) {
  
  plot_df <- cor_df %>%
    filter(!is.na(r), !is.na(adj_p)) %>%
    mutate(sig = adj_p < 0.05,
      sig_lab = ifelse(sig, "*", ""),
      Marker = recode(Marker,
                      "COLO_C_REACTIVE_PROTEIN_mg/L" = "CRP", 
                      "water_activity_score" = "Physical Activity" ))
  
  # ---- force marker order ----
  marker_priority <- c("Physical Activity", "CRP", "GlycA", "Albumin")
  
  marker_order <- c(marker_priority,
    setdiff(unique(plot_df$Marker), marker_priority))
  
  # preserve sensible lipoprotein ordering
  lipid_order <- order_lipoproteins(unique(plot_df$Lipoprotein))
  
  plot_df <- plot_df %>%
    mutate( Marker = factor(Marker, levels = marker_order),
      Lipoprotein = factor(Lipoprotein, levels = rev(lipid_order)))
  
  p <- ggplot(plot_df, aes(x = Marker, y = Lipoprotein, fill = r)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sig_lab), size = 4.3) +
    scale_fill_gradient2(low = "#D73027",
      mid = "white", high = "#4575B4",
      midpoint = 0, limits = c(-1, 1),
      name = "Correlation") +
    labs(x = NULL, y = NULL, title = title_text) +
    theme_minimal(base_size = 13) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 14),
      axis.text.y = element_text(size = 14),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
      panel.grid = element_blank(),
      legend.position = "right")
  
  if (!is.null(file_name)) {
    ggsave(file_name, plot = p, width = width, height = height, dpi = 300)
  }
  
  return(p)
}
################################################################################
## Run correlations for each lipoprotein family
################################################################################

hdl_cor_res <- make_lipoprotein_cor_df(
  data = Data_for_NMR_ANALYSIS,
  lipid_cols = HDL_cols,
  marker_cols = inflammation_and_diet_ish_cols,
  method = "spearman",
  p_adjust_method = "bonferroni",
  family_name = "HDL")

ldl_cor_res <- make_lipoprotein_cor_df(
  data = Data_for_NMR_ANALYSIS,
  lipid_cols = LDL_cols,
  marker_cols = inflammation_and_diet_ish_cols,
  method = "spearman",
  p_adjust_method = "bonferroni",
  family_name = "LDL")

vldl_cor_res <- make_lipoprotein_cor_df(
  data = Data_for_NMR_ANALYSIS,
  lipid_cols = VLDL_cols,
  marker_cols = inflammation_and_diet_ish_cols,
  method = "spearman",
  p_adjust_method = "bonferroni",
  family_name = "VLDL")

################################################################################
## Save correlation tables
################################################################################
write.csv(hdl_cor_res,  "HDL_all_correlations_inflammation_diet_activity.csv",  row.names = FALSE)
write.csv(ldl_cor_res,  "LDL_all_correlations_inflammation_diet_activity.csv",  row.names = FALSE)
write.csv(vldl_cor_res, "VLDL_all_correlations_inflammation_diet_activity.csv", row.names = FALSE)
################################################################################
## Make the three large heatmaps
################################################################################
hdl_heatmap <- plot_lipoprotein_heatmap(cor_df = hdl_cor_res,
  title_text = "HDL molecules vs inflammation, diet, and physical activity markers",
  width = 8,  height = 14, file_name = "HDL_all_heatmap.png")

ldl_heatmap <- plot_lipoprotein_heatmap(cor_df = ldl_cor_res,
  title_text = "LDL molecules vs inflammation, diet, and physical activity markers",
  width = 8, height = 14, file_name = "LDL_all_heatmap.png")

vldl_heatmap <- plot_lipoprotein_heatmap(cor_df = vldl_cor_res,
  title_text = "VLDL molecules vs inflammation, diet, and physical activity markers",
  width = 8, height = 14, file_name = "VLDL_all_heatmap.png")
################################################################################
## Print them
################################################################################
hdl_heatmap
ldl_heatmap
vldl_heatmap
################################################################################
## EXPORT TABLES
################################################################################
################################################################################
################################################################################
################################################################################
################################################################################
################################################################################
## NEW MEDIATION ANALYSIS (flipped question)
## Ask: Does inflammation mediate the effect of lifestyle on each metabolite?
## Lifestyle → Inflammation → Metabolite
################################################################################
# ---- Create a fresh object (so not to touch main data) ----
Data_for_MEDIATION22 <- Data_for_NMR_ANALYSIS
colnames(Data_for_MEDIATION22)
# ---- Define metabolite + inflammation columns ----
metabolite_cols_med <- names(Data_for_MEDIATION22[, c(10:11, 15:54, 67:86, 89:187, 189:192, 195:204)])
# inflammation columns
inflammation_cols_med <- names(Data_for_MEDIATION22[, c(9, 13, 14, 87, 88, 188, 56:64)])
# ---- Ensure proper formats ----
Data_for_MEDIATION22 <- Data_for_MEDIATION22 %>%
  mutate(
    lifestyle_group_MW = factor(lifestyle_group_MW, levels = c("Rural", "Urban")),
    Sex = factor(Sex), Age = as.numeric(Age) )

################################################################################
## MEDIATION LOOP: Lifestyle → Inflammation → Metabolite
################################################################################

mediation_results_flipped <- map_dfr(inflammation_cols_med, function(inflamm) {
  
  map_dfr(metabolite_cols_med, function(metab) {
    
    df <- Data_for_MEDIATION22 %>%
      dplyr::select(
        Lifestyle = lifestyle_group_MW,
        Mediator  = !!sym(inflamm),   # inflammation is now the mediator
        Outcome   = !!sym(metab),     # metabolite is now the outcome
        Age, Sex) %>%
      mutate(
        Lifestyle = factor(Lifestyle, levels = c("Rural", "Urban")),
        Mediator  = as.numeric(Mediator),
        Outcome   = as.numeric(Outcome)) %>% drop_na()
    
    if (nrow(df) < 30 ||
        var(df$Mediator, na.rm = TRUE) == 0 ||
        var(df$Outcome, na.rm = TRUE) == 0 ||
        n_distinct(df$Lifestyle) < 2) {
      return(NULL)
    }
    
    n_by_group <- table(df$Lifestyle)
    n_Rural <- if ("Rural" %in% names(n_by_group)) unname(n_by_group["Rural"]) else 0
    n_urban     <- if ("Urban" %in% names(n_by_group)) unname(n_by_group["Urban"]) else 0
    
    med_sd_Rural <- df %>% filter(Lifestyle == "Rural") %>%
      summarise(sd = sd(Mediator, na.rm = TRUE)) %>%
      pull(sd)
    
    med_sd_urban <- df %>%  filter(Lifestyle == "Urban") %>%
      summarise(sd = sd(Mediator, na.rm = TRUE)) %>%
      pull(sd)
    
    out_sd_Rural <- df %>%  filter(Lifestyle == "Rural") %>%
      summarise(sd = sd(Outcome, na.rm = TRUE)) %>%
      pull(sd)
    
    out_sd_urban <- df %>%
      filter(Lifestyle == "Urban") %>%
      summarise(sd = sd(Outcome, na.rm = TRUE)) %>%
      pull(sd)
    
    tryCatch({
      # Mediator model: inflammation ~ lifestyle + covariates
      model.M <- lm(Mediator ~ Lifestyle + Age + Sex, data = df)
      # Outcome model: metabolite ~ inflammation + lifestyle + covariates
      model.Y <- lm(Outcome ~ Mediator + Lifestyle + Age + Sex, data = df)
      
      med <- mediate( model.M, model.Y,
        treat    = "Lifestyle",
        mediator = "Mediator",
        boot     = TRUE,
        sims     = 1000)
      
      r2_mediator <- summary(model.M)$r.squared
      r2_outcome  <- summary(model.Y)$r.squared
      cor_med_out <- suppressWarnings(cor(df$Mediator, df$Outcome, use = "complete.obs"))
      
      tibble(
        Inflammation = inflamm,
        Metabolite   = metab,
        
        N = nrow(df),
        N_Rural = n_Rural,
        N_Urban = n_urban,
        group_balance = pmin(n_Rural, n_urban) / nrow(df),
        
        Mediator_var = var(df$Mediator, na.rm = TRUE),
        Outcome_var  = var(df$Outcome, na.rm = TRUE),
        Mediator_sd_Rural = med_sd_Rural,
        Mediator_sd_Urban     = med_sd_urban,
        Outcome_sd_Rural  = out_sd_Rural,
        Outcome_sd_Urban      = out_sd_urban,
        
        R2_Mediator = r2_mediator,
        R2_Outcome  = r2_outcome,
        Cor_Med_Outcome = cor_med_out,
        
        ACME       = med$d0,
        ACME_p     = med$d0.p,
        ACME_lower = med$d0.ci[1],
        ACME_upper = med$d0.ci[2],
        
        ADE        = med$z0,
        ADE_p      = med$z0.p,
        
        Total_Effect  = med$tau.coef,
        Prop_Mediated = med$n0
      )
      
    }, error = function(e) {
      return(NULL)
    })
  })
})

################################################################################
## MULTIPLE TESTING CORRECTION
################################################################################
mediation_results_flipped <- mediation_results_flipped %>%
  mutate(ACME_p_FDR = p.adjust(ACME_p, method = "fdr"))

sig_mediators_flipped <- mediation_results_flipped %>%
  filter(ACME_p_FDR < 0.05)

################################################################################
## PREP DATA FOR PLOTTING:
## Question: Does inflammation/DIET mediate the effect of lifestyle on metabolite?
## Path: Lifestyle → Inflammation/DIET → Metabolite
################################################################################
# prettier inflammation names
pretty_inflamm_map <- c( "Albumin" = "Albumin", "GlycA" = "GlycA",
  "LBP_ELISA_Adjusted_dilutionFactor_finalConcentration_ug_ml" = "LBP",
  "COLO_C_REACTIVE_PROTEIN_mg/L" = "CRP")

med_plot_df <- mediation_results_flipped %>%
  mutate( Inflammation_pretty = ifelse(
      Inflammation %in% names(pretty_inflamm_map),
      pretty_inflamm_map[Inflammation], Inflammation),
    Pair_Label = paste(Inflammation_pretty, Metabolite, sep = " \u2192 "),
    ACME_direction = case_when(
      ACME > 0  ~ "Positive ACME",
      ACME < 0  ~ "Negative ACME",
      TRUE      ~ "Zero" ),
    ACME_direction = factor(ACME_direction,
      levels = c("Positive ACME", "Negative ACME", "Zero")),
    neglog10_ACME_FDR = -log10(pmax(ACME_p_FDR, 1e-300)),
    abs_prop_med = abs(Prop_Mediated))

################################################################################
## SIMPLE QC 
################################################################################
## EXPORT TABLES
################################################################################
write.csv(med_plot_df, "Mediation_AllResults_ForPlotting_Flipped.csv", row.names = FALSE)
################################################################################
## FACETTED BUBBLE HEATMAP FOR MEDIATION RESULTS
## Pulls saved plotting table written previously in the the line above
target_mediators <- c(
"Unsaturation", "MUFA", "SFA", "PUFA",
"DHA", "Omega_3", "Omega_6", "Albumin", "GlycA"
)
################################################################################
## Separate figures for HDL, LDL+IDL, and VLDL
## size = Prop_mediated ; color = ACME
################################################################################
med_plot_df <- readr::read_csv( "Mediation_AllResults_ForPlotting_Flipped.csv",
  show_col_types = FALSE)
colnames(med_plot_df)
qc_sign_df <- med_plot_df %>%
  mutate( sig_fdr = ACME_p_FDR < 0.05,
    ci_width = abs(ACME_upper - ACME_lower),
    total_near_zero = abs(Total_Effect) < 0.001,
    sign_ACME = sign(ACME),
    sign_ADE  = sign(ADE),
    sign_TE   = sign(Total_Effect),
    acme_total_same_sign = sign_ACME == sign_TE,
    acme_ade_same_sign   = sign_ACME == sign_ADE,
    prop_extreme = abs(Prop_Mediated) > 5) %>%
  filter(is.na(Prop_Mediated) | abs(Prop_Mediated) <= 50) %>%
  mutate(  QC_class = case_when(
      sig_fdr & !total_near_zero & acme_total_same_sign & !prop_extreme ~ "Stable FDR hit",
      sig_fdr & total_near_zero ~ "Total Effect near zero",
      sig_fdr & prop_extreme ~ "Large prop mediated",
      TRUE ~ "Not significant" ),
    QC_class = factor(QC_class,
      levels = c( "Stable FDR hit",
        "Total Effect near zero",
        "Large prop mediated",
        "Not significant"  )  ),
    abs_prop_med_for_size = abs(Prop_Mediated)  )

qc_cols <- c( "Stable FDR hit" = "#2563EB",
  "Total Effect near zero" = "#F59E0B",
  "Large prop mediated" = "#DC2626",
  "Not significant" = "grey75")

common_theme <- theme_minimal(base_size = 12) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.direction = "horizontal",
    legend.title = element_text(face = "bold") )

common_guides <- guides(
  color = guide_legend(order = 1, nrow = 1),
  size  = guide_legend(order = 2, nrow = 1))

p1 <- ggplot(qc_sign_df, aes(x = Total_Effect, y = ACME)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_point(aes(color = QC_class, size = abs_prop_med_for_size), alpha = 0.8) +
  scale_color_manual(values = qc_cols, drop = FALSE, name = NULL) +
  scale_size_continuous(name = "|Prop. mediated|", range = c(2.2, 6.5)) +
  labs(title = "ACME vs Total effect",
    x = "Total effect", y = "ACME" ) +
  common_guides + common_theme

p2 <- ggplot(qc_sign_df, aes(x = Total_Effect, y = Prop_Mediated)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_point(aes(color = QC_class, size = abs_prop_med_for_size), alpha = 0.8) +
  scale_color_manual(values = qc_cols, drop = FALSE, name = NULL) +
  scale_size_continuous(name = "|Prop. mediated|", range = c(2.2, 6.5)) +
  labs(  title = "Proportion mediated vs Total effect",
    x = "Total effect", y = "Prop. mediated" ) +
  common_guides + common_theme

p3 <- ggplot(qc_sign_df, aes(x = ADE, y = ACME)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_point(aes(color = QC_class, size = abs_prop_med_for_size), alpha = 0.8) +
  scale_color_manual(values = qc_cols, drop = FALSE, name = NULL) +
  scale_size_continuous(name = "|Prop. mediated|", range = c(2.2, 6.5)) +
  labs( title = "ACME vs ADE",  x = "ADE",  y = "ACME" ) +
  common_guides + common_theme

p4 <- ggplot(qc_sign_df, aes(x = ACME_p_FDR, y = abs(Prop_Mediated))) +
  geom_vline(xintercept = 0.05, linetype = "dotted", color = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 1, linetype = "dotted", color = "grey50", linewidth = 0.5) +
  geom_point(aes(color = QC_class, size = abs_prop_med_for_size), alpha = 0.8) +
  scale_x_reverse() +
  scale_color_manual(values = qc_cols, drop = FALSE, name = NULL) +
  scale_size_continuous(name = "|Prop. mediated|", range = c(2.2, 6.5)) +
  labs(title = "|Prop. mediated| vs FDR",
    x = "FDR-adjusted p", y = "|Prop. mediated|" ) +
  common_guides + common_theme

p_qc_panel <- (p1 + p2) / (p3 + p4) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "QC panel for ACME & ADE & proportion MEDIATED consistency" ) &
  theme( legend.position = "bottom", legend.box = "vertical")

print(p_qc_panel)

ggsave("QC_Mediation_2x2_Sign_Panel.png",
  p_qc_panel, width = 13, height = 10, dpi = 300, bg = "white")

qc_table_for_filtering <- qc_sign_df %>%
  dplyr::select(Inflammation, Inflammation_pretty, Metabolite,
    ACME, ADE, Total_Effect, Prop_Mediated,
    ACME_p, ACME_p_FDR, acme_total_same_sign,
    total_near_zero, prop_extreme,  QC_class  )

write.csv(qc_table_for_filtering, "QC_Table_Mediation_Sign_Checks.csv", row.names = FALSE)
# ------------------------------------------------------------------------------
# FILTER BUBBLE-PLOT INPUT USING QC
# Keep only FDR-significant + stable hits for dots/whiskers
# BUT build y-axis molecule lists from the full data
# ------------------------------------------------------------------------------
plot_df_qc <- med_plot_df %>%
  dplyr::mutate( Mediator_for_plot = ifelse(
      !is.na(Inflammation_pretty) & Inflammation_pretty != "",
      Inflammation_pretty, Inflammation ) ) %>%
  dplyr::left_join( qc_sign_df %>%
      dplyr::select(Inflammation, Inflammation_pretty, Metabolite, QC_class),
    by = c("Inflammation", "Inflammation_pretty", "Metabolite")  ) %>%
  dplyr::filter(Mediator_for_plot %in% target_mediators) %>%
  dplyr::filter(!is.na(ACME_p_FDR), ACME_p_FDR < 0.05) %>%
  dplyr::filter(QC_class == "Stable FDR hit") %>%
  dplyr::filter(
    !is.na(ACME), !is.na(ACME_lower), !is.na(ACME_upper),
    !is.na(Prop_Mediated), !is.na(Metabolite) ) %>%
  dplyr::mutate( abs_ACME = abs(ACME),
    Mediator_for_plot = factor(Mediator_for_plot, levels = target_mediators) )

if (nrow(plot_df_qc) == 0) {
  stop("No QC-stable FDR-significant results found for the selected mediators.")
}

# ------------------------------------------------------------------------------
# BUILD FULL MOLECULE LISTS FROM ALL DATA (NOT QC-FILTERED DATA)
# So every molecule is listed on the y-axis even if it has no stable hit
# ------------------------------------------------------------------------------
all_for_lists <- med_plot_df %>%
  dplyr::mutate( Mediator_for_plot = ifelse(
      !is.na(Inflammation_pretty) & Inflammation_pretty != "",
      Inflammation_pretty, Inflammation ) ) %>%
  dplyr::filter(Mediator_for_plot %in% target_mediators) %>%
  dplyr::filter(!is.na(Metabolite))

hdl_molecules_all <- all_for_lists %>%
  dplyr::filter( ( stringr::str_detect(Metabolite, "(^|_)HDL") |
        stringr::str_detect(Metabolite, "^HDL\\.") |
        stringr::str_detect(Metabolite, "^HDL_")  ) &
      !Metabolite %in% c("non_HDL_C", "Non.HDL.mg.dL")
    |
      Metabolite %in% c("ApoA1", "COLO_APOLIPOPROTEINS_A1_g/L") ) %>%
  dplyr::pull(Metabolite) %>% unique() %>% sort()

ldl_idl_molecules_all <- all_for_lists %>%
  dplyr::filter(
    ( (stringr::str_detect(Metabolite, "(^|_)LDL") |
         stringr::str_detect(Metabolite, "^LDL\\.") |
         stringr::str_detect(Metabolite, "^LDL_") |
         Metabolite %in% c("Clinical_LDL_C", "LDL.cholesterol.mg.dL")) &
        !stringr::str_detect(Metabolite, "VLDL")
    ) |
      stringr::str_detect(Metabolite, "(^|_)IDL") |
      stringr::str_detect(Metabolite, "^IDL_") |
      Metabolite %in% c("ApoB", "COLO_APOLIPOPROTEIN_B_g/L")  ) %>%
  dplyr::pull(Metabolite) %>% unique() %>% sort()

vldl_molecules_all <- all_for_lists %>%
  dplyr::filter(  stringr::str_detect(Metabolite, "(^|_)VLDL") |
      stringr::str_detect(Metabolite, "^VLDL_") ) %>%
  dplyr::pull(Metabolite) %>% unique() %>% sort()

# ------------------------------------------------------------------------------
# HELPERS: group molecules into ordered family blocks + add spacer rows
# ------------------------------------------------------------------------------

get_family_group <- function(molecule, family_type = c("HDL", "VLDL", "LDL_IDL")) {
  family_type <- match.arg(family_type)
  
  if (family_type == "HDL") {
    dplyr::case_when(
      stringr::str_detect(molecule, "^HDL_") & !stringr::str_detect(molecule, "^[SMLX]+_HDL_") ~ "HDL_general",
      stringr::str_detect(molecule, "^S_HDL_")  ~ "S_HDL",
      stringr::str_detect(molecule, "^M_HDL_")  ~ "M_HDL",
      stringr::str_detect(molecule, "^L_HDL_")  ~ "L_HDL",
      stringr::str_detect(molecule, "^XL_HDL_") ~ "XL_HDL",
      TRUE ~ "Other"
    )
  } else if (family_type == "VLDL") {
    dplyr::case_when(
      stringr::str_detect(molecule, "^VLDL_") & !stringr::str_detect(molecule, "^(XXL|XL|L|M|S|XS)_VLDL_") ~ "VLDL_general",
      stringr::str_detect(molecule, "^S_VLDL_")   ~ "S_VLDL",
      stringr::str_detect(molecule, "^M_VLDL_")   ~ "M_VLDL",
      stringr::str_detect(molecule, "^L_VLDL_")   ~ "L_VLDL",
      stringr::str_detect(molecule, "^XL_VLDL_")  ~ "XL_VLDL",
      stringr::str_detect(molecule, "^XXL_VLDL_") ~ "XXL_VLDL",
      stringr::str_detect(molecule, "^XS_VLDL_")  ~ "XS_VLDL",
      TRUE ~ "Other"
    )
  } else {
    dplyr::case_when(
      stringr::str_detect(molecule, "^LDL_") & !stringr::str_detect(molecule, "^[SMLX]+_LDL_") ~ "LDL_general",
      stringr::str_detect(molecule, "^IDL_") ~ "IDL",
      stringr::str_detect(molecule, "^S_LDL_") ~ "S_LDL",
      stringr::str_detect(molecule, "^M_LDL_") ~ "M_LDL",
      stringr::str_detect(molecule, "^L_LDL_") ~ "L_LDL",
      TRUE ~ "Other"
    )
  }
}

make_grouped_levels <- function(molecule_vec, family_type = c("HDL", "VLDL", "LDL_IDL")) {
  family_type <- match.arg(family_type)
  
  df_levels <- tibble::tibble(Metabolite = unique(molecule_vec)) %>%
    dplyr::mutate(Group = get_family_group(Metabolite, family_type))
  
  group_order <- switch(
    family_type,
    "HDL" = c("HDL_general", "S_HDL", "M_HDL", "L_HDL", "XL_HDL", "Other"),
    "VLDL" = c("VLDL_general", "S_VLDL", "M_VLDL", "L_VLDL", "XL_VLDL", "XXL_VLDL", "XS_VLDL", "Other"),
    "LDL_IDL" = c("LDL_general", "S_LDL", "M_LDL", "L_LDL", "IDL", "Other")
  )
  
  out_levels <- c()
  spacer_count <- 0
  
  for (g in group_order) {
    current <- df_levels %>%
      dplyr::filter(Group == g) %>%
      dplyr::arrange(Metabolite) %>%
      dplyr::pull(Metabolite)
    
    if (length(current) > 0) {
      out_levels <- c(out_levels, current)
      spacer_count <- spacer_count + 1
      out_levels <- c(out_levels, paste0("spacer__", spacer_count))
    }
  }
  
  # remove final trailing spacer
  if (length(out_levels) > 0 && grepl("^spacer__", tail(out_levels, 1))) {
    out_levels <- head(out_levels, -1)
  }
  
  out_levels
}
# ------------------------------------------------------------------------------
# PLOT FUNCTION
# all molecules listed; only stable hits get dot + whisker
# ------------------------------------------------------------------------------

make_bubble_plot <- function(df, molecule_vec, plot_title, file_name,
                             family_type = c("HDL", "VLDL", "LDL_IDL")) {
  
  family_type <- match.arg(family_type)
  molecule_levels <- make_grouped_levels(molecule_vec, family_type = family_type)
  spacer_levels <- molecule_levels[stringr::str_detect(molecule_levels, "^spacer__")]
  
  sub_df <- df %>%
    dplyr::filter(Metabolite %in% molecule_vec) %>%
    dplyr::filter(!is.na(ACME), !is.na(ACME_lower), !is.na(ACME_upper)) %>%
    dplyr::mutate(
      Metabolite = as.character(Metabolite),
      Mediator_for_plot = factor(Mediator_for_plot, levels = target_mediators),
      abs_ACME = abs(ACME),
      abs_Prop_Mediated = abs(Prop_Mediated)
    )
  
  if (nrow(sub_df) == 0) {
    message(paste("No stable QC hits available for:", plot_title))
    sub_df <- tibble::tibble(
      ACME = numeric(0),
      ACME_lower = numeric(0),
      ACME_upper = numeric(0),
      Prop_Mediated = numeric(0),
      ACME_capped = numeric(0),
      abs_Prop_Mediated = numeric(0),
      Metabolite = character(0),
      Mediator_for_plot = factor(levels = target_mediators)
    )
  }
  
  acme_cap <- if (nrow(sub_df) > 0) {
    quantile(abs(sub_df$ACME), 0.90, na.rm = TRUE)
  } else {
    1e-8
  }
  acme_cap <- max(acme_cap, 1e-8)
  
  if (nrow(sub_df) > 0) {
    sub_df <- sub_df %>%
      dplyr::mutate(
        ACME_capped = pmax(pmin(ACME, acme_cap), -acme_cap)
      )
  }
  
  # add spacer rows so blank gaps appear on y-axis
  spacer_df <- tidyr::expand_grid(
    Metabolite = spacer_levels,
    Mediator_for_plot = factor(target_mediators, levels = target_mediators)
  ) %>%
    dplyr::mutate(
      ACME = NA_real_,
      ACME_lower = NA_real_,
      ACME_upper = NA_real_,
      Prop_Mediated = NA_real_,
      ACME_capped = NA_real_,
      abs_Prop_Mediated = NA_real_
    )
  
  plot_df_final <- dplyr::bind_rows(sub_df, spacer_df) %>%
    dplyr::mutate(
      Metabolite = factor(Metabolite, levels = rev(molecule_levels))
    )
  
  p <- ggplot2::ggplot(plot_df_final, ggplot2::aes(x = ACME, y = Metabolite)) +
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed", color = "grey50", linewidth = 0.5
    ) +
    ggplot2::geom_errorbarh(
      data = dplyr::filter(plot_df_final, !is.na(ACME)),
      ggplot2::aes(xmin = ACME_lower, xmax = ACME_upper),
      height = 0, linewidth = 0.5, color = "grey40", na.rm = TRUE
    ) +
    ggplot2::geom_point(
      data = dplyr::filter(plot_df_final, !is.na(ACME)),
      ggplot2::aes(size = abs_Prop_Mediated, fill = ACME_capped),
      shape = 21, color = "black",
      stroke = 0.25, alpha = 0.9, na.rm = TRUE
    ) +
    ggplot2::facet_wrap(
      ~ Mediator_for_plot,
      nrow = 1, scales = "free_x",
      strip.position = "bottom", drop = FALSE
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#2F3FD5",
      mid = "white",
      high = "#C58A45",
      midpoint = 0,
      limits = c(-acme_cap, acme_cap),
      oob = scales::squish,
      name = "ACME"
    ) +
    ggplot2::scale_size_continuous(
      name = "|Prop. mediated|",
      range = c(2.5, 10),
      breaks = scales::pretty_breaks(n = 4)
    ) +
    ggplot2::scale_y_discrete(
      drop = FALSE,
      labels = function(x) ifelse(grepl("^spacer__", x), "", x)
    ) +
    ggplot2::labs(
      title = plot_title,
      subtitle = "All molecules listed; only stable FDR-significant hits shown",
      x = "ACME (95% CI)",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.6),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 8),
      strip.placement = "outside",
      strip.background = ggplot2::element_rect(fill = "grey95", color = "black", linewidth = 0.5),
      strip.text = ggplot2::element_text(face = "bold", size = 11),
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5)
    )
  
  print(p)
  
  ggplot2::ggsave(
    filename = file_name,
    plot = p,
    width = 15,
    height = max(6, 0.22 * length(molecule_levels)),
    dpi = 300,
    bg = "white"
  )
  
  return(p)
}

# ------------------------------------------------------------------------------
# MAKE QC-FILTERED BUBBLE PLOTS USING FULL LISTS
# ------------------------------------------------------------------------------

p_hdl_qc <- make_bubble_plot(
  df = plot_df_qc,
  molecule_vec = hdl_molecules_all,
  plot_title = "HDL mediation overview",
  file_name = "Bubble_Heatmap_HDL_Mediation_QCfiltered.png",
  family_type = "HDL"
)

p_ldl_idl_qc <- make_bubble_plot(
  df = plot_df_qc,
  molecule_vec = ldl_idl_molecules_all,
  plot_title = "LDL and IDL mediation overview",
  file_name = "Bubble_Heatmap_LDL_IDL_Mediation_QCfiltered.png",
  family_type = "LDL_IDL"
)

p_vldl_qc <- make_bubble_plot(
  df = plot_df_qc,
  molecule_vec = vldl_molecules_all,
  plot_title = "VLDL mediation overview",
  file_name = "Bubble_Heatmap_VLDL_Mediation_QCfiltered.png",
  family_type = "VLDL"
)

cat("\nALL HDL molecules listed on plot:\n")
print(hdl_molecules_all, quote = FALSE)

cat("\nALL LDL + IDL molecules listed on plot:\n")
print(ldl_idl_molecules_all, quote = FALSE)

cat("\nALL VLDL molecules listed on plot:\n")
print(vldl_molecules_all, quote = FALSE)

write.csv(plot_df_qc, "Mediation_Bubble_Input_QCfiltered.csv", row.names = FALSE)



# =========================================================
# PLOT SUBCLASS MODEL RESULTS
# mean +/- SE for each subclass within each lipid panel
# =========================================================

subclass_plot_df <- comp_long %>%
  group_by(lipid, family, subclass) %>%
  summarise(
    mean_pct = mean(pct, na.rm = TRUE),
    sd_pct   = sd(pct, na.rm = TRUE),
    n        = sum(!is.na(pct)),
    se_pct   = sd_pct / sqrt(n),
    .groups  = "drop"
  ) %>%
  mutate(
    subclass = factor(subclass, levels = subclass_order),
    family   = factor(family, levels = c("VLDL", "IDL/LDL", "HDL")),
    lipid    = factor(lipid, levels = c("TG", "CE", "FC", "PL"))
  )

p_subclass_stats <- ggplot(subclass_plot_df,
                           aes(x = subclass, y = mean_pct, fill = subclass)) +
  geom_col(width = 0.72, color = "black", alpha = 0.9) +
  geom_errorbar(aes(ymin = mean_pct - se_pct, ymax = mean_pct + se_pct),
                width = 0.2, linewidth = 0.5) +
  facet_grid(lipid ~ family, scales = "free_x", space = "free_x", switch = "y") +
  scale_fill_manual(values = subclass_colors, drop = FALSE) +
  scale_y_continuous(
    position = "right",
    limits = c(0, 100),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Lipid composition of lipoprotein subclasses",
    x = NULL,
    y = "%"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 18, face = "bold"),
    strip.background = element_rect(fill = "white", colour = "black"),
    strip.text = element_text(face = "bold", size = 20),
    strip.placement = "outside",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                               face = "bold", size = 15),
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0)
  )

p_subclass_stats

ggsave("Lipoprotein_Lipid_Composition_SubclassModel_Mean_SE.png",
       p_subclass_stats, width = 7, height = 12, dpi = 500)

# =========================================================
# =========================================================
# ------------------------------------------------------------------------------
# FILTER ONLY THE DROPPED-BUT-SIGNIFICANT HITS
# specifically:
#   - FDR significant
#   - NOT in the stable plot
#   - dropped because total effect is near zero and/or proportion mediated is extreme
# ------------------------------------------------------------------------------

plot_df_dropped_sig <- med_plot_df %>%
  dplyr::mutate(
    Mediator_for_plot = ifelse(
      !is.na(Inflammation_pretty) & Inflammation_pretty != "",
      Inflammation_pretty, Inflammation
    )
  ) %>%
  dplyr::left_join(
    qc_sign_df %>%
      dplyr::select(
        Inflammation, Inflammation_pretty, Metabolite,
        QC_class, total_near_zero, prop_extreme
      ),
    by = c("Inflammation", "Inflammation_pretty", "Metabolite")
  ) %>%
  dplyr::filter(Mediator_for_plot %in% target_mediators) %>%
  dplyr::filter(!is.na(ACME_p_FDR), ACME_p_FDR < 0.05) %>%
  dplyr::filter(
    total_near_zero | prop_extreme
  ) %>%
  dplyr::filter(
    !is.na(ACME), !is.na(ACME_lower), !is.na(ACME_upper),
    !is.na(Prop_Mediated), !is.na(Metabolite)
  ) %>%
  dplyr::mutate(
    abs_ACME = abs(ACME),
    abs_Prop_Mediated = abs(Prop_Mediated),
    Mediator_for_plot = factor(Mediator_for_plot, levels = target_mediators),
    Drop_reason = dplyr::case_when(
      total_near_zero & prop_extreme ~ "Near-zero total effect + large proportion mediated",
      total_near_zero ~ "Near-zero total effect",
      prop_extreme ~ "Large proportion mediated",
      TRUE ~ "Other"
    )
  )

if (nrow(plot_df_dropped_sig) == 0) {
  stop("No FDR-significant dropped hits found for near-zero total effect / extreme proportion mediated.")
}

# ------------------------------------------------------------------------------
# OPTIONAL: save table of dropped significant hits
# ------------------------------------------------------------------------------
write.csv(
  plot_df_dropped_sig,
  "Mediation_Dropped_But_Significant_Hits.csv",
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# PLOT FUNCTION FOR DROPPED SIGNIFICANT HITS
# same style as your bubble plot, but subtitle reflects that these were excluded
# ------------------------------------------------------------------------------

make_bubble_plot_dropped <- function(df, molecule_vec, plot_title, file_name,
                                     family_type = c("HDL", "VLDL", "LDL_IDL")) {
  
  family_type <- match.arg(family_type)
  molecule_levels <- make_grouped_levels(molecule_vec, family_type = family_type)
  spacer_levels <- molecule_levels[stringr::str_detect(molecule_levels, "^spacer__")]
  
  sub_df <- df %>%
    dplyr::filter(Metabolite %in% molecule_vec) %>%
    dplyr::filter(!is.na(ACME), !is.na(ACME_lower), !is.na(ACME_upper)) %>%
    dplyr::mutate(
      Metabolite = as.character(Metabolite),
      Mediator_for_plot = factor(Mediator_for_plot, levels = target_mediators),
      abs_ACME = abs(ACME),
      abs_Prop_Mediated = abs(Prop_Mediated)
    )
  
  if (nrow(sub_df) == 0) {
    message(paste("No dropped significant hits available for:", plot_title))
    sub_df <- tibble::tibble(
      ACME = numeric(0),
      ACME_lower = numeric(0),
      ACME_upper = numeric(0),
      Prop_Mediated = numeric(0),
      ACME_capped = numeric(0),
      abs_Prop_Mediated = numeric(0),
      Metabolite = character(0),
      Mediator_for_plot = factor(levels = target_mediators)
    )
  }
  
  acme_cap <- if (nrow(sub_df) > 0) {
    stats::quantile(abs(sub_df$ACME), 0.90, na.rm = TRUE)
  } else {
    1e-8
  }
  acme_cap <- max(acme_cap, 1e-8)
  
  if (nrow(sub_df) > 0) {
    sub_df <- sub_df %>%
      dplyr::mutate(
        ACME_capped = pmax(pmin(ACME, acme_cap), -acme_cap)
      )
  }
  
  spacer_df <- tidyr::expand_grid(
    Metabolite = spacer_levels,
    Mediator_for_plot = factor(target_mediators, levels = target_mediators)
  ) %>%
    dplyr::mutate(
      ACME = NA_real_,
      ACME_lower = NA_real_,
      ACME_upper = NA_real_,
      Prop_Mediated = NA_real_,
      ACME_capped = NA_real_,
      abs_Prop_Mediated = NA_real_
    )
  
  plot_df_final <- dplyr::bind_rows(sub_df, spacer_df) %>%
    dplyr::mutate(
      Metabolite = factor(Metabolite, levels = rev(molecule_levels))
    )
  
  p <- ggplot2::ggplot(plot_df_final, ggplot2::aes(x = ACME, y = Metabolite)) +
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey50",
      linewidth = 0.5
    ) +
    ggplot2::geom_errorbarh(
      data = dplyr::filter(plot_df_final, !is.na(ACME)),
      ggplot2::aes(xmin = ACME_lower, xmax = ACME_upper),
      width = 0,
      linewidth = 0.5,
      color = "grey40",
      na.rm = TRUE
    ) +
    ggplot2::geom_point(
      data = dplyr::filter(plot_df_final, !is.na(ACME)),
      ggplot2::aes(size = abs_Prop_Mediated, fill = ACME_capped),
      shape = 21,
      color = "black",
      stroke = 0.25,
      alpha = 0.9,
      na.rm = TRUE
    ) +
    ggplot2::facet_wrap(
      ~ Mediator_for_plot,
      nrow = 1,
      scales = "free_x",
      strip.position = "bottom",
      drop = FALSE
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#2F3FD5",
      mid = "white",
      high = "#C58A45",
      midpoint = 0,
      limits = c(-acme_cap, acme_cap),
      oob = scales::squish,
      name = "ACME"
    ) +
    ggplot2::scale_size_continuous(
      name = "|Prop. mediated|",
      range = c(2.5, 10),
      breaks = scales::pretty_breaks(n = 4)
    ) +
    ggplot2::scale_y_discrete(
      drop = FALSE,
      labels = function(x) ifelse(grepl("^spacer__", x), "", x)) +
    ggplot2::labs(
      title = plot_title,
      subtitle = "FDR-significant hits excluded from the stable plot because total effect was near zero and/or proportion mediated was extreme",
      x = "ACME (95% CI)",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.6),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 8),
      strip.placement = "outside",
      strip.background = ggplot2::element_rect(fill = "grey95", color = "black", linewidth = 0.5),
      strip.text = ggplot2::element_text(face = "bold", size = 11),
      legend.position = "bottom",
      legend.box = "horizontal",
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5)
    )
  
  print(p)
  
  ggplot2::ggsave(
    filename = file_name,
    plot = p,
    width = 15,
    height = max(6, 0.22 * length(molecule_levels)),
    dpi = 300,
    bg = "white"
  )
  
  return(p)
}
# ------------------------------------------------------------------------------
# MAKE BUBBLE PLOTS FOR THE DROPPED-BUT-SIGNIFICANT HITS
# ------------------------------------------------------------------------------

p_hdl_qc <- make_bubble_plot(
  df = plot_df_qc,
  molecule_vec = hdl_molecules_all,
  plot_title = "HDL mediation overview",
  file_name = "Bubble_Heatmap_HDL_Mediation_QCfiltered.png",
  family_type = "HDL"
)

p_ldl_idl_qc <- make_bubble_plot(
  df = plot_df_qc,
  molecule_vec = ldl_idl_molecules_all,
  plot_title = "LDL and IDL mediation overview",
  file_name = "Bubble_Heatmap_LDL_IDL_Mediation_QCfiltered.png",
  family_type = "LDL_IDL"
)

p_vldl_qc <- make_bubble_plot(
  df = plot_df_qc,
  molecule_vec = vldl_molecules_all,
  plot_title = "VLDL mediation overview",
  file_name = "Bubble_Heatmap_VLDL_Mediation_QCfiltered.png",
  family_type = "VLDL"
)

p_hdl_dropped <- make_bubble_plot_dropped(
  df = plot_df_dropped_sig,
  molecule_vec = hdl_molecules_all,
  plot_title = "HDL mediation overview: dropped but FDR-significant hits",
  file_name = "Bubble_Heatmap_HDL_Mediation_DroppedButSignificant.png",
  family_type = "HDL"
)

p_ldl_idl_dropped <- make_bubble_plot_dropped(
  df = plot_df_dropped_sig,
  molecule_vec = ldl_idl_molecules_all,
  plot_title = "LDL and IDL mediation overview: dropped but FDR-significant hits",
  file_name = "Bubble_Heatmap_LDL_IDL_Mediation_DroppedButSignificant.png",
  family_type = "LDL_IDL"
)

p_vldl_dropped <- make_bubble_plot_dropped(
  df = plot_df_dropped_sig,
  molecule_vec = vldl_molecules_all,
  plot_title = "VLDL mediation overview: dropped but FDR-significant hits",
  file_name = "Bubble_Heatmap_VLDL_Mediation_DroppedButSignificant.png",
  family_type = "VLDL"
)
# =========================================================
# =========================================================
# =========================================================
# =========================================================
# =========================================================
# =========================================================
# =========================================================
# =========================================================
# =========================================================
# =========================================================
# --------------------------------------------------
# --------------------------------------------------
# Clean volcano: highlight key molecules + top VLDLs + Rural HDL hits
# --------------------------------------------------

key_molecules_raw <- c("S_HDL_TG", "M_LDL_TG", "S_LDL_TG")

plot_df_clean <- volcano_df %>%
  mutate(
    Lipoprotein = case_when(
      str_detect(Full_Class, "VLDL") ~ "VLDL",
      str_detect(Full_Class, "LDL")  ~ "LDL",
      str_detect(Full_Class, "HDL")  ~ "HDL",
      TRUE ~ "Other"
    ),
    
    SubClass = case_when(
      str_detect(Full_Class, "^Extra Extra Large_") ~ "XXL",
      str_detect(Full_Class, "^Extra Large_")       ~ "XL",
      str_detect(Full_Class, "^Large_")             ~ "L",
      str_detect(Full_Class, "^Medium_")            ~ "M",
      str_detect(Full_Class, "^Small_")             ~ "S",
      str_detect(Full_Class, "^Extra Small_")       ~ "XS",
      str_detect(Full_Class, "^Whole_")             ~ "Whole",
      str_detect(Full_Class, "^Field_")             ~ "Field",
      Full_Class %in% c("ApoA1", "ApoB")            ~ Full_Class,
      TRUE ~ NA_character_
    ),
    
    Particle_short = case_when(
      str_detect(Full_Class, "Triglycerides")      ~ "TG",
      str_detect(Full_Class, "Cholesterol Ester")  ~ "CE",
      str_detect(Full_Class, "Free Cholesterol")   ~ "FC",
      str_detect(Full_Class, "Phospholipids")      ~ "PL",
      str_detect(Full_Class, "Cholesterol")        ~ "C",
      str_detect(Full_Class, "Total Lipids")       ~ "L",
      str_detect(Full_Class, "No. of Particles")   ~ "P",
      TRUE ~ NA_character_
    ),
    
    Compact_Label = case_when(
      !is.na(SubClass) & !is.na(Lipoprotein) & !is.na(Particle_short) ~
        paste(SubClass, Lipoprotein, Particle_short, sep = "_"),
      TRUE ~ NA_character_
    ) ) %>%
  filter(Lipoprotein %in% c("VLDL", "LDL", "HDL")) %>%
  mutate(  Is_key_molecule = Compact_Label %in% key_molecules_raw  )

# --------------------------------------------------
# Top VLDLs
# --------------------------------------------------
top_vldl_labels <- plot_df_clean %>%
  filter( Lipoprotein == "VLDL", Sig_corrected,
    !SubClass %in% c("Whole", "Field", "ApoA1", "ApoB")) %>%
  arrange(p_adj, p_value) %>% slice_head(n = 4) %>%
  pull(Compact_Label)

# --------------------------------------------------
# Rural-side HDL subclasses
# --------------------------------------------------
top_hdl_rural_labels <- plot_df_clean %>%
  filter( Lipoprotein == "HDL",
    Sig_corrected, coef > 0,
    !SubClass %in% c("Whole", "Field", "ApoA1", "ApoB")  ) %>%
  arrange(p_adj, desc(NegLogP), desc(coef)) %>% slice_head(n = 7) %>%
  pull(Compact_Label)
# --------------------------------------------------
# Final label set
# --------------------------------------------------
label_df_clean <- plot_df_clean %>%
  filter(Is_key_molecule |
      Compact_Label %in% top_vldl_labels |
      Compact_Label %in% top_hdl_rural_labels |
      (Lipoprotein == "LDL" & coef < 0 & Sig_corrected) ) %>%
  filter( !is.na(Compact_Label),
    # Exclude whole/field measures generally,
    # but always retain significant negative-side LDL triangles
    !SubClass %in% c("Whole", "Field", "ApoA1", "ApoB") |
      (Lipoprotein == "LDL" & coef < 0 & Sig_corrected)  )

# --------------------------------------------------
# Plot
# --------------------------------------------------
clean_volcano <- ggplot( plot_df_clean,
  aes(x = coef, y = NegLogP)) +
  geom_point(data = plot_df_clean %>% filter(!Sig_corrected), aes(shape = Lipoprotein),
    color = "gray75", size = 2.8, alpha = 0.55, stroke = 0.5 ) +
  
  geom_point( data = plot_df_clean %>% filter(Sig_corrected) %>%
      anti_join(label_df_clean, by = "Full_Class"),
    aes(color = Beta_direction, shape = Lipoprotein),
    size = 3.5, alpha = 0.9, stroke = 0.7 ) +
  
  geom_point( data = label_df_clean,
    aes(color = Beta_direction, shape = Lipoprotein),
    size = 5, alpha = 1, stroke = 1.1 ) +
  
  ggrepel::geom_text_repel( data = label_df_clean,
    aes(label = Compact_Label),
    color = "black", size = 4,
    fontface = "bold", box.padding = 0.45,
    point.padding = 0.35, min.segment.length = 0,
    max.overlaps = Inf ) +
  
  geom_vline( xintercept = 0, linetype = "solid",
    color = "black", linewidth = 0.5 ) +
  
  geom_hline( yintercept = -log10(raw_cutoff),
    linetype = "dashed", color = "blue", linewidth = 0.7) +
  
  {
    if (!is.na(corrected_raw_cutoff)) {
      geom_hline( yintercept = -log10(corrected_raw_cutoff),
        linetype = "dotted", color = "blue", linewidth = 0.7  )
    }
  } +
  
  annotate( "text",
    x = 0, y = -log10(raw_cutoff) + 0.18,
    label = "Raw p = 0.05", color = "blue", size = 3 ) +
  
  {
    if (!is.na(corrected_raw_cutoff)) {
      annotate("text",
        x = 0, y = -log10(corrected_raw_cutoff) + 0.18,
        label = corrected_label, color = "blue",
        size = 3  )
    }
  } +
  
  scale_color_manual(values = LIFESTYLE_DIRECTION_COLORS,
    breaks = c("Urban", "Rural"),
    name = "Higher in:" ) +
  
  scale_shape_manual( values = c(
      "VLDL" = 10, "LDL"  = 17,  "HDL"  = 19 ),
    name = "Lipoprotein") +
  
  labs(title = "Lifestyle-associated lipoprotein remodeling",
    x = "Beta coefficient", y = expression(-log[10](raw~p-value))) +
  
  theme_minimal(base_size = 13) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    legend.position = "top",
    legend.box = "vertical",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 13),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(face = "bold"))

clean_volcano

ggsave( "Clean_volcano_key_lipoproteins_plus_rural_HDL.png",
  plot = clean_volcano, width = 6, height = 8, dpi = 500)
