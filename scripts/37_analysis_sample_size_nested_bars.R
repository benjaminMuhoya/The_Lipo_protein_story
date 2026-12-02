#!/usr/bin/env Rscript

# Participant-count flow for the manuscript/reporting figure.
# Counts are derived from the same raw, processed, and saved model-result files
# used by the analysis pipeline. DNA counts are supplied externally and fixed.

suppressPackageStartupMessages(library(ggplot2))

root <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = getwd())
if (!file.exists(file.path(root, "R", "project_helpers.R"))) {
  stop("Run this script from the JULY_2026_unified_pipeline project root.", call. = FALSE)
}
source(file.path(root, "R", "palettes_and_labels.R"))

raw_path <- file.path(root, "data", "raw", "RAW_Data_for_NMR_ANALYSIS.csv")
processed_path <- file.path(root, "data", "processed", "nmr_analysis_log10_scaled_iqr_filtered.rds")
volcano_path <- file.path(
  root, "results", "lifestyle_volcano", "model_results",
  "lifestyle_volcano_hc3_spline_age_sex_bonferroni.csv"
)

required <- c(raw_path, processed_path, volcano_path)
missing_files <- required[!file.exists(required)]
if (length(missing_files)) {
  stop("Missing required files: ", paste(missing_files, collapse = ", "), call. = FALSE)
}

raw <- utils::read.csv(raw_path, check.names = FALSE, stringsAsFactors = FALSE)
processed <- readRDS(processed_path)
volcano <- utils::read.csv(volcano_path, check.names = FALSE, stringsAsFactors = FALSE)

original_levels <- c("Pastoralist", "PeriUrban", "Urban")
complete_counts <- table(factor(raw$MW_scores_lifestyle, levels = original_levels))

# The volcano also contains field lipids and clinical ApoA1/ApoB measurements.
# They are not Nightingale NMR metabolites and must not define the NMR bar.
nmr_eligible <- !grepl("field", volcano$Full_Class, ignore.case = TRUE) &
  !grepl("^ApoA1$|^ApoB$", volcano$Full_Class, ignore.case = TRUE)
max_n <- max(volcano$N[nmr_eligible], na.rm = TRUE)
max_rows <- volcano[nmr_eligible & is.finite(volcano$N) & volcano$N == max_n, , drop = FALSE]
if (!nrow(max_rows)) stop("Could not identify the maximum-N volcano result.", call. = FALSE)

# All maximum-N rows must imply one binary split; this prevents silent ambiguity
# if the volcano result table changes in a later pipeline run.
nmr_splits <- unique(max_rows[, c("n_Rural", "n_Urban")])
if (nrow(nmr_splits) != 1L || sum(nmr_splits[1, ]) != max_n) {
  stop("Maximum-N volcano rows do not have one consistent Rural/Urban split.", call. = FALSE)
}

# The QC'd complete cases are the maximum complete-case pool entering the
# bootstrap analysis. In the authoritative volcano results this is the unique
# maximum-N field-lipid model, with the same binary split used by the bootstrap.
qc_max_n <- max(volcano$N, na.rm = TRUE)
qc_rows <- unique(volcano[volcano$N == qc_max_n, c("N", "n_Rural", "n_Urban")])
if (nrow(qc_rows) != 1L || qc_rows$n_Rural + qc_rows$n_Urban != qc_rows$N) {
  stop("Could not resolve one consistent QC complete-case Rural/Urban split.", call. = FALSE)
}

counts <- rbind(
  data.frame(
    Stage = "All Participants",
    Group = c("Pastoralist", "Peri-urban", "Urban"),
    N = as.integer(complete_counts),
    Source = basename(raw_path)
  ),
  data.frame(
    Stage = "QC'd Complete Cases",
    Group = c("Rural", "Urban"),
    N = c(qc_rows$n_Rural, qc_rows$n_Urban),
    Source = paste0(
      basename(volcano_path), "; maximum bootstrap-complete pool N = ",
      qc_rows$N
    )
  ),
  data.frame(
    Stage = "NMR",
    Group = c("Rural", "Urban"),
    N = c(nmr_splits$n_Rural[1], nmr_splits$n_Urban[1]),
    Source = paste0(basename(volcano_path), "; maximum model N = ", max_n)
  ),
  data.frame(
    Stage = "DNA",
    Group = c("Rural", "Urban"),
    N = c(359L, 517L),
    Source = "Hard-coded classified PCA participants supplied by investigator"
  )
)

stage_order <- c("All Participants", "QC'd Complete Cases", "NMR", "DNA")
group_order <- c("Pastoralist", "Peri-urban", "Rural", "Urban")
counts$Stage <- factor(counts$Stage, levels = rev(stage_order))
counts$Group <- factor(counts$Group, levels = group_order)

# Explicit stacking order makes the original rural-origin groups appear before
# Urban in the first bar and Rural before Urban in all binary bars.
counts <- counts[order(counts$Stage, counts$Group), ]
counts$label <- format(counts$N, big.mark = ",", scientific = FALSE)
counts$label_size <- ifelse(counts$N < 200, 7, 10)
counts$x_mid <- ave(counts$N, counts$Stage, FUN = function(x) cumsum(x) - x / 2)
is_nmr_rural <- counts$Stage == "NMR" & counts$Group == "Rural"
inside_counts <- counts[!is_nmr_rural, , drop = FALSE]
nmr_rural_label <- counts[is_nmr_rural, , drop = FALSE]

totals <- aggregate(N ~ Stage, counts, sum)
totals$total_label <- paste0("N = ", format(totals$N, big.mark = ",", scientific = FALSE))

# Pastoralist and Peri-urban are the two constituents of Rural and therefore
# use dark/light variants of the established project Rural color. Binary bars
# use the exact project Rural and Urban colors used throughout the manuscript.
colors <- c(
  "Pastoralist" = "#7A4A32",
  "Peri-urban" = RURAL_COLOR,
  "Rural" = RURAL_COLOR,
  "Urban" = URBAN_COLOR
)

p <- ggplot(counts, aes(x = N, y = Stage, fill = Group)) +
  geom_col(
    width = 0.68, color = "white", linewidth = 0.8,
    position = position_stack(reverse = TRUE)
  ) +
  geom_text(
    data = inside_counts,
    color = "white", fontface = "bold", inherit.aes = FALSE,
    mapping = aes(x = x_mid, y = Stage, label = label, size = label_size)
  ) +
  geom_text(
    data = nmr_rural_label,
    aes(x = x_mid, y = Stage, label = label),
    inherit.aes = FALSE,
    nudge_y = 0.45,
    color = RURAL_COLOR, fontface = "bold", size = 8.4
  ) +
  geom_text(
    data = totals,
    aes(x = N, y = Stage, label = total_label),
    inherit.aes = FALSE, hjust = -0.12, fontface = "bold", size = 9
  ) +
  scale_fill_manual(
    values = colors,
    breaks = c("Pastoralist", "Rural", "Urban"),
    drop = FALSE
  ) +
  scale_size_identity() +
  scale_y_discrete(
    labels = c("QC'd Complete Cases" = "QC'd Complete\nCases")
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.30)),
    labels = scales::label_comma()
  ) +
  labs(x = "Number of participants", y = NULL, fill = NULL) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.text = element_text(size = 12),
    axis.text.y = element_text(
      size = 19.5, face = "bold", color = "black", lineheight = 0.95
    ),
    axis.text.x = element_text(size = 22, color = "black"),
    axis.title.x = element_text(size = 26, face = "bold"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin = margin(8, 36, 8, 8)
  )

out_dir <- file.path(root, "results", "analysis_sample_sizes")
fig_dir <- file.path(out_dir, "figures")
table_dir <- file.path(out_dir, "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

utils::write.csv(
  transform(counts, Stage = as.character(Stage), Group = as.character(Group)),
  file.path(table_dir, "analysis_sample_size_counts.csv"), row.names = FALSE
)
utils::write.csv(
  data.frame(
    selected_volcano_trait = paste(max_rows$Full_Class, collapse = "; "),
    maximum_N = max_n,
    n_Rural = nmr_splits$n_Rural[1],
    n_Urban = nmr_splits$n_Urban[1],
    selection_rule = paste(
      "Highest N among Nightingale NMR metabolites in the authoritative",
      "lifestyle-volcano model table; traits containing Field and clinical",
      "ApoA1/ApoB measurements excluded"
    )
  ),
  file.path(table_dir, "nmr_maximum_n_provenance.csv"), row.names = FALSE
)

ggsave(
  file.path(fig_dir, "analysis_sample_size_nested_horizontal_bars.png"),
  p, width = 18, height = 8.5, dpi = 600, bg = "white"
)
ggsave(
  file.path(fig_dir, "analysis_sample_size_nested_horizontal_bars.pdf"),
  p, width = 18, height = 8.5, bg = "white"
)

message("Saved sample-size figure and provenance tables under: ", out_dir)
