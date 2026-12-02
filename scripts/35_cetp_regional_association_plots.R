#!/usr/bin/env Rscript

# Regional association plots for traits with at least one CETP-region SNP
# passing the trait-specific Bonferroni threshold. This script reads the
# existing GEMMA association files and never modifies them.

options(stringsAsFactors = FALSE)
.root_env <- Sys.getenv("JULY_2026_PIPELINE_ROOT", unset = "")
.file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (nzchar(.root_env)) normalizePath(.root_env, mustWork = TRUE) else normalizePath(file.path(dirname(sub("^--file=", "", .file_arg[1])), ".."), mustWork = TRUE)
source(file.path(root, "R", "figure_theme.R"))

required_packages <- c("ggplot2", "ggrepel", "scales")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Missing required R package(s): ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

input_root <- file.path(root, "results", "CEPTresults")
output_root <- file.path(input_root, "region_bonferroni_summary")
figure_dir <- file.path(output_root, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Build confirmation:
# Coordinate-and-allele checks against the NCBI Variation Service showed that
# the coordinate embedded in each rs identifier maps to NC_000016.9
# (GRCh37.p13/hg19). The ps column contains the corresponding GRCh38 position,
# so hg19 plotting coordinates are parsed from rs rather than taken from ps.
cetp <- data.frame(
  gene = "CETP",
  genome_build = "GRCh37.p13 / hg19",
  assembly_accession = "GCF_000001405.25",
  chromosome = 16L,
  start = 56995862,
  end = 57017757,
  annotation_source = "NCBI Gene ID 1071, RefSeq GRCh37.p13 annotation",
  annotation_url = "https://www.ncbi.nlm.nih.gov/gene/1071",
  build_evidence = paste0(
    "NCBI dbSNP/SPDI validation: coordinate-style rs IDs map to ",
    "NC_000016.9 (GRCh37); ps maps to NC_000016.10 (GRCh38)"
  ),
  stringsAsFactors = FALSE
)

association_files <- Sys.glob(file.path(input_root, "*", "*_LMM.assoc.txt"))
if (!length(association_files)) {
  stop("No association files found under ", input_root, call. = FALSE)
}

required_columns <- c("chr", "rs", "p_wald")
warnings <- character()
trait_summaries <- list()
significant_rows <- list()
plots_created <- character()

timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
log_lines <- c(
  "CETP regional association plot run",
  paste("Run time:", timestamp),
  paste("Input directory:", normalizePath(input_root)),
  paste("Output directory:", normalizePath(output_root, mustWork = FALSE)),
  "",
  "Genome-build confirmation",
  paste("Plotting build: GRCh37.p13 / hg19"),
  paste("Build evidence:", cetp$build_evidence),
  paste("Annotation source:", cetp$annotation_source),
  paste("Annotation URL:", cetp$annotation_url),
  paste("Assembly accession:", cetp$assembly_accession),
  paste("Chromosome:", cetp$chromosome),
  paste("CETP start:", cetp$start),
  paste("CETP end:", cetp$end),
  ""
)

safe_filename <- function(x) {
  x <- gsub("[/\\\\]", "_", x)
  x <- gsub("[^A-Za-z0-9._-]", "_", x)
  x
}

parse_hg19_position <- function(rs) {
  valid_id <- grepl("^16:[0-9]+$", rs)
  position <- rep(NA_real_, length(rs))
  position[valid_id] <- suppressWarnings(
    as.numeric(sub("^16:", "", rs[valid_id]))
  )
  position
}

find_neighbor_indices <- function(significant_index, n_rows, flank = 10L) {
  unique(unlist(lapply(significant_index, function(i) {
    seq.int(max(1L, i - flank), min(n_rows, i + flank))
  })))
}

for (association_file in association_files) {
  trait <- basename(dirname(association_file))
  dat <- tryCatch(
    utils::read.delim(association_file, check.names = FALSE),
    error = function(e) {
      warnings <<- c(
        warnings,
        paste0(trait, ": association file could not be read: ", conditionMessage(e))
      )
      NULL
    }
  )
  if (is.null(dat)) next

  absent <- setdiff(required_columns, names(dat))
  if (length(absent)) {
    warnings <- c(
      warnings,
      paste0(trait, ": missing required column(s): ", paste(absent, collapse = ", "))
    )
    next
  }

  dat$position_hg19 <- parse_hg19_position(dat$rs)
  valid <- is.finite(dat$p_wald) &
    dat$p_wald > 0 &
    dat$p_wald <= 1 &
    is.finite(dat$position_hg19)
  n_valid <- sum(valid)
  if (!n_valid) {
    warnings <- c(
      warnings,
      paste0(trait, ": no valid p_wald/hg19 coordinate-style rs rows")
    )
    next
  }

  dat <- dat[valid, , drop = FALSE]
  dat <- dat[order(dat$position_hg19, dat$rs), , drop = FALSE]
  rownames(dat) <- NULL

  threshold <- 0.05 / nrow(dat)
  dat$is_significant <- dat$p_wald <= threshold
  n_significant <- sum(dat$is_significant)

  trait_summaries[[length(trait_summaries) + 1L]] <- data.frame(
    trait = trait,
    association_file = association_file,
    valid_snps = nrow(dat),
    bonferroni_threshold = threshold,
    minus_log10_threshold = -log10(threshold),
    minimum_p_wald = min(dat$p_wald),
    significant_snps = n_significant,
    plot_created = n_significant > 0,
    stringsAsFactors = FALSE
  )

  if (!n_significant) next

  sig_index <- which(dat$is_significant)
  neighbor_index <- find_neighbor_indices(sig_index, nrow(dat), flank = 10L)
  neighbor_index <- setdiff(neighbor_index, sig_index)

  dat$point_class <- "Ordinary SNP"
  dat$point_class[neighbor_index] <- "Neighbor of significant SNP"
  dat$point_class[sig_index] <- "Significant SNP"
  dat$minus_log10_p <- -log10(dat$p_wald)
  dat$position_mb <- dat$position_hg19 / 1e6

  label_index <- sig_index[order(dat$p_wald[sig_index])]
  label_index <- head(label_index, 8L)
  label_dat <- dat[label_index, , drop = FALSE]

  sig_out <- dat[sig_index, , drop = FALSE]
  sig_out$trait <- trait
  sig_out$valid_snps_for_trait <- nrow(dat)
  sig_out$bonferroni_threshold <- threshold
  significant_rows[[length(significant_rows) + 1L]] <- sig_out

  ordinary <- dat[dat$point_class == "Ordinary SNP", , drop = FALSE]
  neighbors <- dat[dat$point_class == "Neighbor of significant SNP", , drop = FALSE]
  significant <- dat[dat$point_class == "Significant SNP", , drop = FALSE]

  y_threshold <- -log10(threshold)
  y_max <- max(c(dat$minus_log10_p, y_threshold), na.rm = TRUE)
  y_padding <- max(0.8, y_max * 0.10)
  gene_label_y <- y_max + y_padding * 0.35

  plot_object <- ggplot2::ggplot() +
    ggplot2::annotate(
      "rect",
      xmin = cetp$start / 1e6,
      xmax = cetp$end / 1e6,
      ymin = -Inf,
      ymax = Inf,
      fill = "#8D7A5B",
      alpha = 0.14
    ) +
    ggplot2::geom_point(
      data = ordinary,
      ggplot2::aes(x = position_mb, y = minus_log10_p),
      color = "#C8C8C8",
      size = 0.65,
      alpha = 0.72
    ) +
    ggplot2::geom_point(
      data = neighbors,
      ggplot2::aes(x = position_mb, y = minus_log10_p),
      color = "#D9B982",
      size = 1.15,
      alpha = 0.90
    ) +
    ggplot2::geom_point(
      data = significant,
      ggplot2::aes(x = position_mb, y = minus_log10_p),
      color = "#A66A35",
      size = 1.95,
      alpha = 1
    ) +
    ggplot2::geom_hline(
      yintercept = y_threshold,
      linetype = "dashed",
      linewidth = 0.65,
      color = "#704A2B"
    ) +
    ggplot2::annotate(
      "text",
      x = mean(c(cetp$start, cetp$end)) / 1e6,
      y = gene_label_y,
      label = "CETP",
      size = 3.2,
      fontface = "bold",
      color = "#5B4A34"
    ) +
    ggrepel::geom_text_repel(
      data = label_dat,
      ggplot2::aes(x = position_mb, y = minus_log10_p, label = rs),
      size = 3.0,
      color = "#59381F",
      box.padding = 0.40,
      point.padding = 0.25,
      min.segment.length = 0,
      segment.color = "#8C735B",
      segment.size = 0.35,
      max.overlaps = Inf,
      seed = 429358
    ) +
    ggplot2::scale_x_continuous(
      breaks = scales::breaks_pretty(n = 7),
      labels = scales::label_number(accuracy = 0.1)
    ) +
    ggplot2::coord_cartesian(
      ylim = c(0, y_max + y_padding),
      clip = "off"
    ) +
    ggplot2::labs(
      title = trait,
      subtitle = paste0(
        "Regional association at CETP | ",
        nrow(dat), " valid SNPs | Bonferroni P = ",
        format(threshold, scientific = TRUE, digits = 3)
      ),
      x = "Chromosome 16 position (Mb)",
      y = expression(-log[10](italic(P)[Wald])),
      caption = paste0(
        "Sand-brown: regionally significant SNPs; dune-tan: 10 direct upstream ",
        "and 10 direct downstream neighbors. Coordinates and CETP band: ",
        "GRCh37.p13/hg19."
      )
    ) +
    theme_publication(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 15),
      plot.subtitle = ggplot2::element_text(size = 10.5, color = "#4A4A4A"),
      plot.caption = ggplot2::element_text(
        size = 8.5,
        color = "#555555",
        hjust = 0,
        margin = ggplot2::margin(t = 8)
      ),
      axis.title = ggplot2::element_text(face = "bold"),
      axis.text = ggplot2::element_text(color = "#303030"),
      axis.line = ggplot2::element_line(linewidth = 0.45, color = "#303030"),
      axis.ticks = ggplot2::element_line(linewidth = 0.35, color = "#303030"),
      panel.grid.major.y = ggplot2::element_line(
        color = "#E6E6E6",
        linewidth = 0.30
      ),
      panel.grid.minor = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(10, 16, 10, 10)
    )

  file_stem <- paste0(
    "cetp_regional_association_",
    safe_filename(trait)
  )
  png_file <- file.path(figure_dir, paste0(file_stem, ".png"))
  pdf_file <- file.path(figure_dir, paste0(file_stem, ".pdf"))

  ggplot2::ggsave(
    png_file,
    plot_object,
    width = 10,
    height = 6.5,
    units = "in",
    dpi = 320,
    bg = "white"
  )
  ggplot2::ggsave(
    pdf_file,
    plot_object,
    width = 10,
    height = 6.5,
    units = "in",
    device = grDevices::cairo_pdf,
    bg = "white"
  )

  plots_created <- c(plots_created, trait)
  log_lines <- c(
    log_lines,
    paste0(
      trait, ": valid SNPs=", nrow(dat),
      "; threshold=", format(threshold, scientific = TRUE, digits = 8),
      "; significant SNPs=", n_significant,
      "; labeled SNPs=", nrow(label_dat),
      "; highlighted unique neighbors=", length(neighbor_index)
    )
  )
}

trait_summary <- do.call(rbind, trait_summaries)
trait_summary <- trait_summary[order(
  !trait_summary$plot_created,
  trait_summary$minimum_p_wald,
  trait_summary$trait
), , drop = FALSE]

utils::write.csv(
  trait_summary,
  file.path(output_root, "cetp_region_plot_trait_summary.csv"),
  row.names = FALSE,
  na = ""
)
utils::write.csv(
  cetp,
  file.path(output_root, "cetp_gene_annotation_hg19.csv"),
  row.names = FALSE,
  na = ""
)

if (length(significant_rows)) {
  all_significant <- do.call(rbind, significant_rows)
  all_significant <- all_significant[order(
    all_significant$trait,
    all_significant$p_wald
  ), , drop = FALSE]
  utils::write.csv(
    all_significant,
    file.path(output_root, "cetp_region_significant_snps_plotted.csv"),
    row.names = FALSE,
    na = ""
  )
}

expected_png <- file.path(
  figure_dir,
  paste0(
    "cetp_regional_association_",
    vapply(plots_created, safe_filename, character(1)),
    ".png"
  )
)
expected_pdf <- sub("[.]png$", ".pdf", expected_png)
missing_outputs <- c(
  expected_png[!file.exists(expected_png)],
  expected_pdf[!file.exists(expected_pdf)]
)
if (length(missing_outputs)) {
  warnings <- c(
    warnings,
    paste("Missing expected plot output:", missing_outputs)
  )
}

log_lines <- c(
  log_lines,
  "",
  "Validation summary",
  paste("Association files inspected:", length(association_files)),
  paste("Traits with regional Bonferroni hits:", length(plots_created)),
  paste("PNG plots created:", sum(file.exists(expected_png))),
  paste("PDF plots created:", sum(file.exists(expected_pdf))),
  paste("Validation warnings:", length(warnings))
)
if (length(warnings)) {
  log_lines <- c(log_lines, paste0("WARNING: ", warnings))
} else {
  log_lines <- c(log_lines, "No validation warnings.")
}

writeLines(
  log_lines,
  file.path(output_root, "cetp_regional_association_plots.log")
)

cat(paste(log_lines, collapse = "\n"), "\n")
