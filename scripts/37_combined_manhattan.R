#!/usr/bin/env Rscript

# Stitch per-chromosome GEMMA results for each trait and plot the original
# Wald p-values. Inputs are never modified. Coordinates use GRCh38/hg38 `ps`.
options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default) {
  key <- paste0("--", name, "=")
  hit <- args[startsWith(args, key)]
  if (length(hit) > 1L) stop("Repeated option: ", key, call. = FALSE)
  if (length(hit)) substring(hit, nchar(key) + 1L) else default
}
unknown <- args[!startsWith(args, "--input-dir=") &
                !startsWith(args, "--output-dir=") &
                !startsWith(args, "--expected-chromosomes=")]
if (length(unknown)) stop("Unknown option(s): ", paste(unknown, collapse = ", "), call. = FALSE)

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (nzchar(Sys.getenv("JULY_2026_PIPELINE_ROOT"))) {
  normalizePath(Sys.getenv("JULY_2026_PIPELINE_ROOT"), mustWork = TRUE)
} else {
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."), mustWork = TRUE)
}
input_dir <- normalizePath(get_arg("input-dir", file.path(Sys.getenv("HOME"), "THGP_cholesterol_GWAS", "results")), mustWork = TRUE)
output_dir <- get_arg("output-dir", file.path(root, "results", "combined_manhattan"))
expected <- as.integer(strsplit(get_arg("expected-chromosomes", paste(1:22, collapse = ",")), ",", fixed = TRUE)[[1]])
if (anyNA(expected) || anyDuplicated(expected) || !length(expected) ||
    any(!expected %in% 1:22)) stop("Expected chromosomes must be unique autosomes 1-22.", call. = FALSE)
expected <- sort(expected)

for (pkg in c("data.table", "ggplot2", "ggrepel")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg, call. = FALSE)
}
source(file.path(root, "R", "figure_theme.R"))

# NCBI Gene, RefSeq GRCh38.p14 RS_2025_08, one-based inclusive gene spans.
# APOL and SREBP are provisionally resolved to APOL1 and SREBF1.
genes <- data.table::data.table(
  gene = c("APOA1", "APOA2", "APOB", "APOL1", "CETP", "SREBF1", "PPARG", "APOE"),
  chr = c(11L, 1L, 2L, 22L, 16L, 17L, 3L, 19L),
  start = c(116835751, 161222292, 21001429, 36253133, 56961950, 17811334, 12287368, 44905796),
  end = c(116837622, 161223628, 21044073, 36267525, 56983845, 17836986, 12434344, 44909393)
)
genes[, `:=`(region_start = pmax(1, start - 15000), region_end = end + 15000)]
gene_colors <- c(APOA1 = "#0B4F9C", APOA2 = "#08519C", APOB = "#3C9DDA",
                 APOL1 = "#79C6E8", CETP = "#087F5B", SREBF1 = "#138A72",
                 PPARG = "#48A868", APOE = "#65A30D")

files <- list.files(input_dir, pattern = "_LMM\\.assoc\\.txt$", recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("No *_LMM.assoc.txt files found in ", input_dir, call. = FALSE)
trait_from_file <- function(path) {
  x <- sub("_LMM\\.assoc\\.txt$", "", basename(path))
  x <- sub("^chr(?:osome)?[0-9]+[_-]", "", x, ignore.case = TRUE, perl = TRUE)
  x <- sub("[_-]chr(?:osome)?[0-9]+$", "", x, ignore.case = TRUE, perl = TRUE)
  x
}
manifest <- data.table::data.table(file = files, trait = vapply(files, trait_from_file, character(1)))
if (any(!nzchar(manifest$trait))) stop("Could not infer a trait from an input filename.", call. = FALSE)
if (any(manifest$trait != basename(dirname(manifest$file)))) {
  stop("Trait filename and parent directory disagree in one or more inputs.", call. = FALSE)
}

# Read the first data row for a fast coverage check before any output is written.
manifest[, chr := vapply(file, function(path) {
  first <- data.table::fread(path, nrows = 1L, select = "chr", showProgress = FALSE)
  if (nrow(first) != 1L) stop("Empty association file: ", path, call. = FALSE)
  value <- suppressWarnings(as.integer(first$chr[1]))
  if (is.na(value)) stop("Invalid chromosome in ", path, call. = FALSE)
  value
}, integer(1))]
if (anyDuplicated(manifest[, .(trait, chr)])) {
  stop("More than one file for a trait/chromosome pair; resolve duplicates before stitching.", call. = FALSE)
}
file_chr <- as.integer(sub(".*_chr([0-9]+)_LMM\\.assoc\\.txt$", "\\1", basename(manifest$file)))
if (anyNA(file_chr) || any(file_chr != manifest$chr)) {
  stop("Chromosome filename and association rows disagree.", call. = FALSE)
}
manifest[, log_file := sub("_LMM\\.assoc\\.txt$", "_LMM.log.txt", file)]
if (any(!file.exists(manifest$log_file))) stop("A corresponding GEMMA log is missing.", call. = FALSE)
coverage <- manifest[, .(chromosomes = list(sort(chr))), by = trait]
missing <- coverage[, .(missing = paste(setdiff(expected, chromosomes[[1]]), collapse = ",")), by = trait]
missing <- missing[nzchar(missing)]
extra <- manifest[!chr %in% expected]
if (nrow(missing) || nrow(extra)) {
  msg <- c(if (nrow(missing)) paste(missing$trait, "missing chr", missing$missing),
           if (nrow(extra)) paste(extra$trait, "unexpected chr", extra$chr))
  stop("Chromosome coverage incomplete: ", paste(msg, collapse = "; "), call. = FALSE)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
for (subdir in c("known_genes", "per_chromosome", "tables")) {
  dir.create(file.path(output_dir, subdir), showWarnings = FALSE)
}
data.table::fwrite(genes, file.path(output_dir, "tables", "gene_regions_grch38.csv"))
data.table::fwrite(manifest[order(trait, chr)], file.path(output_dir, "tables", "input_manifest.csv"))

trait_summary <- list(); chromosome_summary <- list(); gene_summary <- list(); highlighted <- list()
for (trait_name in sort(unique(manifest$trait))) {
  input_files <- manifest[trait == trait_name][order(chr)]
  parts <- lapply(seq_len(nrow(input_files)), function(i) {
    path <- input_files$file[i]
    log_lines <- readLines(input_files$log_file[i], warn = FALSE)
    logged_count <- grep("number of analyzed SNPs/var", log_lines, value = TRUE)
    logged_n <- grep("number of analyzed individuals", log_lines, value = TRUE)
    logged_cov <- grep("number of covariates", log_lines, value = TRUE)
    if (length(logged_count) != 1L || length(logged_n) != 1L || length(logged_cov) != 1L ||
        !any(grepl("-lmm 4", log_lines, fixed = TRUE))) {
      stop("Missing expected GEMMA model or count fields in ", input_files$log_file[i], call. = FALSE)
    }
    d <- data.table::fread(path, select = c("chr", "rs", "ps", "p_wald"), showProgress = FALSE)
    required <- c("chr", "rs", "ps", "p_wald")
    if (!all(required %in% names(d))) stop("Missing required column in ", path, call. = FALSE)
    if (anyNA(d[, ..required]) || any(d$chr != input_files$chr[i])) {
      stop("Missing fields or mixed chromosomes in ", path, call. = FALSE)
    }
    d[, `:=`(chr = as.integer(chr), ps = as.numeric(ps), p_wald = as.numeric(p_wald))]
    if (any(!is.finite(d$ps) | d$ps < 1 | d$ps != floor(d$ps)) ||
        any(!is.finite(d$p_wald) | d$p_wald <= 0 | d$p_wald > 1)) {
      stop("Invalid GRCh38 position or Wald p-value in ", path, call. = FALSE)
    }
    if (anyDuplicated(d$rs)) stop("Duplicate SNP identifier in ", path, call. = FALSE)
    count <- as.integer(sub(".*= *", "", logged_count))
    if (is.na(count) || count != nrow(d)) stop("GEMMA log/association row-count mismatch in ", path, call. = FALSE)
    positions_in_id <- suppressWarnings(as.numeric(sub("^chr[0-9]+:([0-9]+):.*$", "\\1", d$rs)))
    if (anyNA(positions_in_id) || any(positions_in_id != d$ps)) {
      stop("Variant ID positions disagree with ps in ", path, call. = FALSE)
    }
    d[, source_file := path]
    input_files$analyzed_n[i] <<- as.integer(sub(".*= *", "", logged_n))
    input_files$covariates[i] <<- as.integer(sub(".*= *", "", logged_cov))
    d
  })
  if (anyNA(input_files$analyzed_n) || anyNA(input_files$covariates) ||
      data.table::uniqueN(input_files$analyzed_n) != 1L ||
      data.table::uniqueN(input_files$covariates) != 1L) {
    stop("GEMMA analyzed sample size or covariate count varies across chromosomes for ", trait_name, call. = FALSE)
  }
  dat <- data.table::rbindlist(parts)
  if (anyDuplicated(dat[, .(chr, rs)])) stop("Duplicate chromosome/SNP pair for ", trait_name, call. = FALSE)
  if (nrow(dat) != sum(vapply(parts, nrow, integer(1)))) stop("Stitch row-count mismatch.", call. = FALSE)
  data.table::setorder(dat, chr, ps, rs)
  overall_cutoff <- 0.05 / nrow(dat)
  dat[, overall_hit := p_wald <= overall_cutoff]
  chr_stats <- dat[, .(tested = .N, min_p = min(p_wald)), by = chr]
  chr_stats[, `:=`(trait = trait_name, threshold = 0.05 / tested)]
  chr_stats[, passing := vapply(chr, function(k) {
    sum(dat$chr == k & dat$p_wald <= chr_stats[chr == k]$threshold)
  }, integer(1))]
  dat[, chromosome_hit := p_wald <= chr_stats$threshold[match(chr, chr_stats$chr)]]
  gene_stats <- data.table::copy(genes)
  gene_stats[, `:=`(trait = trait_name, tested = 0L, passing = 0L, threshold = NA_real_)]
  dat[, gene_hit := NA_character_]
  for (i in seq_len(nrow(gene_stats))) {
    g <- gene_stats[i]
    inside <- which(dat$chr == g$chr & dat$ps >= g$region_start & dat$ps <= g$region_end)
    gene_stats$tested[i] <- length(inside)
    if (!length(inside)) next
    cutoff <- 0.05 / length(inside)
    gene_stats$threshold[i] <- cutoff
    hits <- inside[dat$p_wald[inside] <= cutoff]
    gene_stats$passing[i] <- length(hits)
    # First listed gene wins a regional overlap; overall red always wins later.
    free <- hits[is.na(dat$gene_hit[hits])]
    dat$gene_hit[free] <- g$gene
  }
  chr_stats[, overall_passing := vapply(chr, function(k) sum(dat$chr == k & dat$overall_hit), integer(1))]
  chromosome_summary[[trait_name]] <- chr_stats[, .(trait, chr, tested, threshold, passing, overall_passing, min_p)]
  gene_summary[[trait_name]] <- gene_stats[, .(trait, gene, chr, start, end, region_start, region_end, tested, threshold, passing)]
  trait_summary[[trait_name]] <- data.table::data.table(
    trait = trait_name, chromosomes = paste(expected, collapse = ","), tested = nrow(dat),
    overall_threshold = overall_cutoff, overall_passing = sum(dat$overall_hit),
    minimum_p = min(dat$p_wald), analyzed_individuals = input_files$analyzed_n[1],
    covariates = input_files$covariates[1]
  )

  # A fixed 5 Mb gap separates the observed extent of adjacent chromosomes.
  lengths <- dat[, .(end = max(ps)), by = chr][order(chr)]
  lengths[, offset := c(0, head(cumsum(end + 5e6), -1L))]
  lengths[, midpoint := offset + end / 2]
  dat[, x := ps + lengths$offset[match(chr, lengths$chr)]]
  dat[, y := -log10(p_wald)]
  dat[, background := ifelse(match(chr, expected) %% 2L, "black", "grey55")]
  dat[, gene_class := ifelse(overall_hit, "Overall", ifelse(is.na(gene_hit), background, gene_hit))]
  dat[, chromosome_class := ifelse(overall_hit, "Overall", ifelse(chromosome_hit, "Chromosome", ifelse(match(chr, expected) %% 2L, "black", "#A9D6E5")))]

  draw_plot <- function(class_column, palette, subdir, subtitle) {
    class <- dat[[class_column]]
    ordinary <- which(class %in% c("black", "grey55", "#A9D6E5"))
    focus <- which(!class %in% c("black", "grey55", "#A9D6E5"))
    ordinary_size <- 0.28
    highlight_size <- 3 * ordinary_size
    # Preserve every point with p <= .01 and all highlights. Thin only the
    # heavily overplotted low-signal background for a tractable wide PNG.
    ordinary <- ordinary[dat$p_wald[ordinary] <= 0.01 | ordinary %% 20L == 0L]
    label_indices <- if (identical(class_column, "gene_class")) {
      dat[focus, .I[which.min(p_wald)], by = gene_class]$V1
    } else {
      dat[focus, .I[which.min(p_wald)], by = .(chromosome_class, chr)]$V1
    }
    label_data <- data.table::copy(dat[label_indices])
    label_data[, label := if (identical(class_column, "gene_class")) {
      gene_class
    } else {
      ifelse(chromosome_class == "Overall", "Overall", paste("Chr", chr))
    }]
    plot <- ggplot2::ggplot() +
      ggplot2::geom_point(data = dat[ordinary], ggplot2::aes(x, y, colour = .data[[class_column]]),
                          size = ordinary_size, alpha = 0.65) +
      ggplot2::geom_point(data = dat[focus[!dat$overall_hit[focus]]], ggplot2::aes(x, y, colour = .data[[class_column]]),
                          size = highlight_size, alpha = 0.9) +
      ggplot2::geom_point(data = dat[dat$overall_hit], ggplot2::aes(x, y, colour = .data[[class_column]]),
                          size = highlight_size, alpha = 1) +
      ggrepel::geom_text_repel(data = label_data, ggplot2::aes(x, y, label = label),
                               colour = "black", size = 3.2, box.padding = 0.15,
                               point.padding = 0.1, force = 0.2, force_pull = 1,
                               min.segment.length = 0, max.overlaps = Inf,
                               seed = 1, show.legend = FALSE) +
      ggplot2::geom_hline(yintercept = -log10(overall_cutoff), linetype = "dashed", linewidth = 0.3) +
      ggplot2::scale_colour_manual(values = palette, guide = "none") +
      ggplot2::scale_x_continuous(breaks = lengths$midpoint, labels = lengths$chr, expand = ggplot2::expansion(mult = 0.005)) +
      ggplot2::labs(title = trait_name, subtitle = subtitle, x = "Chromosome (GRCh38/hg38)",
                    y = expression(-log[10](italic(p))), colour = NULL,
                    caption = paste0("Dashed line: overall Bonferroni p = ", format(overall_cutoff, scientific = TRUE, digits = 3),
                                     ". Background with p > 0.01 shown at 1 in 20; thresholds use all SNPs.")) +
      theme_publication(base_size = 11, legend_position = "none")
    safe <- gsub("[^A-Za-z0-9._-]", "_", trait_name)
    ggplot2::ggsave(file.path(output_dir, subdir, paste0(safe, "_manhattan.png")), plot,
                    width = 16, height = 6, dpi = 220, limitsize = FALSE)
  }
  draw_plot("gene_class", c(black = "black", grey55 = "grey55", gene_colors, Overall = "#D7191C"),
            "known_genes", "Gene-region Bonferroni highlights; overall hits in red")
  draw_plot("chromosome_class", c(black = "black", `#A9D6E5` = "#A9D6E5",
                                   Chromosome = "#F28E2B", Overall = "#D7191C"),
            "per_chromosome", "Chromosome Bonferroni highlights in orange; overall hits in red")
  highlighted[[trait_name]] <- dat[overall_hit | chromosome_hit | !is.na(gene_hit),
                                  .(trait = trait_name, chr, rs, ps, p_wald, overall_hit,
                                    chromosome_hit, gene_hit, source_file)]
  message("Plotted ", trait_name, ": ", nrow(dat), " SNPs; ", sum(dat$overall_hit), " overall hits")
  rm(dat, parts)
  gc(verbose = FALSE)
}

tables <- file.path(output_dir, "tables")
data.table::fwrite(data.table::rbindlist(trait_summary), file.path(tables, "trait_summary.csv"))
data.table::fwrite(data.table::rbindlist(chromosome_summary), file.path(tables, "chromosome_summary.csv"))
data.table::fwrite(data.table::rbindlist(gene_summary), file.path(tables, "gene_summary.csv"))
data.table::fwrite(data.table::rbindlist(highlighted), file.path(tables, "highlighted_snps.csv"))
