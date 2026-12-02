#!/usr/bin/env Rscript

# Apply the canonical lifestyle palette to every rendered figure under results/.
# This is deliberately plot-only: participant data, models, and statistics are
# never loaded or recalculated. Future palette changes require only:
#   1. edit R/palettes_and_labels.R
#   2. Rscript scripts/support/rebuild_saved_lifestyle_palette.R

root <- normalizePath(getwd())
palette_file <- file.path(root, "R", "palettes_and_labels.R")
if (!file.exists(palette_file)) {
  stop("Run this script from the project root.", call. = FALSE)
}
source(palette_file)

if (!identical(names(LIFESTYLE_COLORS), c("Rural", "Urban")) ||
    any(!grepl("^#[0-9A-Fa-f]{6}$", LIFESTYLE_COLORS))) {
  stop("LIFESTYLE_COLORS must contain valid Rural and Urban hex colors.", call. = FALSE)
}
if (!requireNamespace("png", quietly = TRUE)) {
  stop("The png package is required.", call. = FALSE)
}

results_dir <- file.path(root, "results")
log_dir <- file.path(results_dir, "plot_palette_rebuild")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
state_file <- file.path(log_dir, "applied_lifestyle_palette.csv")

hex_rgb <- function(x) {
  matrix(grDevices::col2rgb(x), nrow = 3L,
         dimnames = list(c("red", "green", "blue"), names(x)))
}
current <- c(Rural = RURAL_COLOR, Urban = URBAN_COLOR)

# The state makes future changes automatic. Historical pairs cover figures made
# before the state file existed and legacy scripts consolidated into this repo.
historical <- list(
  lime_coral = c(Rural = "#A2CD5A", Urban = "#FD6467"),
  olive_tan = c(Rural = "#798234", Urban = "#D89A6A"),
  teal_coral = c(Rural = "#66C2A5", Urban = "#FC8D62"),
  green_salmon = c(Rural = "#29AB87", Urban = "#FF6F61"),
  pastoral_blue_coral = c(Rural = "#8DA0CB", Urban = "#FC8D62")
)
if (file.exists(state_file)) {
  prior <- utils::read.csv(state_file, stringsAsFactors = FALSE)
  if (all(c("Rural", "Urban") %in% prior$group)) {
    historical$last_applied <- setNames(prior$color, prior$group)[c("Rural", "Urban")]
  }
}
historical <- historical[vapply(historical, function(x) {
  !identical(toupper(unname(x)), toupper(unname(current)))
}, logical(1))]

path_is_lifestyle <- function(path) {
  grepl(
    "lifestyle|rural|urban|pastoral|periurban|sampling.location|diet.pca|" %+%
      "framingham|physical.activity|inflammation|fatty.acid|heritability|" %+%
      "subclass.particle|cargo.enrichment|combined.manuscript|interaction|bootstrap",
    path, ignore.case = TRUE
  )
}
`%+%` <- function(a, b) paste0(a, b)

blend_mask <- function(rgb, source, tolerance = 2.2) {
  r <- rgb[, , 1]; g <- rgb[, , 2]; b <- rgb[, , 3]
  denominators <- c(source[1] - source[2], source[1] - source[3], source[2] - source[3])
  if (any(abs(denominators) < 1e-9)) return(array(FALSE, dim = dim(r)))
  alpha <- ((r-g)/denominators[1] + (r-b)/denominators[2] +
              (g-b)/denominators[3]) / 3
  background <- ((r-alpha*source[1])/(1-alpha) +
                   (g-alpha*source[2])/(1-alpha) +
                   (b-alpha*source[3])/(1-alpha)) / 3
  reconstructed <- list(
    alpha*source[1] + (1-alpha)*background,
    alpha*source[2] + (1-alpha)*background,
    alpha*source[3] + (1-alpha)*background
  )
  mask <- is.finite(alpha) & alpha >= 0.08 & alpha <= 1.001 &
    background >= 175 & background <= 255.5 &
    abs(r-reconstructed[[1]]) <= tolerance &
    abs(g-reconstructed[[2]]) <= tolerance &
    abs(b-reconstructed[[3]]) <= tolerance
  mask[is.na(mask)] <- FALSE
  mask
}

replace_mask <- function(image, rgb, mask, source, target) {
  r <- rgb[, , 1]; g <- rgb[, , 2]; b <- rgb[, , 3]
  alpha <- ((r-g)/(source[1]-source[2]) + (r-b)/(source[1]-source[3]) +
              (g-b)/(source[2]-source[3])) / 3
  background <- ((r-alpha*source[1])/(1-alpha) +
                   (g-alpha*source[2])/(1-alpha) +
                   (b-alpha*source[3])/(1-alpha)) / 3
  for (channel in seq_len(3L)) {
    layer <- image[, , channel]
    value <- (alpha*target[channel] + (1-alpha)*background) / 255
    layer[mask] <- pmin(1, pmax(0, value[mask]))
    image[, , channel] <- layer
  }
  image
}

target_rgb <- hex_rgb(current)
source_rgb <- lapply(historical, hex_rgb)
png_files <- list.files(results_dir, "[.]png$", recursive = TRUE, full.names = TRUE)

png_audit <- Map(function(path, file_index) {
  if (file_index %% 25L == 0L || file_index == 1L) {
    cat("PNG progress:",file_index,"of",length(png_files),"\n")
    flush.console()
  }
  image <- tryCatch(png::readPNG(path), error = function(e) NULL)
  if (is.null(image) || length(dim(image)) < 3L || dim(image)[3] < 3L) {
    return(data.frame(file=path, format="PNG", matched_palette=NA_character_,
      rural_pixels=NA_real_, urban_pixels=NA_real_, updated=FALSE,
      current_rural_pixels=NA_real_, current_urban_pixels=NA_real_,
      lifestyle_evidence=path_is_lifestyle(path), status="unreadable_or_not_rgb"))
  }
  rgb <- round(image[, , 1:3, drop=FALSE] * 255)
  row_index <- seq.int(1L, dim(rgb)[1], by=3L)
  col_index <- seq.int(1L, dim(rgb)[2], by=3L)
  scan_rgb <- rgb[row_index, col_index, , drop=FALSE]
  pair_results <- lapply(names(source_rgb), function(name) {
    source <- source_rgb[[name]]
    masks <- list(
      Rural=blend_mask(scan_rgb, source[, "Rural"]),
      Urban=blend_mask(scan_rgb, source[, "Urban"])
    )
    counts <- vapply(masks, sum, numeric(1))
    list(name=name, source=source, masks=masks, counts=counts)
  })
  paired <- vapply(pair_results, function(x) all(x$counts > 0), logical(1))
  any_match <- vapply(pair_results, function(x) any(x$counts > 0), logical(1))
  eligible <- paired | (path_is_lifestyle(path) & any_match)
  chosen <- pair_results[eligible]
  updated <- length(chosen) > 0L
  if (updated) {
    for (item in chosen) for (group in c("Rural", "Urban")) {
      if (item$counts[[group]] > 0) {
        full_mask <- blend_mask(rgb, item$source[, group])
        image <- replace_mask(
          image, rgb, full_mask, item$source[, group], target_rgb[, group]
        )
        rgb <- round(image[, , 1:3, drop=FALSE] * 255)
      }
    }
    temporary <- tempfile("palette-", tmpdir=dirname(path), fileext=".png")
    png::writePNG(image, temporary)
    if (!file.rename(temporary, path)) stop("Could not replace PNG: ", path)
  }
  counts <- if (length(chosen)) Reduce(`+`, lapply(chosen, `[[`, "counts")) else c(Rural=0,Urban=0)
  scan_rgb <- rgb[row_index, col_index, , drop=FALSE]
  current_masks <- list(
    Rural=blend_mask(scan_rgb, target_rgb[, "Rural"]),
    Urban=blend_mask(scan_rgb, target_rgb[, "Urban"])
  )
  current_counts <- vapply(current_masks, sum, numeric(1))
  data.frame(file=path, format="PNG",
    matched_palette=paste(vapply(chosen, `[[`, character(1), "name"), collapse=";"),
    rural_pixels=unname(counts[["Rural"]]), urban_pixels=unname(counts[["Urban"]]),
    updated=updated,
    current_rural_pixels=unname(current_counts[["Rural"]]),
    current_urban_pixels=unname(current_counts[["Urban"]]),
    lifestyle_evidence=all(current_counts > 0) | path_is_lifestyle(path),
    status=if (updated) "updated" else "current_or_not_lifestyle")
}, png_files, seq_along(png_files))
png_audit <- do.call(rbind, png_audit)

required <- c("pdftocairo", "pdfinfo", "pdfseparate", "pdfunite", "rsvg-convert")
missing <- required[Sys.which(required) == ""]
if (length(missing)) stop("Missing PDF tools: ", paste(missing, collapse=", "))

rgb_tokens <- function(text) {
  pattern <- "rgb\\([[:space:]]*[0-9.]+%[[:space:]]*,[[:space:]]*[0-9.]+%[[:space:]]*,[[:space:]]*[0-9.]+%[[:space:]]*\\)"
  regmatches(text, gregexpr(pattern, text, perl=TRUE))[[1]]
}
token_rgb <- function(token) {
  values <- as.numeric(unlist(regmatches(token, gregexpr("[0-9.]+", token))))
  round(values[seq_len(3)] * 2.55)
}
replacement_token <- function(rgb) {
  sprintf("rgb(%.6f%%, %.6f%%, %.6f%%)", 100*rgb[1]/255, 100*rgb[2]/255, 100*rgb[3]/255)
}

replace_svg <- function(svg_path, lifestyle_path) {
  lines <- readLines(svg_path, warn=FALSE)
  flat <- paste(lines, collapse="\n")
  tokens <- unique(rgb_tokens(flat))
  if (!length(tokens) || identical(tokens, character(0))) return(FALSE)
  matches <- list()
  for (palette_name in names(source_rgb)) {
    source <- source_rgb[[palette_name]]
    hit <- vapply(tokens, function(token) {
      rgb <- token_rgb(token)
      c(Rural=all(abs(rgb-source[, "Rural"]) <= 1),
        Urban=all(abs(rgb-source[, "Urban"]) <= 1))
    }, c(Rural=FALSE,Urban=FALSE))
    matches[[palette_name]] <- hit
  }
  paired <- vapply(matches, function(x) all(rowSums(x) > 0), logical(1))
  any_match <- vapply(matches, any, logical(1))
  eligible <- names(matches)[paired | (lifestyle_path & any_match)]
  if (!length(eligible)) return(FALSE)
  for (palette_name in eligible) {
    hit <- matches[[palette_name]]
    for (group in c("Rural", "Urban")) {
      for (token in tokens[hit[group, ]]) {
        flat <- gsub(token, replacement_token(target_rgb[, group]), flat, fixed=TRUE)
      }
    }
  }
  writeLines(strsplit(flat, "\n", fixed=TRUE)[[1]], svg_path, useBytes=TRUE)
  TRUE
}

all_pdf_files <- list.files(results_dir, "[.]pdf$", recursive=TRUE, full.names=TRUE)
png_stems <- sub("[.]png$", "", png_audit$file, ignore.case=TRUE)
evidence_stems <- png_stems[png_audit$lifestyle_evidence %in% TRUE]
pdf_stems <- sub("[.]pdf$", "", all_pdf_files, ignore.case=TRUE)
pdf_candidate <- path_is_lifestyle(all_pdf_files) | pdf_stems %in% evidence_stems
pdf_files <- all_pdf_files[pdf_candidate]
cat("PDF candidates with lifestyle evidence:",length(pdf_files),"of",length(all_pdf_files),"\n")
pdf_audit <- Map(function(path, file_index) {
  if (file_index %% 10L == 0L || file_index == 1L) {
    cat("PDF progress:",file_index,"of",length(pdf_files),"\n")
    flush.console()
  }
  work <- tempfile("palette-pdf-"); dir.create(work)
  on.exit(unlink(work, recursive=TRUE, force=TRUE), add=TRUE)
  info <- system2("pdfinfo", path, stdout=TRUE, stderr=TRUE)
  pages_line <- grep("^Pages:", info, value=TRUE)
  pages <- if (length(pages_line)) as.integer(sub("^Pages:[[:space:]]*", "", pages_line[1])) else NA_integer_
  if (!is.finite(pages) || pages < 1L) return(data.frame(file=path,format="PDF",pages=pages,updated=FALSE,changed_pages=NA_integer_,status="pdfinfo_failed"))
  page_pattern <- file.path(work, "page-%04d.pdf")
  if (system2("pdfseparate", c(path, page_pattern)) != 0L) return(data.frame(file=path,format="PDF",pages=pages,updated=FALSE,changed_pages=NA_integer_,status="pdfseparate_failed"))
  changed_pages <- 0L; rebuilt <- character()
  for (page in seq_len(pages)) {
    source_page <- sprintf(page_pattern, page)
    svg <- file.path(work, sprintf("page-%04d.svg", page))
    rebuilt_page <- file.path(work, sprintf("rebuilt-%04d.pdf", page))
    if (system2("pdftocairo", c("-svg", source_page, svg)) != 0L) stop("pdftocairo failed: ", path)
    changed <- replace_svg(svg, path_is_lifestyle(path))
    changed_pages <- changed_pages + as.integer(changed)
    if (system2("rsvg-convert", c("-f","pdf","-o",rebuilt_page,svg)) != 0L) stop("rsvg-convert failed: ", path)
    rebuilt <- c(rebuilt, rebuilt_page)
  }
  if (changed_pages > 0L) {
    temporary <- file.path(dirname(path), paste0(".",basename(path),".palette.pdf"))
    if (system2("pdfunite", c(rebuilt, temporary)) != 0L) stop("pdfunite failed: ", path)
    if (!file.rename(temporary, path)) stop("Could not replace PDF: ", path)
  }
  data.frame(file=path,format="PDF",pages=pages,updated=changed_pages>0,
    changed_pages=changed_pages,status=if(changed_pages>0) "updated" else "current_or_not_lifestyle")
}, pdf_files, seq_along(pdf_files))
pdf_audit <- if (length(pdf_audit)) do.call(rbind, pdf_audit) else data.frame(
  file=character(),format=character(),pages=integer(),updated=logical(),
  changed_pages=integer(),status=character()
)
skipped_pdf <- setdiff(all_pdf_files, pdf_files)
if (length(skipped_pdf)) {
  pdf_audit <- rbind(pdf_audit, data.frame(
    file=skipped_pdf,format="PDF",pages=NA_integer_,updated=FALSE,
    changed_pages=0L,status="skipped_no_lifestyle_evidence"
  ))
}

svg_files <- list.files(results_dir, "[.]svg$", recursive=TRUE, full.names=TRUE)
svg_audit <- if (length(svg_files)) do.call(rbind, lapply(svg_files, function(path) {
  changed <- replace_svg(path, path_is_lifestyle(path))
  data.frame(file=path,format="SVG",updated=changed,
    status=if(changed) "updated" else "current_or_not_lifestyle")
})) else data.frame(file=character(),format=character(),updated=logical(),status=character())

timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
png_audit$run_time <- timestamp; pdf_audit$run_time <- timestamp
if (nrow(svg_audit)) svg_audit$run_time <- timestamp
utils::write.csv(png_audit, file.path(log_dir,"lifestyle_palette_png_rebuild_audit.csv"),row.names=FALSE)
utils::write.csv(pdf_audit, file.path(log_dir,"lifestyle_palette_pdf_rebuild_audit.csv"),row.names=FALSE)
utils::write.csv(svg_audit, file.path(log_dir,"lifestyle_palette_svg_rebuild_audit.csv"),row.names=FALSE)
utils::write.csv(data.frame(group=names(current),color=unname(current),applied_at=timestamp),state_file,row.names=FALSE)

cat("Applied lifestyle palette: Rural",RURAL_COLOR,"; Urban",URBAN_COLOR,"\n")
cat("PNG inspected:",nrow(png_audit),"updated:",sum(png_audit$updated),"\n")
cat("PDF inspected:",nrow(pdf_audit),"updated:",sum(pdf_audit$updated),"\n")
cat("SVG inspected:",nrow(svg_audit),"updated:",sum(svg_audit$updated),"\n")
