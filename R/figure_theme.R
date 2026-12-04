# Shared publication layout and typography for project figures.
# Deliberately contains no color or group-palette definitions.

PUBLICATION_FONT_FAMILY <- "Arial"
PUBLICATION_FONT_FALLBACK <- "Liberation Sans"

publication_font_available <- function(family = PUBLICATION_FONT_FAMILY) {
  if (.Platform$OS.type == "windows") {
    return(family %in% names(grDevices::windowsFonts()))
  }
  matched <- tryCatch(
    system2("fc-match", shQuote(family), stdout = TRUE, stderr = FALSE),
    error = function(e) character()
  )
  length(matched) > 0L && grepl(family, matched[1], ignore.case = TRUE)
}

publication_font_family <- function() {
  if (publication_font_available(PUBLICATION_FONT_FAMILY)) {
    PUBLICATION_FONT_FAMILY
  } else {
    PUBLICATION_FONT_FALLBACK
  }
}

theme_publication <- function(
    base_size = 12,
    legend_position = "top",
    facet = TRUE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("theme_publication() requires ggplot2.", call. = FALSE)
  }
  family <- publication_font_family()
  ggplot2::theme_classic(base_size = base_size, base_family = family) +
    ggplot2::theme(
      text = ggplot2::element_text(
        family = family, colour = "black", lineheight = 1.05
      ),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(colour = "black", linewidth = 0.45),
      axis.ticks = ggplot2::element_line(colour = "black", linewidth = 0.40),
      axis.ticks.length = grid::unit(3.2, "pt"),
      axis.text = ggplot2::element_text(
        size = ggplot2::rel(1.00), colour = "black"
      ),
      axis.text.x = ggplot2::element_text(
        size = ggplot2::rel(1.15), colour = "black"
      ),
      axis.title = ggplot2::element_text(
        size = ggplot2::rel(1.16), face = "plain", colour = "black"
      ),
      axis.title.x = ggplot2::element_text(
        margin = ggplot2::margin(t = 6)
      ),
      axis.title.y = ggplot2::element_text(
        margin = ggplot2::margin(r = 6)
      ),
      plot.title = ggplot2::element_text(
        size = ggplot2::rel(1.30), face = "bold", hjust = 0,
        margin = ggplot2::margin(b = 4)
      ),
      plot.subtitle = ggplot2::element_text(
        size = ggplot2::rel(1.04), hjust = 0, lineheight = 1.08,
        margin = ggplot2::margin(b = 7)
      ),
      plot.caption = ggplot2::element_text(
        size = ggplot2::rel(0.84), hjust = 0, lineheight = 1.04,
        margin = ggplot2::margin(t = 7)
      ),
      legend.position = legend_position,
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.justification = "center",
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.key.height = grid::unit(12, "pt"),
      legend.key.width = grid::unit(16, "pt"),
      legend.text = ggplot2::element_text(size = ggplot2::rel(0.96)),
      legend.title = ggplot2::element_text(
        size = ggplot2::rel(0.96), face = "bold"
      ),
      legend.spacing.x = grid::unit(5, "pt"),
      legend.spacing.y = grid::unit(2, "pt"),
      legend.margin = ggplot2::margin(0, 0, 4, 0),
      strip.background = if (facet) {
        ggplot2::element_rect(fill = "white", colour = "black", linewidth = 0.35)
      } else {
        ggplot2::element_blank()
      },
      strip.text = ggplot2::element_text(
        size = ggplot2::rel(1.02), face = "bold",
        margin = ggplot2::margin(4, 5, 4, 5)
      ),
      panel.spacing = grid::unit(7, "pt"),
      plot.margin = ggplot2::margin(7, 9, 7, 9)
    )
}

theme_publication_void <- function(base_size = 12, legend_position = "top") {
  theme_publication(
    base_size = base_size, legend_position = legend_position, facet = FALSE
  ) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank()
    )
}

wrap_axis_labels <- function(width = 24L) {
  force(width)
  function(x) vapply(
    as.character(x),
    function(value) paste(strwrap(value, width = width), collapse = "\n"),
    character(1)
  )
}

wrap_facet_labels <- function(width = 24L) {
  ggplot2::as_labeller(wrap_axis_labels(width))
}

format_axis_number <- function(accuracy = 0.1, trim = TRUE) {
  scales::label_number(accuracy = accuracy, trim = trim)
}

format_axis_percent <- function(accuracy = 1, scale = 100) {
  scales::label_percent(accuracy = accuracy, scale = scale)
}

publication_label_theme <- function(
    x_angle = 0,
    x_hjust = if (x_angle == 0) 0.5 else 1,
    x_vjust = if (x_angle == 0) 0.5 else 1) {
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = x_angle, hjust = x_hjust, vjust = x_vjust
    )
  )
}

publication_size_presets <- function() {
  list(
    standard_single = c(width = 7.5, height = 5.5),
    combined_panel = c(width = 4.6, height = 3.8),
    wide_categorical = c(width = 11.5, height = 5.8),
    square_scatter = c(width = 7.2, height = 7.2),
    tall_forest = c(width = 8.5, height = 11.0),
    faceted_multipanel = c(width = 12.0, height = 8.5),
    combined_figure_1 = c(width = 17.5, height = 10.5),
    combined_figure_2 = c(width = 17.5, height = 10.5),
    combined_figure_3 = c(width = 11.5, height = 10.5),
    combined_figure_4 = c(width = 18.0, height = 16.0),
    combined_figure_5 = c(width = 14.0, height = 12.0),
    map_context = c(width = 10.8, height = 9.2)
  )
}

publication_size <- function(size = "combined_panel") {
  presets <- publication_size_presets()
  if (!size %in% names(presets)) {
    stop(
      "Unknown publication size preset '", size, "'. Available presets: ",
      paste(names(presets), collapse = ", "),
      call. = FALSE
    )
  }
  presets[[size]]
}

save_publication_plot <- function(
    plot,
    filename,
    size = "combined_panel",
    width = NULL,
    height = NULL,
    dpi = 600,
    create_directory = TRUE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("save_publication_plot() requires ggplot2.", call. = FALSE)
  }
  dimensions <- publication_size(size)
  width <- width %||% unname(dimensions[["width"]])
  height <- height %||% unname(dimensions[["height"]])
  if (!is.finite(width) || !is.finite(height) || width <= 0 || height <= 0) {
    stop("Publication width and height must be positive.", call. = FALSE)
  }

  stem <- sub("[.](png|pdf)$", "", filename, ignore.case = TRUE)
  if (create_directory) {
    dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  }
  png_file <- paste0(stem, ".png")
  pdf_file <- paste0(stem, ".pdf")
  ggplot2::ggsave(
    png_file, plot, width = width, height = height, units = "in",
    dpi = dpi, bg = "white", limitsize = FALSE
  )
  ggplot2::ggsave(
    pdf_file, plot, width = width, height = height, units = "in",
    device = grDevices::cairo_pdf, bg = "white", limitsize = FALSE,
    family = publication_font_family()
  )
  invisible(c(png = png_file, pdf = pdf_file))
}

`%||%` <- function(x, y) if (is.null(x)) y else x
