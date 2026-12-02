#!/usr/bin/env Rscript

# Recreates the visual language of particle_number_and_composition.pdf using
# observed, age/sex-adjusted Urban - Rural particle-number results.
# Only significant directions slope; all heights and slope sizes are schematic.

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
here <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
source_file <- file.path(here, "..", "results", "subclass_particle_number_lifestyle",
                         "model_results", "subclass_particle_number_extracted_from_volcano_bonferroni.csv")
if (!file.exists(source_file)) stop("Particle results not found: ", source_file)

d <- read.csv(source_file, check.names = FALSE, stringsAsFactors = FALSE)
d <- d[d$subclass != "IDL", ]
needed <- c("subclass", "beta", "p_bonferroni", "significant_bonferroni",
            "contrast", "outcome_scale")
if (!all(needed %in% names(d))) stop("Missing columns: ", paste(setdiff(needed, names(d)), collapse = ", "))

order <- c("XXL_VLDL", "XL_VLDL", "L_VLDL", "M_VLDL", "S_VLDL", "XS_VLDL",
           "L_LDL", "M_LDL", "S_LDL", "XL_HDL", "L_HDL", "M_HDL", "S_HDL")
if (anyDuplicated(d$subclass) || !setequal(d$subclass, order)) {
  stop("Expected exactly the 13 individual VLDL, LDL, and HDL subclasses")
}
d <- d[match(order, d$subclass), ]
if (anyNA(d[, c("beta", "p_bonferroni", "significant_bonferroni")]) ||
    any(d$contrast != "Urban - Rural") ||
    any(d$significant_bonferroni != (d$p_bonferroni < 0.05))) {
  stop("Particle results have missing values, a different contrast, or inconsistent significance flags")
}
expected_significant <- c("XXL_VLDL", "XL_VLDL", "L_VLDL",
                          "M_VLDL", "S_VLDL", "L_HDL")
if (!setequal(d$subclass[d$significant_bonferroni], expected_significant) ||
    any(d$beta[match(expected_significant[1:5], d$subclass)] <= 0) ||
    d$beta[match("L_HDL", d$subclass)] >= 0) {
  stop("Saved significance pattern or effect direction changed; review the cartoon design")
}

# Exact line colors extracted from the saved reference PDF's vector drawing.
colors <- c(XXL_VLDL = "#EAD7C3", XL_VLDL = "#D2B9A2",
            L_VLDL = "#BA9B81", M_VLDL = "#A37D60",
            S_VLDL = "#8B5F3F", XS_VLDL = "#74421F",
            L_LDL = "#C69200", M_LDL = "#E2C35C", S_LDL = "#FFF4B8",
            XL_HDL = "#DDF2E1", L_HDL = "#9BC4A9",
            M_HDL = "#599871", S_HDL = "#176B3A")

# Schematic coordinates place flat LDLs between both sets of crossing lines.
# Large HDL ends just above the flat XS VLDL line.
start <- c(XXL_VLDL = .095, XL_VLDL = .14, L_VLDL = .185,
           M_VLDL = .23, S_VLDL = .275, XS_VLDL = .055,
           L_LDL = .50, M_LDL = .45, S_LDL = .40,
           XL_HDL = .995, L_HDL = .945, M_HDL = .895, S_HDL = .845)
end <- start
end[expected_significant] <- c(.62, .665, .71, .755, .80, .105)
d$y_rural <- unname(start[d$subclass])
d$y_urban <- unname(end[d$subclass])
if (any((d$y_urban != d$y_rural) != d$significant_bonferroni) ||
    any(sign(d$y_urban[d$significant_bonferroni] -
             d$y_rural[d$significant_bonferroni]) !=
        sign(d$beta[d$significant_bonferroni]))) {
  stop("Schematic slopes do not match the saved significance and direction")
}
d$color <- unname(colors[d$subclass])
d$label <- gsub("_", "-", d$subclass, fixed = TRUE)
d$family <- sub("^.*_", "", d$subclass)
# Use fillable versions of the manuscript shapes to keep the subclass colors.
endpoint_shapes <- c(VLDL = 21, LDL = 24, HDL = 21)
endpoint_size <- 2.10

draw_cartoon <- function() {
  op <- par(mar = c(3.1, 5.2, 1.5, 10.6), xpd = NA, family = "sans")
  on.exit(par(op))
  plot(NA, xlim = c(-.06, 1.06), ylim = c(0, 1.04),
       xaxt = "n", yaxt = "n", bty = "l", xlab = "", ylab = "")
  axis(1, at = c(0, 1), labels = c("Rural", "Urban"),
       tick = FALSE, line = .45, cex.axis = 1.25)
  mtext("Concentration (mg/dl)", side = 2, line = 2.3, cex = 1.02)
  for (i in seq_len(nrow(d))) {
    lines(c(0, 1), c(d$y_rural[i], d$y_urban[i]),
          col = d$color[i], lwd = 2.5,
          lty = if (d$significant_bonferroni[i]) 1 else 2)
    points(c(0, 1), c(d$y_rural[i], d$y_urban[i]),
           pch = endpoint_shapes[[d$family[i]]], bg = d$color[i],
           col = "black", cex = endpoint_size, lwd = .85)
    if (d$family[i] == "VLDL") {
      points(c(0, 1), c(d$y_rural[i], d$y_urban[i]),
             pch = 10, col = "black", cex = endpoint_size, lwd = .85)
    }
    segments(1.045, d$y_urban[i], 1.13, d$y_urban[i], col = d$color[i], lwd = 2)
    text(1.155, d$y_urban[i], d$label[i], adj = 0, cex = .85,
         font = if (d$significant_bonferroni[i]) 2 else 1)
  }
}

png_file <- file.path(here, "observed_particle_number_cartoon.png")
pdf_file <- file.path(here, "observed_particle_number_cartoon.pdf")
png(png_file, width = 3600, height = 1800, res = 300, type = "cairo", bg = "white")
draw_cartoon()
dev.off()
pdf(pdf_file, width = 12, height = 6, useDingbats = FALSE, bg = "white")
draw_cartoon()
dev.off()
cat("Saved:", png_file, "\n      ", pdf_file, "\n")
