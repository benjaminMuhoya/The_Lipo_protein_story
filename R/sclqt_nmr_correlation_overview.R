build_sclqt_nmr_correlation_overview <- function(dat) {
  field_ids <- c(HDL="HDL.cholesterol.mg.dL", LDL="LDL.cholesterol.mg.dL",
    VLDL="Triglycerides.mg.dL", TC="Total.cholesterol.mg.dL.")
  field_names <- c(HDL="HDL-C", LDL="LDL-C", VLDL="Triglycerides", TC="Total Cholesterol")
  family_colors <- c(HDL="#176B3A", LDL="#C69200", VLDL="#74421F")
  families <- names(family_colors)
  fields <- names(field_ids)
  size_order <- c("XS", "S", "M", "L", "XL", "XXL")
  font <- publication_font_family()

  # Pair all four field measures with the NMR traits in scope for the circles.
  family_pattern <- "^(?:(?:XXL|XL|L|M|S|XS|Clinical)_)?(HDL|LDL|VLDL)_"
  traits <- grep(family_pattern, names(dat), value=TRUE, perl=TRUE)
  subclass <- sub("(^|_)(HDL|LDL|VLDL)_.*$", "", traits)
  subclass[subclass == ""] <- "Tot"
  subclass[subclass == "Clinical"] <- "Clin"
  metric <- sub("^.*_", "", traits)
  nodes <- data.frame(
    trait=traits,
    family=sub(paste0(family_pattern, ".*$"), "\\1", traits, perl=TRUE),
    type=ifelse(metric %in% c("P","size"), "Particles", "Lipid components"),
    subclass=ifelse(metric == "size", "Size", subclass),
    label=dplyr::case_when(metric == "P" ~ subclass, metric == "size" ~ "Size",
      subclass == "Clin" ~ paste(subclass, metric, sep="_"), TRUE ~ metric)
  ) |>
    dplyr::filter(subclass != "Tot")
  traits <- nodes$trait
  measure_matrix <- function(columns) {
    x <- vapply(dat[columns], as.numeric, numeric(nrow(dat)))
    x[!is.finite(x)] <- NA_real_
    x
  }
  r <- stats::cor(measure_matrix(field_ids), measure_matrix(traits),
    use="pairwise.complete.obs", method="pearson")
  if (any(!is.finite(r))) stop("A field–NMR pair has undefined Pearson r.")
  pairs <- data.frame(
    field=factor(rep(fields, times=length(traits)), levels=fields),
    trait=rep(traits, each=length(fields)),
    family=rep(nodes$family, each=length(fields)),
    subclass=rep(nodes$subclass, each=length(fields)),
    r=as.vector(r)
  ) |>
    dplyr::mutate(
      magnitude=abs(r), sign=ifelse(r < 0, "Negative", "Positive"),
      strength_pair=field == family & subclass %in% size_order
    ) |>
    dplyr::arrange(field, r, trait) |>
    dplyr::group_by(field, strength_pair) |>
    dplyr::mutate(highlighted=strength_pair &
      (dplyr::row_number() <= 2L | dplyr::row_number() > dplyr::n() - 2L)) |>
    dplyr::ungroup()

  # Keep the three banks distinct, with equal spacing per trait within each NMR bank.
  target_sectors <- nodes |>
    dplyr::count(type, family) |>
    dplyr::arrange(type, match(family, families)) |>
    dplyr::group_by(type) |>
    dplyr::mutate(
      bank_start=ifelse(type == "Particles", 164, 252),
      bank_end=ifelse(type == "Particles", 229, 379),
      step=(bank_end-bank_start-6) / sum(n),
      end=bank_start + cumsum(n)*step + (dplyr::row_number()-1L)*3,
      start=end - n*step
    ) |>
    dplyr::ungroup()
  source_sectors <- data.frame(family=fields, start=c(129, 99, 69, 39), end=c(149, 119, 89, 59))
  nodes <- nodes |>
    dplyr::inner_join(target_sectors[c("type", "family", "start", "end")], by=c("type", "family")) |>
    dplyr::arrange(type, family, match(subclass, c(size_order, "Size", "Clin"))) |>
    dplyr::group_by(type, family) |>
    dplyr::mutate(
      subclass_index=match(subclass, unique(subclass))-1L,
      gap=ifelse(type == "Lipid components", .75, 0),
      step=(end-start) / (dplyr::n() + gap * max(subclass_index)),
      angle=start + step * (dplyr::row_number()-.5 + gap * subclass_index)
    ) |>
    dplyr::ungroup()
  component_sectors <- nodes |>
    dplyr::filter(type == "Lipid components") |>
    dplyr::group_by(family, subclass) |>
    dplyr::summarise(start=min(angle-step*.42), end=max(angle+step*.42), .groups="drop")
  target_arcs <- dplyr::bind_rows(
    dplyr::filter(target_sectors, type == "Particles")[c("family", "start", "end")],
    component_sectors[c("family", "start", "end")]
  )
  pairs <- pairs |>
    dplyr::left_join(nodes[c("trait", "angle")], by="trait") |>
    dplyr::left_join(source_sectors, by=c("field"="family")) |>
    # Each sign has its own fan, ordered clockwise by correlation magnitude.
    dplyr::arrange(field, sign, magnitude, angle) |>
    dplyr::group_by(field, sign) |>
    dplyr::mutate(from_angle=end - (end-start) * (dplyr::row_number()-.5) / dplyr::n()) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      to_angle=angle + (match(field, fields)-2) * .18,
      width=2.4 * magnitude, opacity=ifelse(highlighted, .90, .19)
    ) |>
    dplyr::arrange(magnitude) |>
    dplyr::mutate(edge=dplyr::row_number())

  polar <- function(degrees, radius=1) {
    data.frame(x=radius*cos(degrees*pi/180), y=radius*sin(degrees*pi/180))
  }
  arc_points <- function(sectors) {
    dplyr::bind_rows(lapply(seq_len(nrow(sectors)), function(i) {
      data.frame(family=sectors$family[i], polar(seq(sectors$start[i], sectors$end[i], length.out=65)))
    }), .id="sector")
  }
  from <- polar(pairs$from_angle, .978)
  to <- polar(pairs$to_angle, .985)
  # Cubic curves with inward control points separate each fan from the circle.
  t <- seq(0, 1, length.out=55)
  start_weight <- (1-t)^3 + .28*3*(1-t)^2*t
  end_weight <- t^3 + .28*3*(1-t)*t^2
  paths <- data.frame(
    pairs[rep(seq_len(nrow(pairs)), each=length(t)), c("edge","field","sign","width","opacity")],
    x=as.vector(outer(start_weight, from$x) + outer(end_weight, to$x)),
    y=as.vector(outer(start_weight, from$y) + outer(end_weight, to$y))
  )

  # Set each glyph tangent to the ring, spacing it by its width in the export font.
  arc_text <- function(label, center, radius, color, size) {
    glyph <- strsplit(label, "", fixed=TRUE)[[1]]
    width <- systemfonts::string_width(glyph, family=font, weight="bold", size=size*72/25.4)
    clockwise <- if (center %% 360 < 180) -1 else 1
    offset <- (cumsum(width) - width/2 - sum(width)/2) / (radius*128) * 180/pi
    angle <- center + clockwise*offset
    data.frame(glyph, polar(angle, radius), rotation=(angle + clockwise*90 + 180) %% 360 - 180,
      color, size)
  }
  headings <- dplyr::bind_rows(
    arc_text("SCLQTs", 90, 1.34, "Heading", 3.65),
    arc_text("Particles", (164+229)/2, 1.34, "Heading", 3.65),
    arc_text("Lipid components", (252+379)/2, 1.51, "Heading", 3.65),
    dplyr::bind_rows(lapply(seq_len(nrow(source_sectors)), function(i) {
      x <- source_sectors[i, ]
      arc_text(field_names[[x$family]], (x$start+x$end)/2, 1.12, x$family, 2.95)
    })),
    dplyr::bind_rows(lapply(seq_len(nrow(target_sectors)), function(i) {
      x <- target_sectors[i, ]
      radius <- if (x$type == "Lipid components") 1.38 else 1.225
      arc_text(x$family, (x$start+x$end)/2, radius, x$family, 2.7)
    })),
    dplyr::bind_rows(lapply(which(component_sectors$subclass %in% size_order), function(i) {
      x <- component_sectors[i, ]
      arc_text(x$subclass, (x$start+x$end)/2, 1.275, x$family, 2.12)
    }))
  )
  node_marks <- cbind(nodes, polar(nodes$angle, 1))
  # Stagger the dense component labels and use a fine leader for outer labels.
  node_text <- nodes |>
    dplyr::group_by(type, family) |>
    dplyr::mutate(outer=type == "Lipid components" & dplyr::row_number() %% 2L == 0L) |>
    dplyr::ungroup()
  node_text <- cbind(node_text, polar(node_text$angle, ifelse(node_text$outer, 1.18, 1.05)))
  leader_start <- polar(node_text$angle, 1.021)
  leader_end <- polar(node_text$angle, 1.159)
  node_text <- cbind(node_text, x_start=leader_start$x, y_start=leader_start$y,
    x_end=leader_end$x, y_end=leader_end$y)
  node_text$rotation <- (node_text$angle + 90) %% 180 - 90
  node_text$hjust <- as.integer(cos(node_text$angle*pi/180) < 0)

  circle_plot <- function(link_sign, title) {
    panel_pairs <- dplyr::filter(pairs, sign == link_sign)
    active_nodes <- dplyr::semi_join(node_marks, panel_pairs, by="trait")
    selected <- dplyr::filter(panel_pairs, highlighted)
    marked_nodes <- dplyr::semi_join(active_nodes, selected, by="trait")
    text_nodes <- dplyr::semi_join(node_text, active_nodes, by="trait") |>
      dplyr::mutate(fontface=ifelse(trait %in% marked_nodes$trait, "bold", "plain"),
        text_color=ifelse(fontface == "bold", "#141414", "#505050"))

    ggplot2::ggplot() +
      ggplot2::geom_path(data=dplyr::filter(paths, sign == link_sign),
        ggplot2::aes(x,y,group=edge,colour=field,linewidth=width * if (link_sign == "Negative") 1.5 else 1,alpha=opacity),
        linetype=if (link_sign == "Negative") "dashed" else "solid",
        lineend="round", show.legend=FALSE) +
      ggplot2::geom_path(data=arc_points(target_arcs),
        ggplot2::aes(x,y,group=sector,colour=family), linewidth=2.5, alpha=.35) +
      ggplot2::geom_path(data=arc_points(source_sectors),
        ggplot2::aes(x,y,group=sector,colour=family), linewidth=3.4) +
      ggplot2::geom_point(data=active_nodes, ggplot2::aes(x,y,colour=family), size=.65) +
      ggplot2::geom_point(data=marked_nodes, ggplot2::aes(x,y,fill=family),
        shape=21, colour="white", stroke=.23, size=1.30) +
      ggplot2::geom_segment(data=dplyr::filter(text_nodes,outer),
        ggplot2::aes(x=x_start,y=y_start,xend=x_end,yend=y_end),
        linewidth=.13, colour="grey72") +
      ggplot2::geom_text(data=text_nodes,
        ggplot2::aes(x,y,label=label,angle=rotation,hjust=hjust,fontface=fontface),
        size=1.57, colour=text_nodes$text_color, family=font) +
      ggplot2::geom_text(data=headings, ggplot2::aes(x,y,label=glyph,angle=rotation,colour=color,size=size),
        fontface="bold", family=font) +
      ggplot2::scale_colour_manual(values=c(family_colors,TC="#FF69B4",Heading="#202020"), guide="none") +
      ggplot2::scale_fill_manual(values=family_colors, guide="none") +
      ggplot2::scale_linewidth_identity() + ggplot2::scale_alpha_identity() +
      ggplot2::scale_size_identity() +
      ggplot2::coord_fixed(xlim=c(-1.43,1.51), ylim=c(-1.43,1.46), expand=FALSE) +
      ggplot2::labs(title=title) + ggplot2::theme_void(base_family=font) +
      ggplot2::theme(
        plot.title=ggplot2::element_text(size=14, face="bold", margin=ggplot2::margin(b=8))
      )
  }
  positive <- circle_plot("Positive", "Positive correlations")
  negative <- circle_plot("Negative", "Negative correlations")

  # Offsets separate neighboring dots vertically without moving their r values.
  dot_data <- pairs |>
    dplyr::filter(strength_pair) |>
    dplyr::arrange(field, magnitude, trait) |>
    dplyr::group_by(field) |>
    dplyr::mutate(
      offset=((dplyr::row_number() * .618034) %% 1 - .5) * .64,
      field_label=factor(paste("SCLQT", field_names[as.character(field)]),
        levels=paste("SCLQT", unname(field_names[families])))
    ) |>
    dplyr::ungroup()
  extreme_labels <- dot_data |>
    dplyr::filter(highlighted) |>
    dplyr::arrange(field,r,trait) |>
    dplyr::group_by(field) |>
    dplyr::mutate(extreme_rank=dplyr::row_number(),
      side=ifelse(extreme_rank <= 2L, "left", "right")) |>
    dplyr::ungroup()
  dot_labels <- dplyr::bind_rows(
    dplyr::filter(extreme_labels, field != "HDL" | extreme_rank != 2L),
    dplyr::filter(dot_data, field == "HDL", trait == "S_HDL_P") |>
      dplyr::mutate(extreme_rank=NA_integer_, side="left")
  ) |>
    dplyr::mutate(label_x=magnitude + ifelse(side == "left", -.045, .045),
      label_y=offset,
      label_hjust=ifelse(side == "left", 1, 0))
  if (!all(table(dot_labels$field) == 4L) || !"S_HDL_P" %in% dot_labels$trait ||
      anyDuplicated(paste(dot_labels$field,dot_labels$trait))) {
    stop("Strength plot must have four distinct labels per family, including S_HDL_P.")
  }
  special_label <- dplyr::filter(dot_labels, field == "HDL", trait == "S_HDL_P")
  ordinary_labels <- dplyr::filter(dot_labels, !(field == "HDL" & trait == "S_HDL_P"))
  threshold <- .30
  dots <- ggplot2::ggplot(dot_data, ggplot2::aes(magnitude,offset,colour=field,shape=sign)) +
    ggplot2::annotate("rect", xmin=0, xmax=threshold, ymin=-Inf, ymax=Inf, fill="grey93") +
    ggplot2::geom_vline(xintercept=threshold, linetype="dashed", colour="grey35", linewidth=.5) +
    ggplot2::geom_point(ggplot2::aes(alpha=magnitude >= threshold), size=1.75, stroke=.65) +
    ggplot2::geom_point(data=ordinary_labels, size=2.55, stroke=.8) +
    ggplot2::geom_point(data=special_label, colour="white", size=5.6, stroke=1.4) +
    ggplot2::geom_point(data=special_label, size=4.2, stroke=1.15) +
    ggplot2::geom_text(data=ordinary_labels, ggplot2::aes(x=label_x,y=label_y,label=trait,hjust=label_hjust),
      inherit.aes=FALSE, colour="black", size=3.05, fontface="bold", family=font) +
    ggplot2::geom_text(data=special_label, ggplot2::aes(x=label_x,y=label_y,label=trait,hjust=label_hjust),
      inherit.aes=FALSE, colour=family_colors[["HDL"]], size=4.575, fontface="bold", family=font) +
    ggplot2::facet_grid(field_label~.) +
    ggplot2::scale_x_continuous(limits=c(-.30,1), breaks=c(0,threshold,.5,.75,1),
      labels=c("0","0.30","0.50","0.75","1"), expand=ggplot2::expansion(add=.025)) +
    ggplot2::scale_y_continuous(limits=c(-.70,.95), breaks=NULL, expand=c(0,0)) +
    ggplot2::scale_colour_manual(values=family_colors, guide="none") +
    ggplot2::scale_alpha_manual(values=c(`FALSE`=.48, `TRUE`=.78), guide="none") +
    ggplot2::scale_shape_manual(values=c(Positive=16, Negative=1), breaks=c("Positive","Negative")) +
    ggplot2::guides(shape=ggplot2::guide_legend(override.aes=list(colour="grey25",alpha=1,size=2.8))) +
    ggplot2::labs(title="Correlation strength", subtitle="Matching SCLQT and NMR subclasses · Shaded: |r| < 0.30",
      x="Pearson |r|", y=NULL, shape=NULL) +
    theme_publication(base_size=10, legend_position="bottom") +
    ggplot2::theme(
      axis.line.y=ggplot2::element_blank(),
      strip.background=ggplot2::element_blank(),
      strip.text.y=ggplot2::element_text(angle=0, face="bold", hjust=0, size=9),
      strip.placement="outside", panel.spacing.y=grid::unit(5,"pt"),
      plot.title=ggplot2::element_text(size=13), plot.subtitle=ggplot2::element_text(size=9),
      legend.margin=ggplot2::margin(0,0,0,0)
    )

  overview <- patchwork::wrap_plots(positive, negative, dots, widths=c(1,1,.80)) +
    patchwork::plot_annotation(
      title="SCLQT and NMR correlations",
      caption=paste("Circle link width shows |r|. Dashed links are negative.",
        "The strength plot labels four traits per family; HDL includes S_HDL_P.",
        "The 12 signed extrema have larger endpoints on the circles."),
      theme=ggplot2::theme(
        plot.title=ggplot2::element_text(family=font, face="bold", size=21),
        plot.caption=ggplot2::element_text(family=font, size=9, hjust=0),
        plot.margin=ggplot2::margin(12,14,10,14)
      )
    )
  list(positive = positive, negative = negative, strength = dots, overview = overview)
}
