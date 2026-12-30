# Plot protistan bipartite networks under control and warming conditions

library(ggplot2)

# Input files
network.file <- "mother_networks_signed.rds"
annotation.file <- "node_trophic_assignments.csv"
icons.file <- "icon_vectors.rds"
output_dir <- "."

network <- readRDS(network.file)
annotation <- read.csv(annotation.file)
consumer_icons <- readRDS(icons.file)

# Network layout and colours
inner_radius <- 0.60
palette <- c(Fungivores = "#278F8D", Bacterivores = "#D95F59", Omnivores = "#8966B4",
             "Nematode parasites" = "#C38A21", Fungi = "#559843", Bacteria = "#3687C7",
             Archaea = "#775AA4", Nematodes = "#D48D23")
panel_x <- c(ctrl = 0, W = 2.77)
panel_title <- c(ctrl = "Control", W = "Warming")
partner_groups <- c(Bac = "Bacteria", Fungi = "Fungi", Arc = "Archaea", Nem = "Nematodes")

# Angles are measured counterclockwise from the positive x-axis, in degrees.
# The wider bacterial sector is identical in both panels.
sectors <- data.frame(
  group = names(palette),
  radius = rep(c(inner_radius, 1), each = 4),
  start = c(-103, 82, -13, 169, -115, 100, -56, 168),
  end = c(-166, -2, -87, 99, -183, -47, -105, 109),
  point_mm = c(1.00, .48, .84, .97, .83, .31, .71, .80),
  label_x = c(-.268, .279, .268, -.29, -1.04, 1.04, .94, -1.04),
  label_y = c(-.30, .18, -.30, .18, -1.105, 1.015, -1.105, 1.015),
  icon_x = c(-.27, .27, .27, -.27, -1.04, 1.04, .92, -1.04),
  icon_y = c(-.112, .36, -.112, .36, -.91, .80, -.91, .74),
  icon_span = c(.24, .24, .24, .24, .25, .24, .23, .26),
  label = c("Fungivores", "Bacterivores", "Omnivores", "Nematode\nparasites",
            "Fungi", "Bacteria", "Archaea", "Nematodes")
)

# Helper functions
format_n <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
radians <- function(degrees) degrees * pi / 180

# Prepare nodes, links and labels for each treatment
prepare_panel <- function(key) {
  matrix <- network[[key]]
  consumers <- rownames(matrix)
  resources <- colnames(matrix)
  ann <- annotation[annotation$treatment == key, ]
  stopifnot(setequal(ann$node, consumers), !anyDuplicated(ann$node),
            !anyDuplicated(c(consumers, resources)), all(is.finite(matrix)))
  resource_prefix <- sub("^(Bac|Fungi|Arc|Nem).*", "\\1", resources)
  nodes <- data.frame(
    id = c(consumers, resources),
    group = c(ann$display_group[match(consumers, ann$node)],
              unname(partner_groups[resource_prefix]))
  )
  sector <- match(nodes$group, sectors$group)
  stopifnot(!anyNA(sector), identical(sectors$radius[sector] == inner_radius,
                                     nodes$id %in% consumers))
  nodes$theta <- NA_real_
  radius <- sectors$radius[sector]
  nodes$row <- 1L
  for (i in seq_len(nrow(sectors))) {
    idx <- which(sector == i)
    idx <- idx[order(nodes$id[idx], method = "radix")]
    span <- sectors$end[i] - sectors$start[i]
    arc <- abs(radians(span)) * sectors$radius[i]
    rows <- max(1L, ceiling(length(idx) * .024 / arc))
    nodes$row[idx] <- (seq_along(idx) - 1L) %% rows + 1L
    pos <- (seq_along(idx) - 0.5) / length(idx)
    nodes$theta[idx] <- radians(sectors$start[i] + pos * span)
    direction <- if (i <= 4) -1 else 1
    radius[idx] <- radius[idx] + direction * .028 * (nodes$row[idx] - 1)
  }
  nodes$radius <- radius
  message(key, " node rows: ", paste(paste(sectors$group, tapply(nodes$row, sector, max), sep = "="), collapse = ", "))
  nodes$x <- unname(panel_x[key]) + radius * cos(nodes$theta)
  nodes$y <- radius * sin(nodes$theta)
  nodes$point_mm <- ifelse(sectors$point_mm[sector] < .5, 2.02, 2.46)

  index <- which(matrix != 0, arr.ind = TRUE)
  stopifnot(nrow(index) == sum(matrix != 0), !anyNA(nodes$theta))
  edges <- data.frame(
    source = index[, 1L], target = length(consumers) + index[, 2L],
    rho = matrix[index]
  )

  labels <- sectors
  labels$label_x <- labels$label_x + unname(panel_x[key])
  labels$icon_x <- labels$icon_x + unname(panel_x[key])
  labels$n <- tabulate(sector, nbins = nrow(sectors))
  labels$count_y <- labels$label_y - ifelse(labels$group == "Nematode parasites", .125, .090)
  summary <- data.frame(
    treatment = key, x = unname(panel_x[key]), title = unname(panel_title[key]),
    consumer = length(consumers), resource = length(resources), links = nrow(index)
  )
  list(nodes = nodes, edges = edges, labels = labels, summary = summary)
}

# Match the icon hue to each class while retaining the shading of the supplied vectors.
shift_icon_hue <- function(colors, from, to) {
  hue <- function(x) grDevices::rgb2hsv(grDevices::col2rgb(x))[1L, ]
  original <- unique(colors)
  hsv <- grDevices::rgb2hsv(grDevices::col2rgb(original))
  shifted <- grDevices::hsv((hsv[1L, ] + hue(to) - hue(from)) %% 1, hsv[2L, ], hsv[3L, ])
  shifted[match(colors, original)]
}

# Position biological icons
position_icons <- function(labels, illustrations) {
  polygons <- paths <- vector("list", nrow(labels))
  for (i in seq_len(nrow(labels))) {
    label <- labels[i, ]
    group <- label$group
    approved_parasite <- group == "Nematode parasites"
    icon_set <- if (approved_parasite) consumer_icons else illustrations
    p <- icon_set$polygons[icon_set$polygons$kind == group, ]
    d <- icon_set$paths[icon_set$paths$kind == group, ]
    if (approved_parasite) {
      p$fill <- shift_icon_hue(p$fill, icon_set$palette[[group]], palette[[group]])
      d$col <- shift_icon_hue(d$col, icon_set$palette[[group]], palette[[group]])
    }
    x_range <- range(c(p$x, d$x))
    y_range <- range(c(p$y, d$y))
    scale <- label$icon_span / max(diff(x_range), diff(y_range))
    p$x <- label$icon_x + (p$x - mean(x_range)) * scale
    p$y <- label$icon_y + (p$y - mean(y_range)) * scale
    d$x <- label$icon_x + (d$x - mean(x_range)) * scale
    d$y <- label$icon_y + (d$y - mean(y_range)) * scale
    if (nrow(p)) p$id <- paste(i, p$id, sep = "_")
    d$id <- paste(i, d$id, sep = "_")
    polygons[[i]] <- p
    paths[[i]] <- d
  }
  list(polygons = do.call(rbind, polygons), paths = do.call(rbind, paths))
}

# Silhouettes from the earlier biological-icons trophic figure.
make_organism_icons <- function(palette) {
  kinds <- setdiff(names(palette), "Nematode parasites")
  stopifnot(all(kinds %in% names(palette)))
  polygons <- list()
  paths <- list()
  theta <- seq(0, 2 * pi, length.out = 120)

  tint <- function(colour, fraction) {
    channels <- grDevices::col2rgb(colour)[, 1] / 255
    grDevices::rgb(matrix(channels * (1 - fraction) + fraction, nrow = 1L))
  }

  draw_icon <- function(kind) {
    colour <- palette[[kind]]
    dark <- grDevices::rgb(matrix(grDevices::col2rgb(colour)[, 1] * .62 / 255,
                                nrow = 1L))
    light <- tint(colour, .63)

    stroke <- function(x, y, col = dark, width = .25) {
      id <- length(paths) + 1L
      paths[[id]] <<- data.frame(x, y, col, width, id, kind)
    }

    fill <- function(x, y, col = light) {
      id <- length(polygons) + 1L
      polygons[[id]] <<- data.frame(x, y, fill = col, id, kind)
    }

    oval <- function(cx, cy, rx, ry, col = light) {
      x <- cx + rx * cos(theta)
      y <- cy + ry * sin(theta)
      fill(x, y, col)
      stroke(x, y, width = .18)
    }

    bezier <- function(start, control1, control2, end, width) {
      t <- seq(0, 1, length.out = 60)
      xy <- outer((1 - t)^3, start) + outer(3 * (1 - t)^2 * t, control1) +
        outer(3 * (1 - t) * t^2, control2) + outer(t^3, end)
      stroke(xy[, 1], xy[, 2], width = width)
    }

    if (kind == "Fungivores") {
      # Amoeboid silhouette with a fungal fragment inside a food vacuole.
      radius <- 1 + .13 * sin(4 * theta) + .07 * cos(7 * theta)
      x <- .67 * radius * cos(theta)
      y <- .59 * radius * sin(theta)
      fill(x, y)
      stroke(x, y, width = .34)
      oval(-.20, -.10, .22, .22, tint(colour, .25))
      oval(-.20, -.10, .075, .075, dark)
      oval(.23, .16, .24, .23, tint(colour, .90))
      stroke(c(.11, .25, .36), c(.10, .18, .29), "#715B3F", .65)
      stroke(c(.25, .22), c(.18, .36), "#715B3F", .50)
    } else if (kind == "Bacterivores") {
      # Flagellate silhouette with two flagella and small food vacuoles.
      x <- .50 * cos(theta) * (1 + .2 * sin(theta))
      y <- .75 * sin(theta)
      fill(x, y)
      stroke(x, y, width = .33)
      oval(-.10, .05, .20, .23, tint(colour, .20))
      oval(-.10, .05, .065, .08, dark)
      oval(.18, -.28, .12, .13, tint(colour, .88))
      oval(.18, -.28, .05, .035, dark)
      oval(.05, .38, .07, .06, tint(colour, .25))
      bezier(c(.05, .73), c(.65, 1.3), c(1.2, .15), c(1.22, .75), .20)
      bezier(c(.12, .71), c(-.65, 1.2), c(-.95, .5), c(-.8, .2), .20)
    } else if (kind == "Omnivores") {
      # Lobose amoeboid silhouette with several food vacuoles.
      radius <- 1 + .20 * sin(5 * theta) + .14 * cos(3 * theta)
      x <- .66 * radius * cos(theta)
      y <- .60 * radius * sin(theta)
      fill(x, y)
      stroke(x, y, width = .35)
      oval(-.18, -.07, .23, .24, tint(colour, .18))
      oval(-.18, -.07, .08, .085, dark)
      for (center in list(c(.25, .23), c(.32, -.25), c(-.35, .30))) {
        oval(center[1], center[2], .10, .09, tint(colour, .86))
        oval(center[1], center[2], .05, .035, tint(colour, .15))
      }
    } else if (kind == "Fungi") {
      # Septate, branching hyphae.
      branches <- list(
        rbind(c(-.65, -.75), c(-.35, -.18), c(-.1, .20), c(.1, .76)),
        rbind(c(-.35, -.18), c(.14, -.05), c(.66, .32)),
        rbind(c(-.1, .20), c(-.6, .45), c(-.83, .74)),
        rbind(c(.1, .76), c(.40, .92)),
        rbind(c(.14, -.05), c(.52, -.40), c(.85, -.46))
      )
      for (branch in branches) {
        stroke(branch[, 1], branch[, 2], tint(colour, .3), 1)
        stroke(branch[, 1], branch[, 2], light, .47)
      }
      for (septa in list(c(-.45, -.36), c(-.15, .08), c(.05, .53), c(.47, .18))) {
        stroke(septa[1] + c(-.07, .07), septa[2] + c(.04, -.04), dark, .2)
      }
    } else if (kind == "Bacteria") {
      # Rod-shaped cell with an envelope, nucleoid and polar flagella.
      x <- .67 * cos(theta)
      y <- .34 * sin(theta)
      angle <- -.45
      x_rot <- x * cos(angle) - y * sin(angle)
      y_rot <- x * sin(angle) + y * cos(angle)
      fill(x_rot, y_rot)
      stroke(x_rot, y_rot, width = .35)
      stroke(.88 * x_rot, .80 * y_rot, tint(colour, .2), .18)
      nucleoid <- seq(-.35, .35, length.out = 80)
      stroke(nucleoid, .06 * sin(nucleoid * 34), tint(colour, .05), .3)
      for (x_center in c(-.35, -.12, .12, .35)) {
        oval(x_center, .18, .025, .025, dark)
      }
      bezier(c(.58, -.27), c(1.05, -.9), c(.9, .26), c(1.35, -.25), .22)
      bezier(c(.58, -.20), c(.96, -.62), c(1.15, .45), c(1.40, .10), .18)
    } else if (kind == "Archaea") {
      # Coccoid cell with layered envelope and dispersed inclusions.
      oval(0, 0, .62, .64, tint(colour, .4))
      oval(0, 0, .52, .54, light)
      for (center in list(c(-.2, .15), c(.16, .28), c(.25, -.23), c(-.25, -.25))) {
        oval(center[1], center[2], .08, .06, tint(colour, .15))
      }
      nucleoid <- seq(-.22, .22, length.out = 60)
      stroke(nucleoid, .1 * sin(nucleoid * 24), dark, .18)
    } else {
      # Curved body with tapered ends and a central gut line.
      t <- seq(0, 1, length.out = 160)
      x <- .85 * cos(1.72 * pi * t + .1)
      y <- .74 * sin(1.72 * pi * t + .1)
      dx <- c(diff(x), tail(diff(x), 1))
      dy <- c(diff(y), tail(diff(y), 1))
      speed <- sqrt(dx^2 + dy^2)
      radius <- .105 * sin(pi * t)^.65
      offset_x <- -radius * dy / speed
      offset_y <- radius * dx / speed
      body_x <- c(x + offset_x, rev(x - offset_x))
      body_y <- c(y + offset_y, rev(y - offset_y))
      fill(body_x, body_y, tint(colour, .55))
      stroke(body_x, body_y, dark, .28)
      stroke(x, y, tint(colour, .05), .18)
    }
  }

  invisible(lapply(kinds, draw_icon))
  list(polygons = do.call(rbind, polygons), paths = do.call(rbind, paths))
}

# Assemble the network figure
draw_plot <- function(nodes, labels, summaries, icons, edge_layers) {
  summaries$heading <- sprintf(
    'bold("%s")~"("*italic(n)~"="~"%s;"~italic(L)~"="~"%s"*")"',
    summaries$title, format_n(summaries$consumer + summaries$resource),
    format_n(summaries$links)
  )
  ggplot() +
    edge_layers +
    geom_point(data = nodes, aes(x, y, colour = I(unname(palette[group])), size = I(point_mm)),
               shape = 16, stroke = 0) +
    geom_polygon(data = icons$polygons, aes(x, y, group = id, fill = I(fill)), colour = NA) +
    geom_path(data = icons$paths, aes(x, y, group = id, colour = I(col), linewidth = I(width * .48)),
              lineend = "round", linejoin = "round") +
    geom_text(data = labels, aes(label_x, label_y, label = label),
              family = "sans", size = 6.32, fontface = "bold", lineheight = .92,
              colour = "#1D2936") +
    geom_text(data = labels, aes(label_x, count_y, label = paste0("(n = ", n, ")")),
              family = "sans", size = 5.70, colour = "#344355") +
    geom_text(data = summaries, aes(x, 1.205, label = heading),
              family = "sans", colour = "#111111", size = 7.2, parse = TRUE) +
    coord_equal(xlim = c(-1.40, 4.17), ylim = c(-1.275, 1.325), expand = FALSE) +
    theme_void(base_family = "sans") +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(1, 2, 1, 2, unit = "mm"))
}

# One angular guide per guild pair, shared across treatments.
# Align the left-hand routes with their matching consumer and resource sectors.
lanes <- data.frame(
  consumer = c("Omnivores", "Omnivores", "Omnivores", "Bacterivores",
               "Fungivores", "Nematode parasites", "Bacterivores"),
  resource = c("Fungi", "Bacteria", "Archaea", "Archaea",
               "Fungi", "Nematodes", "Bacteria"),
  start = c(-81, -27, -57, 12, -140, 135, 47),
  early = c(-105, -22, -62, 2, -145, 136, 47),
  late = c(-129, -3, -72, -46, -151, 139, 39),
  end = c(-135, 16, -82, -70, -153, 141, 34),
  resource_wrap = rep(0, 7)
)

ease <- function(t) {
  t <- pmin(1, pmax(0, t))
  t^2 * (3 - 2 * t)
}

check_radii <- function(x, y, min_allowed = inner_radius, max_allowed = 1) {
  x0 <- x[, -ncol(x), drop = FALSE]
  y0 <- y[, -ncol(y), drop = FALSE]
  dx <- x[, -1L, drop = FALSE] - x0
  dy <- y[, -1L, drop = FALSE] - y0
  segment_sq <- dx^2 + dy^2
  closest <- pmin(1, pmax(0, -(x0 * dx + y0 * dy) / pmax(segment_sq, 1e-24)))
  min_radius <- min(sqrt((x0 + closest * dx)^2 + (y0 + closest * dy)^2))
  stopifnot(min_radius >= min_allowed - 1e-9, max(sqrt(x^2 + y^2)) <= max_allowed + 1e-9)
}

pair_id <- function(consumer, resource) paste(consumer, resource, sep = " | ")

# Calculate bundled edge coordinates
edge_geometry <- function(panel, pooled_counts, key) {
  nodes <- panel$nodes
  e <- panel$edges
  pairs <- pair_id(nodes$group[e$source], nodes$group[e$target])
  lane_ids <- pair_id(lanes$consumer, lanes$resource)
  stopifnot(setequal(pairs, lane_ids), all(is.finite(e$rho)), all(e$rho != 0))
  t <- seq(0, 1, length.out = 97)
  radius <- inner_radius + (1 - inner_radius) * t
  guide_envelope <- sin(pi * t)^2
  edge_paths <- vector("list", nrow(lanes))

  for (i in seq_len(nrow(lanes))) {
    lane <- lanes[i, ]
    rows <- which(pairs == lane_ids[i])
    n <- length(rows)
    shape <- splinefun(
      c(0, .32, .71, 1), radians(c(lane$start, lane$early, lane$late, lane$end)),
      method = "monoH.FC"
    )
    route_angle <- shape(t)

    # Use the normal to the shared route to spread individual edges and set band width.
    center_x <- radius * cos(route_angle)
    center_y <- radius * sin(route_angle)
    slope <- shape(t, deriv = 1)
    dr <- 1 - inner_radius
    tx <- dr * cos(route_angle) - radius * sin(route_angle) * slope
    ty <- dr * sin(route_angle) + radius * cos(route_angle) * slope
    normal_x <- -ty / sqrt(tx^2 + ty^2)
    normal_y <- tx / sqrt(tx^2 + ty^2)

    in_idx <- e$source[rows]
    out_idx <- e$target[rows]
    in_angle <- nodes$theta[in_idx]
    out_angle <- nodes$theta[out_idx] + radians(lane$resource_wrap)
    direction_rank <- rank(in_angle + out_angle, ties.method = "first")
    relative_order <- 2 * (direction_rank - .5) / n - 1
    spread <- (.019 + .027 * sqrt(pooled_counts[[lane_ids[i]]] / max(pooled_counts))) *
      relative_order
    angle <- matrix(route_angle, nrow = n, ncol = length(t), byrow = TRUE) +
      outer(in_angle - route_angle[1L], 1 - ease(t / .42)) +
      outer(out_angle - tail(route_angle, 1L), ease((t - .58) / .42))
    radius_by_edge <- matrix(radius, nrow = n, ncol = length(t), byrow = TRUE) +
      outer(nodes$radius[in_idx] - inner_radius, 1 - ease(t / .20)) +
      outer(nodes$radius[out_idx] - 1, ease((t - .80) / .20))
    x <- cos(angle) * radius_by_edge + outer(spread, normal_x * guide_envelope)
    y <- sin(angle) * radius_by_edge + outer(spread, normal_y * guide_envelope)
    x_panel <- unname(panel_x[key])
    check_radii(x, y, min(nodes$radius[in_idx]), max(nodes$radius[out_idx]))
    stopifnot(
      max(abs(x[, 1L] + x_panel - nodes$x[in_idx])) < 1e-9,
      max(abs(y[, 1L] - nodes$y[in_idx])) < 1e-9,
      max(abs(x[, length(t)] + x_panel - nodes$x[out_idx])) < 1e-9,
      max(abs(y[, length(t)] - nodes$y[out_idx])) < 1e-9
    )
    alpha <- min(.26, .24 * sqrt(44 / pooled_counts[[lane_ids[i]]]))
    edge_paths[[i]] <- data.frame(
      id = rep(paste(key, rows, sep = "_"), times = length(t)),
      x = as.vector(x) + x_panel, y = as.vector(y), alpha = alpha,
      sample = rep(seq_along(t), each = n), consumer = lane$consumer, resource = lane$resource
    )


  }

  paths <- do.call(rbind, edge_paths)
  stopifnot(length(unique(paths$id)) == nrow(e))
  paths
}

# Edge colour gradients
resource_ink <- c(Fungi = "#528863", Bacteria = "#437EAD",
                  Archaea = "#8264A2", Nematodes = "#B58A41")
consumer_ink <- c(Fungivores = "#488F8D", Bacterivores = "#B85D60",
                  Omnivores = "#8B6DA8", "Nematode parasites" = "#B38D49")

mix_ink <- function(from, to, fraction) {
  a <- grDevices::col2rgb(from) / 255
  b <- grDevices::col2rgb(to) / 255
  rgb <- sweep(a, 2L, 1 - fraction, "*") + sweep(b, 2L, fraction, "*")
  grDevices::rgb(rgb[1L, ], rgb[2L, ], rgb[3L, ])
}

gradient_paths <- function(paths) {
  # Keep all 97 vertices. Adjacent colour sections share a boundary vertex.
  breaks <- seq(1L, 97L, by = 8L)
  pieces <- lapply(seq_len(length(breaks) - 1L), function(i) {
    section <- paths[paths$sample >= breaks[i] & paths$sample <= breaks[i + 1L], ]
    midpoint <- (mean(breaks[c(i, i + 1L)]) - 1) / 96
    target <- unname(resource_ink[section$resource])
    section$ink <- mix_ink(unname(consumer_ink[section$consumer]), target,
                           ease(midpoint))
    section$piece <- paste(section$id, i, sep = "__")
    section
  })
  do.call(rbind, pieces)
}

# Draw control and warming networks
panels <- setNames(lapply(names(panel_x), prepare_panel), names(panel_x))
# Combine the two treatment panels
nodes <- do.call(rbind, lapply(panels, "[[", "nodes"))
labels <- do.call(rbind, lapply(panels, "[[", "labels"))
summaries <- do.call(rbind, lapply(panels, "[[", "summary"))
icons <- position_icons(labels, make_organism_icons(palette))

# Calculate edge widths and paths using shared treatment settings
lane_ids <- pair_id(lanes$consumer, lanes$resource)
pair_counts <- vapply(panels, function(p) {
  keys <- pair_id(p$nodes$group[p$edges$source], p$nodes$group[p$edges$target])
  stopifnot(setequal(keys, lane_ids))
  tabulate(match(keys, lane_ids), nbins = length(lane_ids))
}, integer(length(lane_ids)))
max_counts <- setNames(apply(pair_counts, 1, max), lane_ids)
paths <- do.call(rbind, Map(edge_geometry, panels,
                           MoreArgs = list(pooled_counts = max_counts),
                           key = names(panels)))
stopifnot(nrow(paths) == 97 * 1938L, length(unique(paths$id)) == 1938L)
gradient <- gradient_paths(paths)
edge_layer <- geom_path(
  data = gradient, aes(x, y, group = piece, colour = I(ink), alpha = I(alpha)),
  linewidth = .085, lineend = "round", linejoin = "round"
)
plot <- draw_plot(nodes, labels, summaries, icons, list(edge_layer))

# Export the figure
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(output_dir, "gradient_large_labels")
ggsave(paste0(stem, ".png"), plot, width = 380, height = 179, units = "mm",
       dpi = 300, device = ragg::agg_png, bg = "white")
ggsave(paste0(stem, ".pdf"), plot, width = 380, height = 179, units = "mm",
       device = grDevices::pdf, useDingbats = FALSE, bg = "white")
ggsave(paste0(stem, ".svg"), plot, width = 380, height = 179, units = "mm",
       device = svglite::svglite, bg = "white")
print(summaries[c("title", "consumer", "resource", "links")], row.names = FALSE)
