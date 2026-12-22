# ggplot2 plot methods ----------------------------------------------------------
#
# All maps share the same design: a slopeshade base layer (greyscale slope,
# flat = white, steep = black) with the result overlaid semi-transparently.
# Plotting is decoupled from computation: every method can be re-invoked with
# different settings without recomputing anything, and returns a ggplot object
# that can be customised further with the usual ggplot2 syntax.

# Downsample a raster for plotting (keeps original values)
.thin <- function(r, maxcell) {
  if (terra::ncell(r) > maxcell) {
    r <- terra::spatSample(r, size = maxcell, method = "regular", as.raster = TRUE)
  }
  r
}

# Slopeshade base map
.base_map <- function(surface, maxcell = 4e5) {
  dtm <- .thin(.dtm_of(surface), maxcell)
  slp <- terra::terrain(dtm, v = "slope", unit = "degrees")
  v <- terra::values(slp, mat = FALSE)
  top <- stats::quantile(v, 0.99, na.rm = TRUE)
  if (!is.finite(top) || top <= 0) top <- 1
  s <- pmin(v / top, 1)
  cols <- rep(NA_character_, length(s))
  okk <- !is.na(s)
  cols[okk] <- grDevices::grey(1 - s[okk])
  # cells with elevation but undefined slope (DTM edges) shown as white
  cols[is.na(s) & !is.na(terra::values(dtm, mat = FALSE))] <- "#FFFFFF"
  img <- matrix(cols, nrow = terra::nrow(slp), ncol = terra::ncol(slp), byrow = TRUE)
  e <- terra::ext(slp)
  ggplot2::ggplot() +
    ggplot2::annotation_raster(img, xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4],
                               interpolate = FALSE) +
    ggplot2::geom_blank(data = data.frame(x = c(e[1], e[2]), y = c(e[3], e[4])),
                        ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::coord_equal(expand = FALSE) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text = ggplot2::element_text(size = 7))
}

# Raster layer to data frame for geom_raster
.rdf <- function(r, maxcell) {
  r <- .thin(r[[1]], maxcell)
  df <- terra::as.data.frame(r, xy = TRUE, na.rm = TRUE)
  names(df) <- c("x", "y", "value")
  attr(df, "res") <- terra::res(r)
  df
}

# Row subset that keeps the cell size attribute
.keep <- function(df, i) {
  res <- attr(df, "res")
  df <- df[i, , drop = FALSE]
  attr(df, "res") <- res
  df
}

# Single-hue sequential colour ramps (light to dark). Each starts at a step
# that remains visible on the white of flat ground in the slopeshade, so that
# even the lowest values can be seen, and overlays are drawn nearly opaque so
# that the map colours match the legend.
.ramps <- list(
  blue   = c("#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"),
  orange = c("#f9b896", "#f28c5c", "#eb6834", "#c4481a", "#8f300d"),
  aqua   = c("#8fdcbf", "#4fc79c", "#1baf7a", "#13855c", "#0b5c3f"),
  violet = c("#c2baf0", "#9d91e6", "#7a6cdc", "#6250d6", "#4a3aa7", "#2f2470"),
  red    = c("#f4a9a8", "#ec7a79", "#e34948", "#b8302f", "#7f1d1d"))
.seq_fill <- function(hue, name, limits = NULL) {
  ggplot2::scale_fill_gradientn(colours = .ramps[[hue]], name = name, limits = limits)
}

# Grid cells as tiles (robust to the floating-point irregularities that make
# geom_raster() warn about uneven intervals)
.geom_grid <- function(data, mapping, res, ...) {
  ggplot2::geom_tile(data = data, mapping = mapping, width = res[1], height = res[2], ...)
}

.pts_df <- function(p) {
  xy <- sf::st_coordinates(p)
  data.frame(x = xy[, 1], y = xy[, 2])
}

.add_points <- function(gg, p, colour = "black", fill = "yellow", size = 2.5) {
  gg + ggplot2::geom_point(data = .pts_df(p), ggplot2::aes(x = .data$x, y = .data$y),
                           shape = 21, colour = colour, fill = fill, size = size)
}

.lines_df <- function(l) {
  xy <- sf::st_coordinates(l)
  gcol <- if ("L2" %in% colnames(xy)) "L2" else "L1"
  data.frame(x = xy[, 1], y = xy[, 2], group = xy[, gcol])
}

#' Plot a visibility surface
#'
#' Draws the slopeshade (greyscale slope: flat = white, steep = black) of the
#' DTM, the base map of all sightlines plots.
#'
#' @param x a \code{sightlines_surface}.
#' @param maxcell maximum number of cells drawn (larger rasters are
#'   regularly subsampled for display only).
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @examples
#' plot(sl_surface(sl_volc()))
#' @export
plot.sightlines_surface <- function(x, maxcell = 4e5, ...) {
  .base_map(x, maxcell) + ggplot2::ggtitle("DTM (slopeshade)")
}

#' Plot a viewshed
#'
#' @param x a \code{sightlines_viewshed}.
#' @param layer \code{"visible"} (default), \code{"angle"} or \code{"offset"}.
#' @param observer index of the observer to display (default 1).
#' @param alpha opacity of the overlay, from 0 (invisible) to 1 (opaque);
#'   default 0.85, so that map colours closely match the legend.
#' @param maxcell maximum number of cells drawn.
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @examples
#' vs <- sl_viewshed(sl_surface(sl_volc()), c(2667620, 6479150))
#' plot(vs)
#' plot(vs, layer = "offset")
#' @export
plot.sightlines_viewshed <- function(x, layer = c("visible", "angle", "offset"),
                                     observer = 1, alpha = 0.85, maxcell = 4e5, ...) {
  layer <- match.arg(layer)
  r <- x[[layer]]
  if (is.null(r)) stop("Layer '", layer, "' was not computed.", call. = FALSE)
  if (observer > terra::nlyr(r)) stop("There are only ", terra::nlyr(r),
                                      " observers.", call. = FALSE)
  df <- .rdf(r[[observer]], maxcell)
  gg <- .base_map(x$surface, maxcell)
  if (layer == "visible") {
    df <- .keep(df, df$value == 1)
    gg <- gg + .geom_grid(data = df, res = attr(df, "res"), ggplot2::aes(x = .data$x, y = .data$y),
                                    fill = "#E66101", alpha = alpha) +
      ggplot2::ggtitle(paste0("Viewshed from observer ", observer),
                       paste0("visible area: ", .fmt(x$summary$visible_km2[observer]),
                              " km2 (orange)"))
  } else if (layer == "angle") {
    lim <- max(abs(df$value), na.rm = TRUE)
    gg <- gg + .geom_grid(data = df, res = attr(df, "res"), ggplot2::aes(x = .data$x, y = .data$y,
                                                            fill = .data$value), alpha = alpha) +
      ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                                    midpoint = 0, limits = c(-lim, lim),
                                    name = "degrees") +
      ggplot2::ggtitle(paste0("Angle above the horizon, observer ", observer),
                       "positive (red) = visible; negative (blue) = hidden")
  } else {
    gg <- gg + .geom_grid(data = .keep(df, df$value > 0), res = attr(df, "res"),
                                    ggplot2::aes(x = .data$x, y = .data$y,
                                                 fill = .data$value), alpha = alpha) +
      .seq_fill("red", "m") +
      ggplot2::ggtitle(paste0("Offset needed to be visible, observer ", observer),
                       "extra height a hidden target needs (visible cells uncoloured)")
  }
  .add_points(gg, x$observers[observer, ])
}

#' Plot a cumulative viewshed
#'
#' @param x a \code{sightlines_cumulative}.
#' @param layer \code{"count"} (default: number of observers that see each
#'   cell) or \code{"proportion"} (share of the observers).
#' @param alpha opacity of the overlay, from 0 (invisible) to 1 (opaque);
#'   default 0.85, so that map colours closely match the legend.
#' @param show_observers logical; draw the observers (default \code{TRUE}).
#' @param maxcell maximum number of cells drawn.
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @examples
#' surf <- sl_surface(sl_volc(), algorithm = "r2")   # fast engine
#' set.seed(1)
#' plot(sl_cumulative(surf, sl_points_in(surf, n = 4)))
#' @export
plot.sightlines_cumulative <- function(x, layer = c("count", "proportion"),
                                       alpha = 0.85, show_observers = TRUE,
                                       maxcell = 4e5, ...) {
  layer <- match.arg(layer)
  df <- .rdf(x[[layer]], maxcell)
  df <- .keep(df, df$value > 0)
  lab <- if (layer == "count") "observers\nseeing\nthe cell" else "share of\nobservers\nseeing\nthe cell"
  gg <- .base_map(x$surface, maxcell) +
    .geom_grid(data = df, res = attr(df, "res"), ggplot2::aes(x = .data$x, y = .data$y,
                                                 fill = .data$value), alpha = alpha) +
    .seq_fill("blue", lab) +
    ggplot2::ggtitle(paste0("Cumulative viewshed (", x$n, " observers)"),
                     paste0(if (layer == "count") "number" else "proportion",
                            " of observers from which each cell is visible ",
                            "(observers' own cells included)"))
  if (isTRUE(show_observers)) gg <- .add_points(gg, x$observers, size = 1.8)
  gg
}

#' Plot a fuzzy viewshed
#'
#' Maps visual clarity (Fisher's fuzzy viewshed): the combined clarity of all
#' observers, or the clarity seen by one observer.
#'
#' @param x a \code{sightlines_fuzzy}.
#' @param observer \code{NULL} (default) for the combined clarity, or the
#'   index of one observer (requires \code{per_observer = TRUE} in
#'   \code{\link{sl_fuzzy}}).
#' @param alpha opacity of the overlay, from 0 (invisible) to 1 (opaque);
#'   default 0.85, so that map colours closely match the legend.
#' @param show_observers logical; draw the observers (default \code{TRUE}).
#' @param maxcell maximum number of cells drawn.
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @examples
#' surf <- sl_surface(sl_volc())
#' plot(sl_fuzzy(surf, c(2667620, 6479150), b1 = 100, b2 = 150))
#' @export
plot.sightlines_fuzzy <- function(x, observer = NULL, alpha = 0.85,
                                  show_observers = TRUE, maxcell = 4e5, ...) {
  p <- x$params
  if (is.null(observer)) {
    r <- x$clarity
    summed <- p$combine == "sum" && x$n > 1
    lab <- if (summed) "summed\nclarity\n(equivalent\nobservers)" else "clarity\n(0-1)"
    what <- if (x$n == 1) "clarity" else if (summed) "summed clarity of all observers" else
      "best clarity from any observer (fuzzy union)"
    pts <- x$observers
  } else {
    if (is.null(x$observer_clarity)) stop("Per-observer layers were not computed; ",
                                          "use per_observer = TRUE.", call. = FALSE)
    r <- x$observer_clarity[[observer]]
    summed <- FALSE; lab <- "clarity\n(0-1)"
    what <- paste("clarity, observer", observer)
    pts <- x$observers[observer, ]
  }
  df <- .rdf(r, maxcell)
  df <- .keep(df, df$value > 0)
  gg <- .base_map(x$surface, maxcell) +
    .geom_grid(data = df, res = attr(df, "res"), ggplot2::aes(x = .data$x, y = .data$y,
                                                 fill = .data$value), alpha = alpha) +
    .seq_fill("orange", lab,
                                  limits = if (summed) NULL else c(0, 1)) +
    ggplot2::ggtitle(paste0("Fuzzy viewshed: ", what),
                     paste0(.decay_label(p$decay), " decay: clarity 1 up to b1 = ",
                            format(round(p$b1), big.mark = ","),
                            ", 0.5 at ",
                            format(round(.half50(p$decay, p$b1, p$b2)), big.mark = ",")))
  if (isTRUE(show_observers)) gg <- .add_points(gg, pts, size = 1.8)
  gg
}

#' Plot a Monte Carlo test
#'
#' Histogram of the statistic computed on the random sets of locations (the
#' distribution expected if the null hypothesis were true), with the observed
#' value in red and the 5\% critical value(s) as dashed lines. The observed
#' value is significant at the 5\% level when it falls beyond a dashed line.
#'
#' @details
#' The number of bins follows the Freedman-Diaconis rule, limited to between 8
#' and 20 bins. Because the statistic can only take certain values (for
#' instance, a mean of counts over 10 targets moves in steps of 0.1), the bin
#' width is never narrower than that step, which avoids empty "comb-like"
#' gaps between bars.
#'
#' @param x a \code{sightlines_test}.
#' @param bins number of bins; \code{NULL} (default) for automatic choice.
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @examples
#' surf <- sl_surface(sl_volc(), algorithm = "r2")
#' set.seed(2)
#' cv <- sl_cumulative(surf, sl_points_in(surf, n = 5))
#' plot(sl_test(cv, nsim = 99))
#' @export
plot.sightlines_test <- function(x, bins = NULL, ...) {
  v <- x$null
  rng <- range(c(v, x$statistic))
  # smallest step between attainable values (lattice of the statistic)
  u <- sort(unique(round(v, 10)))
  step <- if (length(u) > 1) min(diff(u)) else 1
  if (is.null(bins)) {
    nb <- tryCatch(grDevices::nclass.FD(v), error = function(e) 10L)
    nb <- min(max(nb, 8L), 20L)
  } else {
    nb <- bins
  }
  bw <- max(diff(rng) / nb, step)
  if (!is.finite(bw) || bw <= 0) bw <- 1
  crit <- switch(x$alternative,
                 greater = stats::quantile(v, 0.95),
                 less = stats::quantile(v, 0.05),
                 two.sided = stats::quantile(v, c(0.025, 0.975)))
  df <- data.frame(value = v)
  ggplot2::ggplot(df, ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(binwidth = bw, boundary = x$statistic,
                            fill = "grey75", colour = "white") +
    ggplot2::geom_vline(xintercept = crit, colour = "black", linetype = "dashed",
                        linewidth = 0.8) +
    ggplot2::geom_vline(xintercept = x$statistic, colour = "#B2182B", linewidth = 1) +
    ggplot2::labs(x = paste0(x$stat.name, " ", x$layer, " at ", x$n,
                             " random locations"),
                  y = "number of simulations",
                  title = "Monte Carlo test of the cumulative viewshed",
                  subtitle = paste0("observed (red) = ", .fmt(x$statistic, 4),
                                    "; 5% critical value (dashed); p = ",
                                    format.pval(x$p.value, digits = 3),
                                    " (", x$alternative, ", ", x$nsim,
                                    " simulations)")) +
    ggplot2::theme_minimal()
}

#' Plot visibility along routes
#'
#' @param x a \code{sightlines_path}.
#' @param type \code{"map"} (default): the proportion of the route from which
#'   each cell is visible, with the route and its stations (coloured by
#'   exposure, if computed); \code{"profile"}: the number of \code{from}
#'   locations that see each station, against the distance along the route.
#' @param path index of the route (layer) to display on the map (default 1).
#' @param exposure how route stations are drawn on the map when \code{from}
#'   locations were given: \code{"binary"} (default), seen by at least one
#'   location (red) or by none (blue); \code{"count"}, coloured by the
#'   \emph{number} of locations that see the walker there (grey where none
#'   does), with each triangle sized by the share of the route that location
#'   overlooks.
#' @param alpha opacity of the overlay, from 0 (invisible) to 1 (opaque);
#'   default 0.85, so that map colours closely match the legend.
#' @param maxcell maximum number of cells drawn.
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @details
#' Which locations see which stretch is stored in the result:
#' \code{x$exposure} is a logical matrix (stations by \code{from}
#' locations), \code{x$stations$n_from} the number of locations seeing each
#' station, and \code{colSums(x$exposure)} the number of stations each
#' location sees.
#' @examples
#' surf <- sl_surface(sl_volc(), algorithm = "r2")
#' route <- sf::st_sf(geometry = sf::st_sfc(sf::st_linestring(rbind(
#'   c(2667450, 6478800), c(2667950, 6479400))), crs = sf::st_crs(sl_dtm(surf))))
#' vp <- sl_path(surf, route, from = rbind(c(2667800, 6478850), c(2667500, 6479300)))
#' plot(vp)
#' plot(vp, exposure = "count")
#' plot(vp, type = "profile")
#' @export
plot.sightlines_path <- function(x, type = c("map", "profile"), path = 1,
                                 exposure = c("binary", "count"),
                                 alpha = 0.85, maxcell = 4e5, ...) {
  type <- match.arg(type)
  exposure <- match.arg(exposure)
  if (type == "profile") {
    if (is.null(x$exposure)) stop("No exposure computed: run sl_path() with 'from'.",
                                  call. = FALSE)
    df <- sf::st_drop_geometry(x$stations)
    return(ggplot2::ggplot(df, ggplot2::aes(x = .data$along, y = .data$n_from,
                                            group = factor(.data$path_id),
                                            colour = factor(.data$path_id))) +
             ggplot2::geom_step(linewidth = 0.8) +
             ggplot2::labs(x = "distance along route (map units)",
                           y = "number of 'from' locations that see the walker",
                           colour = "route",
                           title = "Exposure along the route") +
             ggplot2::theme_minimal())
  }
  if (path > terra::nlyr(x$seen)) stop("There are only ", terra::nlyr(x$seen),
                                       " layers.", call. = FALSE)
  df <- .rdf(x$seen[[path]], maxcell)
  df <- .keep(df, df$value > 0)
  gg <- .base_map(x$surface, maxcell) +
    .geom_grid(data = df, res = attr(df, "res"), ggplot2::aes(x = .data$x, y = .data$y,
                                                 fill = .data$value), alpha = alpha) +
    .seq_fill("aqua", "share of the\nroute from\nwhich the cell\nis visible") +
    ggplot2::geom_path(data = .lines_df(x$paths), ggplot2::aes(x = .data$x, y = .data$y,
                                                               group = .data$group),
                       colour = "black", linewidth = 0.4) +
    ggplot2::ggtitle("What is seen from the route",
                     "proportion of route stations from which each cell is visible")
  st <- x$stations
  keep_st <- if (!x$params$combine) x$stations$path_id == unique(x$stations$path_id)[path]
             else rep(TRUE, nrow(x$stations))
  st <- st[keep_st, ]
  sdf <- .pts_df(st)
  if (!is.null(x$exposure) && exposure == "count") {
    sdf$n <- st$n_from
    fdf <- .pts_df(x$from)
    fdf$share <- colSums(x$exposure[keep_st, , drop = FALSE]) / sum(keep_st)
    nmax <- max(1, sdf$n)
    gg <- gg +
      ggplot2::geom_point(data = sdf[sdf$n == 0, , drop = FALSE],
                          ggplot2::aes(x = .data$x, y = .data$y),
                          colour = "grey60", size = 0.6) +
      ggplot2::geom_point(data = sdf[sdf$n > 0, , drop = FALSE],
                          ggplot2::aes(x = .data$x, y = .data$y, colour = .data$n),
                          size = 0.9) +
      ggplot2::scale_colour_gradientn(colours = .ramps$red, limits = c(1, nmax),
                                      breaks = unique(round(pretty(c(1, nmax)))),
                                      name = "route stretch\nseen from how\nmany locations") +
      ggplot2::geom_point(data = fdf, ggplot2::aes(x = .data$x, y = .data$y,
                                                   size = .data$share),
                          shape = 24, fill = "black", colour = "white", stroke = 0.5) +
      ggplot2::scale_size_continuous(range = c(1.2, 4), labels = function(v) paste0(round(100 * v), "%"),
                                     name = "share of the\nroute each\nlocation sees") +
      ggplot2::labs(subtitle = paste0("route coloured by the number of 'from' locations ",
                                      "seeing the walker (grey: none)"))
    return(gg)
  }
  if (!is.null(x$exposure)) {
    sdf$exposed <- ifelse(st$exposed, "seen", "hidden")
    gg <- gg + ggplot2::geom_point(data = sdf, ggplot2::aes(x = .data$x, y = .data$y,
                                                            colour = .data$exposed), size = 0.6) +
      ggplot2::scale_colour_manual(values = c(seen = "#B2182B", hidden = "#2166AC"),
                                   name = "walker") +
      ggplot2::geom_point(data = .pts_df(x$from), ggplot2::aes(x = .data$x, y = .data$y),
                          shape = 24, fill = "black", colour = "white", size = 2.2,
                          stroke = 0.6) +
      ggplot2::labs(subtitle = paste0("proportion of route stations from which each cell ",
                                      "is visible; triangles: 'from' locations"))
  }
  gg
}

#' Plot an intervisibility network
#'
#' Mutual sightlines are drawn as solid lines, one-way sightlines as dashed
#' lines; site size is proportional to the number of sites that see it.
#'
#' @param x a \code{sightlines_network}.
#' @param maxcell maximum number of cells drawn.
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @examples
#' surf <- sl_surface(sl_volc())
#' set.seed(4)
#' plot(sl_network(surf, sl_points_in(surf, n = 6)))
#' @export
plot.sightlines_network <- function(x, maxcell = 4e5, ...) {
  e <- x$edges[x$edges$visible, ]
  # draw each mutual pair once
  e <- e[!(e$mutual & e$from > e$to), ]
  gg <- .base_map(x$surface, maxcell)
  if (nrow(e)) {
    ldf <- .lines_df(e)
    ldf$type <- ifelse(e$mutual, "mutual", "one-way")[ldf$group]
    gg <- gg + ggplot2::geom_path(data = ldf, ggplot2::aes(x = .data$x, y = .data$y,
                                                           group = .data$group,
                                                           linetype = .data$type),
                                  colour = "#B2182B", linewidth = 0.6) +
      ggplot2::scale_linetype_manual(values = c(mutual = "solid", `one-way` = "dashed"),
                                     name = "sightline")
  }
  sdf <- .pts_df(x$sites)
  sdf$seen_by <- x$sites$seen_by
  gg + ggplot2::geom_point(data = sdf, ggplot2::aes(x = .data$x, y = .data$y,
                                                    size = .data$seen_by),
                           shape = 21, fill = "yellow", colour = "black") +
    ggplot2::scale_size_continuous(range = c(1.5, 5), name = "seen by") +
    ggplot2::ggtitle("Intervisibility network",
                     paste0(sum(x$matrix), " visible sightlines among ",
                            nrow(x$sites), " sites"))
}

#' Plot a probable viewshed
#'
#' @param x a \code{sightlines_probable}.
#' @param layer \code{"probability"} (default: probability that each cell is
#'   visible from at least one observer) or \code{"mean_count"} (expected
#'   number of observers that see it; several observers only).
#' @param alpha opacity of the overlay, from 0 (invisible) to 1 (opaque);
#'   default 0.85, so that map colours closely match the legend.
#' @param maxcell maximum number of cells drawn.
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @examples
#' set.seed(5)
#' pv <- sl_probable(sl_surface(sl_volc()), c(2667620, 6479150), rmse = 1, nsim = 10)
#' plot(pv)
#' @export
plot.sightlines_probable <- function(x, layer = c("probability", "mean_count"),
                                     alpha = 0.85, maxcell = 4e5, ...) {
  layer <- match.arg(layer)
  r <- x[[layer]]
  if (is.null(r)) stop("Layer '", layer, "' is only computed for several observers.",
                       call. = FALSE)
  df <- .rdf(r, maxcell)
  df <- .keep(df, df$value > 0)
  lab <- if (layer == "probability") "probability\nof being\nvisible" else "expected\nobservers\nseeing\nthe cell"
  gg <- .base_map(x$surface, maxcell) +
    .geom_grid(data = df, res = attr(df, "res"), ggplot2::aes(x = .data$x, y = .data$y,
                                                 fill = .data$value), alpha = alpha) +
    .seq_fill("violet", lab,
                                  limits = if (layer == "probability") c(0, 1) else NULL) +
    ggplot2::ggtitle("Probable viewshed (DTM error)",
                     paste0(x$params$nsim, " simulations, DTM RMSE ", x$params$rmse, " m"))
  .add_points(gg, x$observers)
}
