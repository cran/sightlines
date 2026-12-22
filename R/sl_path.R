#' Visibility along routes
#'
#' Analyses visibility from and of a route, typically a least-cost path
#' produced by movecost. Two complementary questions are answered:
#' \enumerate{
#'   \item \strong{What does a person moving along the route see?} Stations
#'     are placed along each route every \code{spacing} map units, and the
#'     cumulative viewshed of the stations is computed. The result (layer
#'     \code{seen}) is the proportion of the route from which each cell is
#'     visible: 1 means visible all along the way, 0.1 visible from one tenth
#'     of the route.
#'   \item \strong{From where is the person seen?} (only if \code{from} is
#'     given) For every station, the sightlines from the \code{from}
#'     locations (for instance settlements, watch posts or monuments) are
#'     checked, giving the exposure of each stretch of the route.
#' }
#'
#' @details
#' \strong{Station spacing.} Every station costs one viewshed, so the
#' spacing trades detail against computing time. Stations closer than one
#' cell add nothing (they stand on the same DTM cell and see the same thing);
#' stations far apart may miss short stretches with wide views, such as a
#' brief opening along a ridge crest. The default, twice the cell size, is a
#' compromise; for final results, compare two spacings (for instance the
#' default and one cell) and check that the conclusions hold. On fine DTMs
#' (a few metres) and long routes, a larger spacing such as 50 m is usually
#' sufficient.\cr
#'
#' \strong{Reading the results.} \code{seen} is the share of stations, and so
#' practically the share of the route's length, from which each cell is
#' visible: high values mark places that stay in view for long stretches of
#' the journey. \code{exposure} records which \code{from} location sees the
#' walker at which station; \code{plot(x, exposure = "count")} maps how many
#' locations see each stretch and how much of the route each location
#' overlooks.\cr
#'
#' Note the asymmetry between the two questions: a
#' walker's eyes are at \code{obs_h} above the ground when looking around,
#' while being seen depends on the walker's height (\code{walker_h}) and on
#' the eye level of the viewers (\code{from_h}).
#'
#' @param surface a \code{sightlines_surface}.
#' @param path routes: a vector file (Shapefile, GeoPackage, GeoJSON, GPX,
#'   ...; see \link{sightlines-inputs}), \code{sf}, \code{SpatVector} or
#'   \code{sp} lines, or a movecost
#'   \code{movecost_paths}, \code{movecost_rank} or \code{movecost_network}
#'   result (its least-cost paths are used directly).
#' @param spacing distance between stations along the route (map units);
#'   default twice the cell size.
#' @param from optional locations from which the route may be seen (formats
#'   as in \code{\link{sl_viewshed}}).
#' @param obs_h eye height of the person on the route, used for question 1;
#'   default: surface default.
#' @param tgt_h target height for question 1; default: surface default.
#' @param walker_h height of the person on the route as a target, used for
#'   question 2; default: \code{obs_h}.
#' @param from_h eye height of the viewers at \code{from}; default: surface
#'   default observer height.
#' @param max_dist,algorithm override the surface defaults.
#' @param combine logical; if \code{TRUE}, a single \code{seen} layer is
#'   computed from the stations of all routes together (default \code{FALSE}:
#'   one layer per route).
#'
#' @return An object of class \code{sightlines_path}: a list with
#'   \itemize{
#'     \item \code{seen}: \code{SpatRaster} (one layer per route, or one layer
#'       if \code{combine = TRUE}) with the proportion of stations that see each
#'       cell;
#'     \item \code{stations}: \code{sf} points with \code{path_id},
#'       \code{station}, \code{along} (distance from the route start) and, if
#'       \code{from} is given, \code{n_from} (number of \code{from} locations
#'       that see the station) and \code{exposed} (logical);
#'     \item \code{exposure}: if \code{from} is given, a logical matrix
#'       (stations x \code{from} locations), TRUE where that location sees
#'       the walker at that station (\code{colSums()} gives the number of
#'       stations each location sees);
#'     \item \code{summary}: one row per route (length, stations, mean area
#'       seen per station, percentage of stations exposed);
#'     \item \code{paths}, \code{from}, \code{params}, \code{surface}.
#'   }
#'
#' @seealso \code{\link{plot.sightlines_path}}
#'
#' @examples
#' surf <- sl_surface(sl_volc(), algorithm = "r2")   # fast engine for many stations
#' route <- sf::st_sf(geometry = sf::st_sfc(sf::st_linestring(rbind(
#'   c(2667450, 6478800), c(2667700, 6479200), c(2667950, 6479400))),
#'   crs = sf::st_crs(sl_dtm(surf))))
#' watch <- c(2667800, 6478850)
#' vp <- sl_path(surf, route, from = watch)
#' vp$summary
#' plot(vp)
#' plot(vp, type = "profile")
#'
#' \donttest{
#' # directly from a movecost least-cost path (movecost >= 3.0)
#' if (requireNamespace("movecost", quietly = TRUE) &&
#'     utils::packageVersion("movecost") >= "3.0.0") {
#'   mcs <- movecost::mc_surface(movecost::mc_volc(), funct = "t")
#'   lcp <- movecost::mc_paths(mcs, origin = movecost::mc_volc_loc(),
#'                             destin = movecost::mc_destin_loc()[1:2, ])
#'   vp2 <- sl_path(sl_surface(mcs), lcp)
#'   plot(vp2)
#' }
#' }
#' @export
sl_path <- function(surface, path, spacing = NULL, from = NULL, obs_h = NULL,
                    tgt_h = NULL, walker_h = NULL, from_h = NULL,
                    max_dist = NULL, algorithm = NULL, combine = FALSE) {
  .check_surface(surface)
  obs_h <- .par(obs_h, surface, "obs_h")
  tgt_h <- .par(tgt_h, surface, "tgt_h")
  from_h <- .par(from_h, surface, "obs_h")
  if (is.null(walker_h)) walker_h <- obs_h
  max_dist <- .par(max_dist, surface, "max_dist")
  algorithm <- .check_algo(.par(algorithm, surface, "algorithm"))
  g <- surface$geom
  if (is.null(spacing)) spacing <- 2 * min(g$xres, g$yres)
  if (!is.numeric(spacing) || spacing <= 0) stop("'spacing' must be positive.", call. = FALSE)

  lines <- .as_lines(path, surface)
  st <- .stations(lines, spacing)
  st <- .to_crs(st, surface)
  xy <- sf::st_coordinates(st)
  st$cell <- .cells_of(surface, xy[, 1], xy[, 2])
  keep <- !is.na(st$cell) & !is.na(surface$z[st$cell])
  if (any(!keep)) {
    message(sum(!keep), " station(s) on NoData cells or outside the DTM were dropped.")
    st <- st[keep, ]; xy <- xy[keep, , drop = FALSE]
  }
  if (!nrow(st)) stop("No station falls on DTM cells with data.", call. = FALSE)
  .edge_check(surface, xy[, 1], xy[, 2], max_dist)

  # 1. what is seen from the route
  groups <- if (isTRUE(combine)) list(all = seq_len(nrow(st)))
            else split(seq_len(nrow(st)), st$path_id)
  seen <- lapply(groups, function(idx) {
    r <- .run_cumulative(surface, xy[idx, 1], xy[idx, 2], obs_h, tgt_h,
                         max_dist, algorithm)
    r$count / length(idx)
  })
  seen_r <- .rast_like(surface, do.call(cbind, seen),
                       if (isTRUE(combine)) "seen" else paste0("seen_", names(groups)))

  # 2. from where the route is seen
  expo <- NULL
  fpts <- NULL
  if (!is.null(from)) {
    fpts <- .as_points(from, surface, "from")
    nf <- length(fpts$x); ns <- nrow(st)
    ii <- rep(seq_len(nf), each = ns); jj <- rep(seq_len(ns), times = nf)
    los <- .run_los(surface, fpts$x[ii], fpts$y[ii], xy[jj, 1], xy[jj, 2],
                    from_h, walker_h)
    v <- los$visible == 1 & los$distance <= max_dist
    v[is.na(v)] <- FALSE
    expo <- matrix(v, nrow = ns, ncol = nf)
    st$n_from <- rowSums(expo)
    st$exposed <- st$n_from > 0
  }

  # per-route summary
  km2 <- .cell_km2(surface)
  summ <- do.call(rbind, lapply(split(seq_len(nrow(st)), st$path_id), function(idx) {
    pid <- st$path_id[idx[1]]
    data.frame(path_id = pid,
               length = as.numeric(sf::st_length(lines[lines$path_id == pid, ])),
               stations = length(idx),
               exposed_pct = if (is.null(expo)) NA_real_ else 100 * mean(st$exposed[idx]))
  }))
  if (!isTRUE(combine)) {
    summ$area_seen_km2 <- vapply(seen, function(s) sum(s > 0, na.rm = TRUE) * km2, numeric(1))
  }
  st$cell <- NULL
  out <- list(seen = seen_r, stations = st, exposure = expo, summary = summ,
              paths = lines, from = if (is.null(fpts)) NULL else fpts$sf,
              params = list(spacing = spacing, obs_h = obs_h, tgt_h = tgt_h,
                            walker_h = walker_h, from_h = from_h,
                            max_dist = max_dist, algorithm = algorithm,
                            combine = isTRUE(combine)),
              surface = surface)
  class(out) <- "sightlines_path"
  out
}

# Regularly spaced stations along lines, including both ends
.stations <- function(lines, spacing) {
  crs <- sf::st_crs(lines)
  res <- lapply(seq_len(nrow(lines)), function(i) {
    xy <- sf::st_coordinates(sf::st_geometry(lines)[[i]])[, 1:2, drop = FALSE]
    seg <- sqrt(rowSums(diff(xy)^2))
    cum <- c(0, cumsum(seg))
    L <- cum[length(cum)]
    if (L <= 0) return(NULL)
    s <- unique(c(seq(0, L, by = spacing), L))
    px <- stats::approx(cum, xy[, 1], xout = s, ties = "ordered")$y
    py <- stats::approx(cum, xy[, 2], xout = s, ties = "ordered")$y
    data.frame(path_id = lines$path_id[i], station = seq_along(s), along = s,
               x = px, y = py)
  })
  df <- do.call(rbind, res)
  if (is.null(df)) stop("The routes have zero length.", call. = FALSE)
  sf::st_as_sf(df, coords = c("x", "y"), crs = crs, remove = TRUE)
}

#' @export
print.sightlines_path <- function(x, ...) {
  cat("sightlines visibility along", nrow(x$paths), "route(s);",
      nrow(x$stations), "stations every", .fmt(x$params$spacing), "map units\n")
  if (!is.null(x$from)) cat("  exposure checked from", nrow(x$from), "location(s)\n")
  print(x$summary, row.names = FALSE, digits = 4)
  invisible(x)
}
