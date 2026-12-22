#' Viewshed from one or more observers
#'
#' Computes the area visible from each observer location. Besides the usual
#' binary viewshed, two continuous outputs describe \emph{how} visible each
#' cell is:
#' \itemize{
#'   \item \code{angle}: the vertical angle (degrees) between the
#'     direction of the target and the local horizon ray, that is the steepest
#'     direction in which intervening terrain is seen. Positive values mean
#'     that the target stands above that ray (visible), negative values that
#'     it is hidden. It is a measure proposed in this package, in the spirit of
#'     Fisher's (1996) local offset, which expresses the same idea as a
#'     vertical distance rather than an angle. It is undefined (NA) where no
#'     terrain sample lies between observer and target: the observer's own
#'     cell and the four cells sharing an edge with it.
#'   \item \code{offset}: the additional height (m) a target would need to
#'     become visible: 0 for visible cells, positive for hidden ones (the
#'     "above ground level", AGL, output of ArcGIS). For hidden cells it
#'     equals Fisher's (1996) local offset; Fisher also gives visible cells a
#'     signed offset, which this output does not.
#' }
#'
#' @section Reading the angle:
#' The angle compares the target with the terrain \emph{between} it and the
#' observer, so it is not independent of distance: on flat or evenly sloping
#' ground the horizon ray is set by the nearby ground, and the angle shrinks
#' steadily with distance (for instance from about 11 degrees for the cells
#' next to the observer to about 1 degree a few cells away, on a 40 m grid).
#' It also depends slightly on the sampling interval (\code{step} in
#' \code{\link{sl_surface}}). Compare angles between cells at similar
#' distances, or use them to separate clear views from marginal ones (values
#' close to 0 mean a view that a small change in heights or a small DTM error
#' could remove).
#'
#' @section Ground elevation of observers and targets:
#' The terrain is treated as a continuous surface: the ground elevation at
#' the exact coordinates of an observer (or of a point target) is obtained by
#' bilinear interpolation between cell centres, as for the terrain sampled
#' along sightlines. Cell targets are evaluated at their centres.
#'
#' @param surface a \code{sightlines_surface} (see \code{\link{sl_surface}}).
#' @param observer observer location(s): a vector file (Shapefile,
#'   GeoPackage, GeoJSON, KML, ...) or a CSV file of coordinates, \code{sf},
#'   \code{SpatVector} or \code{sp} points, a matrix or data frame of
#'   coordinates, a numeric vector \code{c(x, y)}, or a movecost result (its
#'   origin, destination or node locations are used). See
#'   \link{sightlines-inputs} for details.
#' @param obs_h,tgt_h,max_dist,algorithm override the defaults stored in
#'   \code{surface}. \code{obs_h} can be a vector (one height per observer).
#' @param output any of \code{"binary"}, \code{"angle"}, \code{"offset"}
#'   (default: all three; the \code{"terra"} engine supports \code{"binary"}
#'   only).
#'
#' @return An object of class \code{sightlines_viewshed}: a list with
#'   \itemize{
#'     \item \code{visible}, \code{angle}, \code{offset}: \code{SpatRaster}s
#'       with one layer per observer (only those requested); cells beyond
#'       \code{max_dist} or without data are NA;
#'     \item \code{observers}: \code{sf} points;
#'     \item \code{summary}: a data frame with, for each observer, the visible
#'       area (km^2), the percentage of the analysed area that is visible, and
#'       the distance of the farthest visible cell;
#'     \item \code{params}, \code{surface}: the settings used and the surface.
#'   }
#'
#' @references
#' Fisher, P. F. (1996). Extending the applicability of viewsheds in landscape
#' planning. \emph{Photogrammetric Engineering and Remote Sensing} 62(11),
#' 1297-1302.
#'
#' @seealso \code{\link{plot.sightlines_viewshed}}, \code{\link{sl_cumulative}}
#'
#' @examples
#' surf <- sl_surface(sl_volc())
#' obs <- c(2667620, 6479150)
#' vs <- sl_viewshed(surf, obs)
#' vs$summary
#' plot(vs)
#' plot(vs, layer = "angle")
#' @export
sl_viewshed <- function(surface, observer, obs_h = NULL, tgt_h = NULL,
                        max_dist = NULL, output = c("binary", "angle", "offset"),
                        algorithm = NULL) {
  .check_surface(surface)
  default_output <- missing(output)
  output <- match.arg(output, several.ok = TRUE)
  obs_h <- .par(obs_h, surface, "obs_h")
  tgt_h <- .par(tgt_h, surface, "tgt_h")
  max_dist <- .par(max_dist, surface, "max_dist")
  algorithm <- .par(algorithm, surface, "algorithm")
  # the terra engine is binary only: silently restrict the default outputs
  if (identical(algorithm, "terra") && default_output) output <- "binary"
  algorithm <- .check_algo(algorithm, output)

  pts <- .as_points(observer, surface, "observer")
  n <- length(pts$x)
  obs_h <- rep_len(obs_h, n)
  .edge_check(surface, pts$x, pts$y, max_dist)

  vis <- ang <- off <- vector("list", n)
  summ <- data.frame(observer = seq_len(n), obs_h = obs_h,
                     visible_km2 = NA_real_, visible_pct = NA_real_,
                     max_visible_dist = NA_real_)
  for (i in seq_len(n)) {
    res <- .run_viewshed(surface, pts$x[i], pts$y[i], obs_h[i], tgt_h,
                         max_dist, algorithm)
    vis[[i]] <- res$visible; ang[[i]] <- res$angle; off[[i]] <- res$offset
    nv <- sum(res$visible == 1, na.rm = TRUE)
    summ$visible_km2[i] <- nv * .cell_km2(surface)
    summ$visible_pct[i] <- 100 * nv / sum(!is.na(res$visible))
    dv <- res$distance[which(res$visible == 1)]
    summ$max_visible_dist[i] <- if (length(dv)) max(dv) else 0
  }

  mk <- function(lst, stem) {
    r <- .rast_like(surface, do.call(cbind, lst), paste0(stem, "_", seq_len(n)))
    r
  }
  out <- list(visible = if ("binary" %in% output) mk(vis, "visible") else NULL,
              angle = if ("angle" %in% output) mk(ang, "angle") else NULL,
              offset = if ("offset" %in% output) mk(off, "offset") else NULL,
              observers = pts$sf,
              summary = summ,
              params = list(obs_h = obs_h, tgt_h = tgt_h, max_dist = max_dist,
                            algorithm = algorithm),
              surface = surface)
  # the binary layer is always needed internally; keep it even if not asked
  if (is.null(out$visible)) out$visible <- mk(vis, "visible")
  class(out) <- "sightlines_viewshed"
  out
}

.check_surface <- function(surface) {
  if (!inherits(surface, "sightlines_surface")) {
    stop("'surface' must be created with sl_surface().", call. = FALSE)
  }
}

#' @export
print.sightlines_viewshed <- function(x, ...) {
  cat("sightlines viewshed:", nrow(x$observers), "observer(s); engine",
      x$params$algorithm, "\n")
  cat("  layers:", paste(c("visible", if (!is.null(x$angle)) "angle",
                           if (!is.null(x$offset)) "offset"), collapse = ", "), "\n")
  print(x$summary, row.names = FALSE, digits = 4)
  invisible(x)
}
