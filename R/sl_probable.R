#' Probable viewshed (uncertainty due to DTM error)
#'
#' Every DTM contains error, and small elevation errors near the observer or on
#' ridges can switch large areas between visible and hidden. Following Fisher
#' (1992), this function simulates \code{nsim} plausible versions of the
#' terrain (the DTM plus random error of a given root mean square error),
#' computes the viewshed on each, and returns the proportion of simulations in
#' which every cell is visible: an estimate of the probability of visibility.
#'
#' @details
#' \strong{Terminology.} Fisher (1994) calls this the \emph{probable}
#' viewshed (uncertainty about whether a cell is visible, due to errors in the
#' data), as opposed to the \emph{fuzzy} viewshed (vagueness due to distance,
#' see \code{\link{sl_fuzzy}}).\cr
#'
#' Errors are drawn from a normal distribution with mean 0 and standard
#' deviation \code{rmse}. With \code{range = 0} they are independent from
#' cell to cell, which is pessimistic (real DTM errors are spatially
#' correlated, and independent errors create spurious small-scale
#' roughness). With \code{range > 0} the errors are spatially correlated:
#' white noise is smoothed by a square moving average applied twice in each
#' direction, then rescaled to standard deviation \code{rmse}. The
#' correlation between the errors of two cells then decays with distance in
#' a nearly Gaussian way, and \code{range} is the distance at which it falls
#' to 0.5 (along rows and columns; slightly further along diagonals, since
#' the filter is square). The filter radius is chosen to match \code{range}
#' as closely as the cell size allows; the effective value is reported in
#' \code{params$range_effective}. Note that \code{range} is therefore
#' \emph{not} the "range" of a variogram, where correlation reaches about 0:
#' with this filter, correlation is about 0.06 at twice \code{range} and
#' practically 0 at three times. Fisher (1992) specified the spatial
#' autocorrelation of the errors by Moran's I (0, 0.7 and 0.9 in his
#' experiments) rather than by a distance; to make results comparable, the
#' Moran's I of the simulated errors (rook neighbours) is reported in
#' \code{params$morans_I} and printed. Correlation is somewhat weaker near the DTM
#' edges and NoData areas, where the moving average uses fewer cells. The
#' vertical accuracy of a DTM is usually reported by its producer (as RMSE or
#' as LE90 = 1.645 RMSE).\cr
#'
#' With several observers, \code{probability} is the probability that a cell
#' is visible from at least one of them, and \code{mean_count} the expected
#' number of observers that see it. Use \code{set.seed()} for reproducible
#' results.
#'
#' @param surface a \code{sightlines_surface}.
#' @param observers observer location(s) (formats as in
#'   \code{\link{sl_viewshed}}).
#' @param rmse root mean square error of the DTM (m).
#' @param range distance (map units) at which the correlation between DTM
#'   errors falls to 0.5; 0 (default) for independent errors. See Details.
#' @param nsim number of simulations (default 100).
#' @param obs_h,tgt_h,max_dist,algorithm override the surface defaults.
#'
#' @return An object of class \code{sightlines_probable}: a list with
#'   \code{probability} (\code{SpatRaster}), \code{mean_count} (with several
#'   observers), \code{deterministic} (visibility on the original DTM, for
#'   comparison), \code{observers}, \code{summary} (areas with probability >=
#'   0.05, 0.5 and 0.95, and the share of the deterministic viewshed whose
#'   probability is below 0.5) and the settings.
#'
#' @references
#' Fisher, P. F. (1992). First experiments in viewshed uncertainty:
#' simulating fuzzy viewsheds. \emph{Photogrammetric Engineering and Remote
#' Sensing} 58(3), 345-352.
#'
#' Fisher, P. F. (1994). Probable and fuzzy models of the viewshed operation.
#' In: Worboys, M. F. (ed.), \emph{Innovations in GIS}. London: Taylor and
#' Francis, 161-175.
#'
#' @examples
#' surf <- sl_surface(sl_volc())
#' set.seed(5)
#' pv <- sl_probable(surf, c(2667620, 6479150), rmse = 1, range = 30, nsim = 20)
#' pv$summary
#' plot(pv)
#' @export
sl_probable <- function(surface, observers, rmse, range = 0, nsim = 100,
                     obs_h = NULL, tgt_h = NULL, max_dist = NULL,
                     algorithm = NULL) {
  .check_surface(surface)
  if (!is.numeric(rmse) || length(rmse) != 1 || rmse <= 0) {
    stop("'rmse' must be a single positive number (m).", call. = FALSE)
  }
  if (!is.numeric(range) || range < 0) stop("'range' must be >= 0.", call. = FALSE)
  nsim <- as.integer(nsim)
  if (nsim < 1) stop("'nsim' must be >= 1.", call. = FALSE)
  obs_h <- .par(obs_h, surface, "obs_h")
  tgt_h <- .par(tgt_h, surface, "tgt_h")
  max_dist <- .par(max_dist, surface, "max_dist")
  algorithm <- .check_algo(.par(algorithm, surface, "algorithm"))
  pts <- .as_points(observers, surface, "observers")
  n <- length(pts$x)
  .edge_check(surface, pts$x, pts$y, max_dist)

  g <- surface$geom
  z0 <- surface$z
  ok <- !is.na(z0)
  rad <- .blur_radius(range, min(g$xres, g$yres))
  range_eff <- if (rad > 0) .blur_h50(rad) * min(g$xres, g$yres) else 0

  det <- .run_cumulative(surface, pts$x, pts$y, obs_h, tgt_h, max_dist, algorithm)$count
  any_vis <- rep(0, length(z0))
  cnt_sum <- rep(0, length(z0))
  for (s in seq_len(nsim)) {
    e <- rep(NA_real_, length(z0))
    e[ok] <- stats::rnorm(sum(ok))
    if (rad > 0) {
      e <- .sl_box_blur_cpp(e, g$nr, g$nc, rad)
      e <- .sl_box_blur_cpp(e, g$nr, g$nc, rad)
      e <- (e - mean(e, na.rm = TRUE)) / stats::sd(e, na.rm = TRUE)
    }
    if (s == 1) moran <- .moran_rook(e, g$nr, g$nc)
    zs <- z0 + rmse * e
    cnt <- .run_cumulative(surface, pts$x, pts$y, obs_h, tgt_h, max_dist,
                           algorithm, z = zs)$count
    any_vis <- any_vis + (!is.na(cnt) & cnt > 0)
    cnt_sum <- cnt_sum + ifelse(is.na(cnt), 0, cnt)
  }
  prob <- any_vis / nsim
  prob[is.na(det)] <- NA
  mc <- cnt_sum / nsim
  mc[is.na(det)] <- NA

  km2 <- .cell_km2(surface)
  dvis <- !is.na(det) & det > 0
  summ <- data.frame(
    deterministic_km2 = sum(dvis) * km2,
    p05_km2 = sum(prob >= 0.05, na.rm = TRUE) * km2,
    p50_km2 = sum(prob >= 0.5, na.rm = TRUE) * km2,
    p95_km2 = sum(prob >= 0.95, na.rm = TRUE) * km2,
    deterministic_unreliable_pct = if (any(dvis)) 100 * mean(prob[dvis] < 0.5) else NA_real_)

  out <- list(probability = .rast_like(surface, prob, "probability"),
              mean_count = if (n > 1) .rast_like(surface, mc, "mean_count") else NULL,
              deterministic = .rast_like(surface, as.numeric(det > 0), "visible"),
              observers = pts$sf, summary = summ,
              params = list(rmse = rmse, range = range, range_effective = range_eff,
                            morans_I = moran,
                            nsim = nsim,
                            obs_h = obs_h, tgt_h = tgt_h, max_dist = max_dist,
                            algorithm = algorithm),
              surface = surface)
  class(out) <- "sightlines_probable"
  out
}

#' @export
print.sightlines_probable <- function(x, ...) {
  p <- x$params
  cat("sightlines probable viewshed (DTM error):", nrow(x$observers), "observer(s);",
      p$nsim, "simulations; RMSE", p$rmse, "m; error range",
      if (p$range > 0) paste0(p$range, " map units (effective ",
                              round(p$range_effective), ")") else "0 (independent)", "\n")
  cat("  spatial autocorrelation of the errors: Moran's I =", sprintf("%.2f", p$morans_I),
      "(rook neighbours; Fisher 1992 used I = 0, 0.7, 0.9)\n")
  print(x$summary, row.names = FALSE, digits = 4)
  invisible(x)
}

# Distance (in cells) at which the error correlation falls to 0.5, for a
# square moving average of radius r applied twice in each direction: the
# autocorrelation is the convolution of four boxes of width 2r + 1, with
# variance ((2r + 1)^2 - 1) / 3, close to a Gaussian.
.blur_h50 <- function(r) sqrt(((2 * r + 1)^2 - 1) / 3) * sqrt(2 * log(2))

# Filter radius (cells) best matching a correlation distance 'range'
.blur_radius <- function(range, res) {
  if (range <= 0) return(0L)
  target <- range / res
  if (target < .blur_h50(1) / 2) {
    message("'range' is below the resolution the DTM allows (about ",
            round(.blur_h50(1) * res), " map units); errors are treated as independent.")
    return(0L)
  }
  r <- 1:max(1, ceiling(target))
  as.integer(r[which.min(abs(.blur_h50(r) - target))])
}

# Moran's I of a gridded field with rook (4-neighbour) binary weights
.moran_rook <- function(e, nr, nc) {
  m <- matrix(e, nrow = nr, ncol = nc, byrow = TRUE)
  m <- m - mean(m, na.rm = TRUE)
  h <- m[, -1, drop = FALSE] * m[, -nc, drop = FALSE]
  v <- m[-1, , drop = FALSE] * m[-nr, , drop = FALSE]
  W <- 2 * (sum(!is.na(h)) + sum(!is.na(v)))
  n <- sum(!is.na(m))
  (n / W) * 2 * (sum(h, na.rm = TRUE) + sum(v, na.rm = TRUE)) / sum(m^2, na.rm = TRUE)
}
