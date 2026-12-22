#' Terrain profile along one sightline
#'
#' Draws the terrain between an observer and a target, with the line of sight
#' and the local horizon, exactly as the line-of-sight engine sees them. It is
#' meant for checking individual results and for teaching how a viewshed is
#' computed: every cell of a viewshed is the outcome of one such profile.
#'
#' @details
#' \strong{How the verdict is reached.} Imagine a taut string from the
#' observer's eye to the target. The target is visible if no terrain rises
#' above the string. In practice the engine walks along the line at small
#' steps and, at each step, computes the vertical gradient (rise over run)
#' from the eye to the ground. The steepest of these gradients defines the
#' \emph{horizon ray}: the highest direction in which the terrain blocks the
#' view. The target is visible if the gradient from the eye to the target is at
#' least as steep as the horizon ray. The \code{angle} is the difference
#' between the two directions, in degrees; the \code{offset} is how far the
#' target would have to rise to reach the horizon ray.\cr
#'
#' \strong{Curvature.} With curvature correction on, the ground is drawn as
#' it appears from the observer: lowered by \eqn{(1 - k) d^2 / (2R)}. This is
#' why, over long distances, the far end of a flat profile appears to bend
#' downwards.\cr
#'
#' The vertical scale of the plot is exaggerated (as in any terrain profile):
#' slopes look steeper than they are.
#'
#' @param surface a \code{sightlines_surface}.
#' @param observer,target single locations (formats as in
#'   \code{\link{sl_viewshed}}; if several are given, the first is used).
#' @param obs_h,tgt_h observer and target heights (default: surface
#'   defaults).
#'
#' @return An object of class \code{sightlines_profile}: a list with
#'   \code{profile} (data frame: \code{distance}, \code{ground},
#'   \code{apparent} ground after curvature correction), \code{eye} and
#'   \code{target} elevations, \code{horizon} (distance and elevation of the
#'   point defining the horizon ray), \code{visible}, \code{angle},
#'   \code{offset} and \code{distance}. Plot it with \code{plot()}.
#'
#' @examples
#' surf <- sl_surface(sl_volc())
#' pr <- sl_profile(surf, observer = c(2667620, 6479150),
#'                  target = c(2667850, 6478800))
#' pr
#' plot(pr)
#' @export
sl_profile <- function(surface, observer, target, obs_h = NULL, tgt_h = NULL) {
  .check_surface(surface)
  obs_h <- .par(obs_h, surface, "obs_h")
  tgt_h <- .par(tgt_h, surface, "tgt_h")
  o <- .as_points(observer, surface, "observer")
  t <- .as_points(target, surface, "target")
  ox <- o$x[1]; oy <- o$y[1]; tx <- t$x[1]; ty <- t$y[1]
  g <- surface$geom; p <- surface$params
  d <- sqrt((tx - ox)^2 + (ty - oy)^2)
  if (d <= 0) stop("Observer and target coincide.", call. = FALSE)
  curv <- if (p$curvature) (1 - p$refraction) / (2 * 6371008.8) else 0
  drop <- function(s) curv * s^2

  # official verdict from the engine
  los <- .run_los(surface, ox, oy, tx, ty, obs_h, tgt_h)

  # terrain along the line (dense, for drawing)
  s <- seq(0, d, length.out = max(200, ceiling(d / (p$step * min(g$xres, g$yres)))))
  zi <- .sl_interp_cpp(surface$z, g$nr, g$nc, g$xmin, g$ymax, g$xres, g$yres,
                       ox + (tx - ox) * s / d, oy + (ty - oy) * s / d)
  prof <- data.frame(distance = s, ground = zi, apparent = zi - drop(s))

  # ground elevations at the exact locations (bilinear, as in the engine)
  gz <- .sl_interp_cpp(surface$z, g$nr, g$nc, g$xmin, g$ymax, g$xres, g$yres,
                       c(ox, tx), c(oy, ty))
  gz[is.na(gz)] <- surface$z[c(o$cells[1], t$cells[1])][is.na(gz)]
  eye <- gz[1] + obs_h
  tz <- gz[2] - drop(d) + tgt_h

  # samples used by the engine, and the point defining the horizon ray
  step <- p$step * min(g$xres, g$yres)
  ts <- seq(step, d - 0.5 * min(g$xres, g$yres), by = step)
  ts <- ts[ts < d - 0.5 * min(g$xres, g$yres)]
  hz <- NULL
  if (length(ts)) {
    zs <- .sl_interp_cpp(surface$z, g$nr, g$nc, g$xmin, g$ymax, g$xres, g$yres,
                         ox + (tx - ox) * ts / d, oy + (ty - oy) * ts / d)
    gr <- (zs - drop(ts) - eye) / ts
    if (any(!is.na(gr))) {
      k <- which.max(gr)
      hz <- list(distance = ts[k], elevation = zs[k] - drop(ts[k]), gradient = gr[k])
    }
  }
  out <- list(profile = prof, eye = eye, target = tz, target_ground = tz - tgt_h,
              horizon = hz, visible = isTRUE(los$visible == 1),
              angle = los$angle, offset = los$offset, distance = d,
              params = list(obs_h = obs_h, tgt_h = tgt_h,
                            curvature = p$curvature, refraction = p$refraction))
  class(out) <- "sightlines_profile"
  out
}

#' @export
print.sightlines_profile <- function(x, ...) {
  cat("sightlines profile over", .fmt(x$distance, 5), "map units\n")
  cat("  verdict :", if (x$visible) "VISIBLE" else "HIDDEN", "\n")
  cat("  angle   :", .fmt(x$angle, 3), "degrees relative to the horizon ray\n")
  cat("  offset  :", .fmt(x$offset, 3), "m needed to become visible\n")
  invisible(x)
}

#' Plot a sightline profile
#'
#' Terrain (grey), line of sight from the eye to the target (green if
#' visible, red if hidden), horizon ray (dashed) through the terrain point
#' that limits the view (black dot) and, for hidden targets, the offset the
#' target would need (blue segment).
#'
#' @param x a \code{sightlines_profile}.
#' @param ... not used.
#' @return A \code{ggplot} object.
#' @examples
#' surf <- sl_surface(sl_volc())
#' plot(sl_profile(surf, c(2667620, 6479150), c(2667850, 6478800)))
#' @export
plot.sightlines_profile <- function(x, ...) {
  pr <- x$profile
  base <- min(pr$apparent, x$target_ground, x$eye, na.rm = TRUE)
  base <- base - 0.05 * (max(pr$apparent, x$eye, x$target, na.rm = TRUE) - base)
  col <- if (x$visible) "#1B7837" else "#B2182B"
  gg <- ggplot2::ggplot(pr, ggplot2::aes(x = .data$distance)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = base, ymax = .data$apparent),
                         fill = "grey80", colour = "grey40", linewidth = 0.3,
                         na.rm = TRUE) +
    ggplot2::annotate("segment", x = 0, xend = x$distance, y = x$eye, yend = x$target,
                      colour = col, linewidth = 1)
  if (!is.null(x$horizon)) {
    yend <- x$eye + x$horizon$gradient * x$distance
    gg <- gg +
      ggplot2::annotate("segment", x = 0, xend = x$distance, y = x$eye, yend = yend,
                        colour = "grey20", linetype = "dashed") +
      ggplot2::annotate("point", x = x$horizon$distance, y = x$horizon$elevation,
                        size = 2.5)
    if (!x$visible) {
      gg <- gg + ggplot2::annotate("segment", x = x$distance, xend = x$distance,
                                   y = x$target, yend = yend, colour = "#2166AC",
                                   linewidth = 1.2)
    }
  }
  gg +
    ggplot2::annotate("point", x = 0, y = x$eye, shape = 24, fill = "yellow", size = 3) +
    ggplot2::annotate("point", x = x$distance, y = x$target, shape = 21,
                      fill = col, size = 3) +
    ggplot2::labs(x = "distance from the observer (map units)",
                  y = "elevation (m)",
                  title = paste0("Sightline profile: ", if (x$visible) "visible" else "hidden"),
                  subtitle = paste0("angle to horizon ray ", .fmt(x$angle, 3),
                                    " degrees; offset ", .fmt(x$offset, 3), " m")) +
    ggplot2::theme_minimal()
}
