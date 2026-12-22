#' Monte Carlo test of a cumulative or fuzzy viewshed
#'
#' Tests whether a set of target locations is more (or less) visible from the
#' observers than random locations would be. With the default
#' \code{targets = NULL}, the targets are the observers themselves: this is
#' the classic question "are these sites more intervisible than expected by
#' chance?" (Wheatley 1995). With other targets it asks, for instance, whether
#' burial monuments lie in areas highly visible from settlements.
#'
#' @details
#' \strong{What is tested.} For a cumulative viewshed
#' (\code{\link{sl_cumulative}}), the value of a location is the number of
#' observers that see it. For a fuzzy viewshed (\code{\link{sl_fuzzy}}), it is
#' the combined clarity: the best clarity (\code{combine = "max"}) or the
#' summed clarity (\code{combine = "sum"}).\cr
#'
#' \strong{Procedure.} The statistic (mean or median value at the targets) is
#' compared with its distribution over \code{nsim} sets of the same number of
#' locations drawn at random, without replacement, from the cells of
#' \code{background}. The p-value is \eqn{(1 + \#\{sim \ge obs\}) / (nsim + 1)}
#' for \code{alternative = "greater"} (and symmetrically otherwise).\cr
#'
#' \strong{Relation to Wheatley (1995).} Wheatley compared the cumulative
#' values at the sites with the distribution over the whole study area using
#' a one-sample Kolmogorov-Smirnov test. Here a Monte Carlo comparison is used
#' instead, for two reasons: cumulative values are counts with many ties,
#' which violate the continuity assumption of the Kolmogorov-Smirnov test; and
#' Monte Carlo testing makes the null hypothesis explicit (random sets of the
#' same size drawn from a stated background), so that alternative backgrounds
#' can be used.\cr
#'
#' \strong{Self-visibility.} An observer always sees its own cell. When
#' targets coincide with observers, that trivial sightline would inflate the
#' observed statistic. With \code{exclude_self = TRUE} (default):
#' \itemize{
#'   \item counts: the observers located in the target's cell are subtracted;
#'   \item summed clarity: their clarity (practically 1) is subtracted;
#'   \item best clarity (max): the maximum cannot be "un-combined", so the
#'     value of each such target is recomputed from the \emph{other}
#'     observers with exact point-to-point sightlines. These agree exactly
#'     with the \code{"r3"} engine; if \code{x} was computed with
#'     \code{"r2"} or \code{"terra"}, the recomputed targets and the
#'     background come from slightly different engines (in practice they
#'     agree on more than 99\% of sightlines), so use \code{"r3"} for final
#'     results;
#'   \item cells holding observers are removed from the background, so that
#'     random locations are never credited with self-visibility either.
#' }
#' Self-visibility is defined by cell: when several observers share one cell
#' (for instance two springs 20 m apart on a 40 m grid), they are all
#' excluded from each other's value, because the grid cannot tell them apart.
#' Thin such clusters, or use a finer DTM, if their mutual visibility matters.\cr
#'
#' \strong{What the null hypothesis is.} The random locations are scored
#' against the \emph{fixed} viewshed of the real observers: the test asks
#' whether the targets are seen by more of the observers than random
#' locations are. It does not compare the observers with random sets of
#' observers (which would require recomputing a viewshed for every
#' simulation); this follows the logic of Wheatley's (1995) test.\cr
#'
#' \strong{Background.} The choice of background defines the null hypothesis.
#' The default (all analysed cells) asks whether targets are more visible than
#' anywhere in the study area; a more specific background (for instance land
#' of the same elevation range, or within a movecost walking catchment) gives
#' a more specific test.\cr
#'
#' \strong{Caveat.} Visibility values are strongly spatially autocorrelated,
#' and site locations may depend on factors (such as elevation) that also
#' drive visibility. A significant result shows that the targets differ from
#' the chosen background, not that visibility was the reason for their
#' placement (Lake and Woodman 2003).
#'
#' @param x a \code{sightlines_cumulative} or \code{sightlines_fuzzy} result.
#' @param targets locations to test (see \code{\link{sl_viewshed}} for the
#'   accepted formats); default: the observers of \code{x}.
#' @param nsim number of random sets (default 999).
#' @param background area from which random locations are drawn: \code{NULL}
#'   (all cells analysed in \code{x}), a raster mask or polygons (as files or
#'   as objects; see \link{sightlines-inputs}), a \code{movecost_boundary}
#'   result, or a
#'   \code{movecost_accum} / \code{movecost_corridor} result together with
#'   \code{limit}.
#' @param limit cost limit, used when \code{background} is a movecost
#'   accumulated cost or corridor result.
#' @param statistic \code{"mean"} (default) or \code{"median"}.
#' @param alternative \code{"greater"} (default), \code{"less"} or
#'   \code{"two.sided"}.
#' @param exclude_self logical; remove self-visibility (default \code{TRUE}).
#'
#' @return An object of class \code{sightlines_test}: a list with the
#'   observed statistic, the simulated values (\code{null}), the p-value, the
#'   ratio of the observed statistic to the mean of the simulated values
#'   (\code{ratio}), the target values (\code{values}, \code{sf}), and the
#'   settings. Plot it to see the null distribution.
#'
#' @references
#' Wheatley, D. (1995). Cumulative viewshed analysis: a GIS-based method for
#' investigating intervisibility, and its archaeological application. In:
#' Lock, G. and Stancic, Z. (eds), \emph{Archaeology and Geographical
#' Information Systems: A European Perspective}. London: Taylor and Francis,
#' 171-186.
#'
#' Lake, M. W. and Woodman, P. E. (2003). Visibility studies in archaeology: a
#' review and case study. \emph{Environment and Planning B: Planning and
#' Design} 30(5), 689-707.
#'
#' @examples
#' surf <- sl_surface(sl_volc())
#' set.seed(2)
#' sites <- sl_points_in(surf, n = 6)
#' tst <- sl_test(sl_cumulative(surf, sites), nsim = 199)
#' tst
#' plot(tst)
#'
#' # testing clarity instead of counts
#' fz <- sl_fuzzy(surf, sites, b1 = 100, b2 = 150)
#' sl_test(fz, nsim = 199)
#' @export
sl_test <- function(x, targets = NULL, nsim = 999, background = NULL,
                    limit = NULL, statistic = c("mean", "median"),
                    alternative = c("greater", "less", "two.sided"),
                    exclude_self = TRUE) {
  if (!inherits(x, c("sightlines_cumulative", "sightlines_fuzzy"))) {
    stop("'x' must be a result of sl_cumulative() or sl_fuzzy().", call. = FALSE)
  }
  statistic <- match.arg(statistic)
  alternative <- match.arg(alternative)
  surface <- x$surface
  fuzzy <- inherits(x, "sightlines_fuzzy")
  layer <- if (!fuzzy) "count" else paste0("clarity (", x$params$combine, ")")
  vals <- terra::values(if (fuzzy) x$clarity else x$count, mat = FALSE)

  tg <- if (is.null(targets)) {
    list(sf = x$observers, cells = x$observer_cells,
         x = x$observer_xy[, 1], y = x$observer_xy[, 2])
  } else {
    .as_points(targets, surface, "targets")
  }
  obs_vals <- vals[tg$cells]
  if (isTRUE(exclude_self)) obs_vals <- .exclude_self(x, tg, obs_vals)
  if (anyNA(obs_vals)) {
    warning(sum(is.na(obs_vals)), " target(s) lie outside the analysed area ",
            "and are ignored.", call. = FALSE)
  }
  ok <- !is.na(obs_vals)
  k <- sum(ok)
  if (k < 2) stop("At least two targets inside the analysed area are needed.",
                  call. = FALSE)

  inside <- .as_area(background, surface, limit) & !is.na(vals)
  if (isTRUE(exclude_self)) inside[x$observer_cells] <- FALSE
  pool <- which(inside)
  if (length(pool) < k) {
    stop("The background holds fewer cells (", length(pool), ") than targets (",
         k, ").", call. = FALSE)
  }
  if (!all(tg$cells[ok] %in% c(pool, x$observer_cells))) {
    message("Some targets lie outside the background area.")
  }
  fstat <- if (statistic == "mean") mean else stats::median
  obs_stat <- fstat(obs_vals[ok])
  pv <- vals[pool]
  null <- vapply(seq_len(nsim), function(i) fstat(pv[sample.int(length(pv), k)]),
                 numeric(1))
  p <- switch(alternative,
              greater = (1 + sum(null >= obs_stat)) / (nsim + 1),
              less = (1 + sum(null <= obs_stat)) / (nsim + 1),
              two.sided = min(1, 2 * min((1 + sum(null >= obs_stat)) / (nsim + 1),
                                         (1 + sum(null <= obs_stat)) / (nsim + 1))))
  tv <- tg$sf
  tv$value <- obs_vals
  out <- list(statistic = obs_stat, null = null, p.value = p,
              ratio = obs_stat / mean(null), values = tv, n = k, nsim = nsim,
              layer = layer, stat.name = statistic, alternative = alternative,
              exclude_self = exclude_self, background.cells = length(pool),
              background.mean = mean(pv))
  class(out) <- "sightlines_test"
  out
}

# Remove self-visibility from the target values (see sl_test details)
.exclude_self <- function(x, tg, v) {
  oc <- x$observer_cells
  same <- lapply(tg$cells, function(cl) which(oc == cl))
  hit <- lengths(same) > 0
  if (!any(hit)) return(v)
  if (inherits(x, "sightlines_cumulative")) {
    return(v - lengths(same))
  }
  p <- x$params
  g <- x$surface$geom
  # distance from each observer to the centre of its own cell
  ccx <- g$xmin + (((oc - 1) %% g$nc) + 0.5) * g$xres
  ccy <- g$ymax - (((oc - 1) %/% g$nc) + 0.5) * g$yres
  dself <- sqrt((x$observer_xy[, 1] - ccx)^2 + (x$observer_xy[, 2] - ccy)^2)
  wself <- .decay_r(dself, p$decay, p$b1, p$b2)
  if (p$combine == "sum") {
    return(v - vapply(same, function(j) sum(wself[j]), numeric(1)))
  }
  # max: recompute from the other observers with exact sightlines
  for (i in which(hit)) {
    others <- setdiff(seq_along(oc), same[[i]])
    if (!length(others)) { v[i] <- 0; next }
    tcx <- g$xmin + (((tg$cells[i] - 1) %% g$nc) + 0.5) * g$xres
    tcy <- g$ymax - (((tg$cells[i] - 1) %/% g$nc) + 0.5) * g$yres
    los <- .run_los(x$surface, x$observer_xy[others, 1], x$observer_xy[others, 2],
                    rep(tcx, length(others)), rep(tcy, length(others)),
                    p$obs_h[others], p$tgt_h)
    seen <- !is.na(los$visible) & los$visible == 1 & los$distance <= p$max_dist
    v[i] <- if (any(seen)) max(.decay_r(los$distance[seen], p$decay, p$b1, p$b2)) else 0
  }
  v
}

#' @export
print.sightlines_test <- function(x, ...) {
  cat("sightlines Monte Carlo test\n")
  cat("  targets            :", x$n, if (x$exclude_self) "(self-visibility excluded)" else "", "\n")
  cat("  layer / statistic  :", x$layer, "/", x$stat.name, "\n")
  cat("  observed           :", .fmt(x$statistic, 4), "\n")
  cat("  simulated mean     :", .fmt(mean(x$null), 4), " (ratio", .fmt(x$ratio, 3), ")\n")
  cat("  simulated 95% range:", .fmt(stats::quantile(x$null, 0.025), 4), "to",
      .fmt(stats::quantile(x$null, 0.975), 4), "\n")
  cat("  p-value            :", format.pval(x$p.value, digits = 3),
      "(", x$alternative, ";", x$nsim, "simulations )\n")
  cat("  background cells   :", .fmt(x$background.cells, 6), "\n")
  invisible(x)
}
