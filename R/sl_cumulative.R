#' Cumulative viewshed
#'
#' Counts, for every cell, the number of observers from which it is visible
#' (Wheatley 1995). The result can be tested against random locations with
#' \code{\link{sl_test}}.
#'
#' @details
#' A cumulative viewshed is the cell-by-cell sum of the binary viewsheds of
#' all observers: every sightline counts as 1, however long it is. To weight
#' sightlines by distance (a cell seen at 300 m counting more than one seen at
#' 5 km), use \code{\link{sl_fuzzy}} instead, which implements Fisher's (1994)
#' fuzzy viewshed and can combine several observers.\cr
#'
#' \strong{Self-visibility}: an observer always sees its own cell, so cells
#' holding observers include that trivial count. The map shows it;
#' \code{\link{sl_test}} removes it when testing.
#'
#' @param surface a \code{sightlines_surface}.
#' @param observers observer locations (see \code{\link{sl_viewshed}}); for
#'   the classic analysis of site intervisibility, the sites themselves. To use
#'   every location within an area (for instance a movecost walking
#'   catchment), see \code{\link{sl_points_in}}.
#' @param obs_h,tgt_h,max_dist,algorithm override the surface defaults.
#'
#' @return An object of class \code{sightlines_cumulative}: a list with
#'   \code{count} (\code{SpatRaster}: number of observers that see each cell),
#'   \code{proportion} (count divided by the number of observers),
#'   \code{observers} (\code{sf}), \code{n}, \code{params} and
#'   \code{surface}. Cells analysed by no observer (beyond \code{max_dist}
#'   from all of them) are NA.
#'
#' @references
#' Wheatley, D. (1995). Cumulative viewshed analysis: a GIS-based method for
#' investigating intervisibility, and its archaeological application. In:
#' Lock, G. and Stancic, Z. (eds), \emph{Archaeology and Geographical
#' Information Systems: A European Perspective}. London: Taylor and Francis,
#' 171-186.
#'
#' Fisher, P. F. (1994). Probable and fuzzy models of the viewshed operation.
#' In: Worboys, M. F. (ed.), \emph{Innovations in GIS}. London: Taylor and
#' Francis, 161-175.
#'
#' @seealso \code{\link{sl_test}}, \code{\link{sl_fuzzy}},
#'   \code{\link{sl_points_in}}
#'
#' @examples
#' surf <- sl_surface(sl_volc())
#' set.seed(1)
#' obs <- sl_points_in(surf, n = 5)
#' cv <- sl_cumulative(surf, obs)
#' cv
#' plot(cv)
#' plot(cv, layer = "proportion")
#' @export
sl_cumulative <- function(surface, observers, obs_h = NULL, tgt_h = NULL,
                          max_dist = NULL, algorithm = NULL) {
  .check_surface(surface)
  obs_h <- .par(obs_h, surface, "obs_h")
  tgt_h <- .par(tgt_h, surface, "tgt_h")
  max_dist <- .par(max_dist, surface, "max_dist")
  algorithm <- .check_algo(.par(algorithm, surface, "algorithm"))

  pts <- .as_points(observers, surface, "observers")
  n <- length(pts$x)
  .edge_check(surface, pts$x, pts$y, max_dist)
  res <- .run_cumulative(surface, pts$x, pts$y, obs_h, tgt_h, max_dist, algorithm)

  out <- list(count = .rast_like(surface, res$count, "count"),
              proportion = .rast_like(surface, res$count / n, "proportion"),
              observers = pts$sf,
              observer_cells = pts$cells,
              observer_xy = cbind(pts$x, pts$y),
              n = n,
              params = list(obs_h = rep_len(obs_h, n), tgt_h = tgt_h,
                            max_dist = max_dist, algorithm = algorithm),
              surface = surface)
  class(out) <- "sightlines_cumulative"
  out
}

#' @export
print.sightlines_cumulative <- function(x, ...) {
  v <- terra::values(x$count, mat = FALSE)
  cat("sightlines cumulative viewshed:", x$n, "observers; engine",
      x$params$algorithm, "\n")
  cat("  analysed cells   :", .fmt(sum(!is.na(v)), 6), "\n")
  cat("  seen by >= 1     :", .fmt(100 * mean(v > 0, na.rm = TRUE)), "% of analysed cells\n")
  cat("  max count        :", max(v, na.rm = TRUE), "(observers' own cells included)\n")
  invisible(x)
}
