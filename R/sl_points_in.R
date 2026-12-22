#' Observer or target locations within an area
#'
#' Generates point locations (at cell centres) inside an area, either on a
#' regular grid (\code{spacing}) or at random (\code{n}). Typical uses are
#' building a cumulative viewshed from all the land within a movecost walking
#' catchment ("what can be seen within one hour's walk of the settlement?"),
#' or generating random sites.
#'
#' @param surface a \code{sightlines_surface}.
#' @param area \code{NULL} (all DTM cells holding data), a raster mask or
#'   polygons (as files or as objects; see \link{sightlines-inputs}), a
#'   \code{movecost_boundary}
#'   result, a \code{movecost_accum} or \code{movecost_corridor} result
#'   together with \code{limit}, or a sightlines viewshed or cumulative result
#'   (its visible cells).
#' @param n number of random locations (sampled without replacement).
#' @param spacing distance between locations of a regular grid (map units);
#'   rounded to a whole number of cells. Give either \code{n} or
#'   \code{spacing}.
#' @param limit cost limit, used when \code{area} is a movecost accumulated
#'   cost or corridor result.
#'
#' @return An \code{sf} object of points with an \code{id} column.
#'
#' @examples
#' surf <- sl_surface(sl_volc())
#' set.seed(3)
#' p <- sl_points_in(surf, n = 10)
#' g <- sl_points_in(surf, spacing = 100)
#' nrow(g)
#'
#' \donttest{
#' # every 200 m within a 30-minute walk (movecost >= 3.0)
#' if (requireNamespace("movecost", quietly = TRUE) &&
#'     utils::packageVersion("movecost") >= "3.0.0") {
#'   dtm <- movecost::mc_volc()
#'   mcs <- movecost::mc_surface(dtm, funct = "t")
#'   acc <- movecost::mc_accum(mcs, origin = movecost::mc_volc_loc(), time = "m")
#'   surf <- sl_surface(mcs)
#'   obs <- sl_points_in(surf, area = acc, limit = 5, spacing = 60)
#' }
#' }
#' @export
sl_points_in <- function(surface, area = NULL, n = NULL, spacing = NULL,
                         limit = NULL) {
  .check_surface(surface)
  if (is.null(n) == is.null(spacing)) {
    stop("Give exactly one of 'n' and 'spacing'.", call. = FALSE)
  }
  inside <- .as_area(area, surface, limit)
  cells <- which(inside)
  if (!length(cells)) stop("The area contains no DTM cells with data.", call. = FALSE)
  g <- surface$geom
  if (!is.null(n)) {
    if (n > length(cells)) stop("'n' exceeds the number of cells in the area (",
                                length(cells), ").", call. = FALSE)
    cells <- cells[sample.int(length(cells), n)]
  } else {
    k <- max(1L, round(spacing / min(g$xres, g$yres)))
    row <- (cells - 1) %/% g$nc
    col <- (cells - 1) %% g$nc
    off <- k %/% 2
    cells <- cells[(row %% k == off) & (col %% k == off)]
    if (!length(cells)) stop("'spacing' is too large for this area.", call. = FALSE)
  }
  row <- (cells - 1) %/% g$nc
  col <- (cells - 1) %% g$nc
  df <- data.frame(id = seq_along(cells),
                   x = g$xmin + (col + 0.5) * g$xres,
                   y = g$ymax - (row + 0.5) * g$yres)
  sf::st_as_sf(df, coords = c("x", "y"), crs = sf::st_crs(g$crs), remove = FALSE)
}
