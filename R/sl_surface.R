#' Build a visibility surface (compute once, analyse many times)
#'
#' Prepares a Digital Terrain Model for visibility analysis and stores the
#' default analysis settings (observer and target heights, maximum distance,
#' Earth curvature and refraction, line-of-sight algorithm). The resulting
#' object is then passed to every analysis function of the package
#' (\code{\link{sl_viewshed}}, \code{\link{sl_cumulative}},
#' \code{\link{sl_path}}, \code{\link{sl_network}}, \code{\link{sl_fuzzy}},
#' \code{\link{sl_probable}}),
#' each of which can override any of the defaults.\cr
#'
#' @section Link with movecost:
#' \code{dtm} can be any result produced by the \emph{movecost} package
#' (version 3.0 or later), for instance a \code{movecost_surface} or a
#' \code{movecost_paths} object: the DTM it was computed on is extracted
#' automatically, so that movement and visibility analyses share exactly the
#' same terrain.
#'
#' @section Algorithms:
#' \itemize{
#'   \item \code{"r3"} (default): an exact sightline is traced from the
#'     observer to the centre of every target cell; intervening terrain is
#'     sampled at regular intervals (\code{step} times the cell size) by
#'     bilinear interpolation between cell centres. Accurate, and the reference
#'     against which the other engines are tested.
#'   \item \code{"r2"}: sightlines are cast only towards the cells on the
#'     perimeter of the analysis window, and every cell crossed is evaluated
#'     from the ray passing closest to its centre (Franklin and Ray 1994).
#'     Typically several times faster, with small differences on the margins
#'     of visible areas.
#'   \item \code{"terra"}: delegates to \code{terra::viewshed()}. Only binary
#'     output is available; useful as an independent cross-check.
#' }
#'
#' @section Earth curvature and refraction:
#' With \code{curvature = TRUE}, the terrain at distance \emph{d} from the
#' observer is lowered by \eqn{(1 - k) d^2 / (2R)}, where \emph{R} is the mean
#' Earth radius (6,371 km) and \emph{k} the refraction coefficient
#' (\code{refraction}; 0.13 is a common value for visible light, and GRASS
#' GIS uses 1/7). The effect is negligible within a few kilometres (about 7 cm
#' at 1 km) but grows quickly (about 6.8 m at 10 km, 27 m at 20 km).
#'
#' @param dtm a \code{SpatRaster} (single layer, projected coordinate
#'   reference system, elevations in metres), the path to a raster file in any
#'   format GDAL reads (GeoTIFF, ASCII grid, ...), a \code{raster} package
#'   object, or any object carrying a DTM in \code{$dtm} (such as all
#'   movecost results). See \link{sightlines-inputs}.
#' @param obs_h observer height above the ground (m); default 1.6 (eye level of
#'   a standing adult).
#' @param tgt_h target height above the ground (m); default 0 (the ground
#'   surface itself).
#' @param max_dist maximum distance of analysis (map units); default
#'   \code{Inf} (the whole DTM).
#' @param curvature logical; correct for Earth curvature and refraction
#'   (default \code{TRUE}).
#' @param refraction refraction coefficient \emph{k} (default 0.13).
#' @param algorithm line-of-sight engine: \code{"r3"} (default), \code{"r2"} or
#'   \code{"terra"} (see Details).
#' @param step sampling interval along sightlines, as a fraction of the
#'   (smaller) cell size; default 0.5.
#'
#' @return An object of class \code{sightlines_surface}: a list with the
#'   elevation values (\code{z}), the grid geometry (\code{geom}), the default
#'   parameters (\code{params}) and the cells on the DTM border that hold data
#'   (\code{border}, used to warn about edge effects). The DTM can be retrieved
#'   with \code{\link{sl_dtm}}. Surface objects contain no external pointers,
#'   so they can be saved with \code{saveRDS()} and reused in a new session.
#'
#' @references
#' Franklin, W. R. and Ray, C. (1994). Higher isn't necessarily better:
#' visibility algorithms and experiments. In: Waugh, T. C. and Healey, R. G.
#' (eds), \emph{Advances in GIS Research: Sixth International Symposium on
#' Spatial Data Handling}. London: Taylor and Francis, 751-770.
#'
#' @seealso \code{\link{sl_viewshed}}, \code{\link{sl_cumulative}},
#'   \code{\link{sl_path}}, \code{\link{sl_network}}, \code{\link{sl_fuzzy}},
#'   \code{\link{sl_probable}}
#'
#' @examples
#' surf <- sl_surface(sl_volc(), obs_h = 1.6)
#' surf
#'
#' \donttest{
#' # sharing the terrain of a movecost analysis
#' if (requireNamespace("movecost", quietly = TRUE) &&
#'     utils::packageVersion("movecost") >= "3.0.0") {
#'   mcs <- movecost::mc_surface(movecost::mc_volc(), funct = "t")
#'   surf2 <- sl_surface(mcs)
#' }
#' }
#' @export
sl_surface <- function(dtm, obs_h = 1.6, tgt_h = 0, max_dist = Inf,
                       curvature = TRUE, refraction = 0.13,
                       algorithm = c("r3", "r2", "terra"), step = 0.5) {
  algorithm <- match.arg(algorithm)
  src <- if (.is_movecost(dtm)) class(dtm)[1] else NULL
  r <- .get_dtm(dtm)
  if (terra::nlyr(r) > 1) {
    warning("The DTM has ", terra::nlyr(r), " layers; only the first is used.",
            call. = FALSE)
    r <- r[[1]]
  }
  if (terra::is.lonlat(r)) {
    stop("The DTM has geographic (longitude/latitude) coordinates. Distances ",
         "must be in metres: project it first, e.g. with terra::project().",
         call. = FALSE)
  }
  if (is.na(terra::crs(r)) || terra::crs(r) == "") {
    message("The DTM has no coordinate reference system; map units are ",
            "assumed to be metres.")
  }
  .check_num(obs_h, "obs_h"); .check_num(tgt_h, "tgt_h")
  .check_num(refraction, "refraction")
  if (!is.numeric(max_dist) || length(max_dist) != 1 || max_dist <= 0) {
    stop("'max_dist' must be a single positive number (or Inf).", call. = FALSE)
  }
  if (!is.numeric(step) || step <= 0 || step > 1) {
    stop("'step' must be in (0, 1].", call. = FALSE)
  }

  e <- terra::ext(r)
  geom <- list(nr = terra::nrow(r), nc = terra::ncol(r),
               xmin = e[1], xmax = e[2], ymin = e[3], ymax = e[4],
               xres = terra::xres(r), yres = terra::yres(r),
               crs = terra::crs(r))
  z <- as.numeric(terra::values(r, mat = FALSE))
  if (all(is.na(z))) stop("The DTM contains no data.", call. = FALSE)

  # border cells holding data: viewsheds reaching them may be truncated
  nr <- geom$nr; nc <- geom$nc
  bcells <- unique(c(seq_len(nc), (nr - 1) * nc + seq_len(nc),
                     (seq_len(nr) - 1) * nc + 1, seq_len(nr) * nc))
  bcells <- bcells[!is.na(z[bcells])]
  bxy <- if (length(bcells)) terra::xyFromCell(r, bcells) else matrix(numeric(0), ncol = 2)

  out <- list(z = z, geom = geom,
              params = list(obs_h = obs_h, tgt_h = tgt_h, max_dist = max_dist,
                            curvature = isTRUE(curvature),
                            refraction = refraction, algorithm = algorithm,
                            step = step),
              border = bxy,
              source = src,
              name = names(r))
  class(out) <- "sightlines_surface"
  out
}

.check_num <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x)) {
    stop("'", name, "' must be a single finite number.", call. = FALSE)
  }
}

#' Retrieve the DTM of a sightlines object
#'
#' @param x a \code{sightlines_surface}, or any sightlines result.
#' @return A \code{SpatRaster}.
#' @examples
#' surf <- sl_surface(sl_volc())
#' sl_dtm(surf)
#' @export
sl_dtm <- function(x) {
  if (inherits(x, "sightlines_surface")) return(.dtm_of(x))
  if (is.list(x) && inherits(x$surface, "sightlines_surface")) return(.dtm_of(x$surface))
  stop("'x' must be a sightlines surface or result.", call. = FALSE)
}

#' @export
print.sightlines_surface <- function(x, ...) {
  g <- x$geom; p <- x$params
  cat("sightlines visibility surface\n")
  cat("  grid       :", g$nr, "rows x", g$nc, "columns,",
      .fmt(g$xres), "x", .fmt(g$yres), "map units\n")
  cat("  data cells :", .fmt(sum(!is.na(x$z)), 6), "\n")
  rng <- range(x$z, na.rm = TRUE)
  cat("  elevation  :", .fmt(rng[1]), "to", .fmt(rng[2]), "\n")
  if (!is.null(x$source)) cat("  DTM from   :", x$source, "(movecost)\n")
  cat("  defaults   : observer", p$obs_h, "m, target", p$tgt_h, "m, max distance",
      if (is.finite(p$max_dist)) .fmt(p$max_dist, 6) else "unlimited", "\n")
  cat("               curvature", if (p$curvature) paste0("on (k = ", p$refraction, ")") else "off",
      "; algorithm", p$algorithm, "\n")
  invisible(x)
}
