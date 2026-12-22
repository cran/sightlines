#' Sample data bundled with sightlines
#'
#' Sample datasets, shipped as standard GIS files (GeoTIFF and GeoPackage) and
#' read on demand. They are the same as those of the \emph{movecost} package,
#' so that examples combining the two packages run on identical data.
#' \itemize{
#'   \item \code{sl_volc()}: DTM of a volcano (Maungawhau/Mt Eden area,
#'     Auckland), about 10 m resolution, EPSG:27200; \code{SpatRaster}.
#'   \item \code{sl_malta_dtm()}: DTM of Malta, 40 m resolution, EPSG:23033,
#'     with the sea as NoData; \code{SpatRaster}.
#'   \item \code{sl_springs()}: 49 springs on the island of Malta; \code{sf}.
#' }
#'
#' @return A \code{SpatRaster} (\code{sl_volc()}, \code{sl_malta_dtm()}) or an
#'   \code{sf} object (\code{sl_springs()}).
#' @examples
#' sl_volc()
#' \donttest{
#' malta <- sl_malta_dtm()
#' springs <- sl_springs()
#' }
#' @name sightlines-data
NULL

.sl_file <- function(f) {
  p <- system.file("extdata", f, package = "sightlines")
  if (p == "") stop(f, " not found; reinstall the package.", call. = FALSE)
  p
}

#' @rdname sightlines-data
#' @export
sl_volc <- function() terra::rast(.sl_file("volc.tif"))

#' @rdname sightlines-data
#' @export
sl_malta_dtm <- function() terra::rast(.sl_file("malta_dtm_40.tif"))

#' @rdname sightlines-data
#' @export
sl_springs <- function() sf::st_read(.sl_file("springs.gpkg"), quiet = TRUE)
