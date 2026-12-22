#' Accepted input formats
#'
#' sightlines accepts spatial data in all the formats commonly used in R and
#' GIS software, so that data prepared in QGIS, ArcGIS or other R packages
#' can be used directly. Inputs in a different coordinate reference system
#' (CRS) are reprojected to that of the DTM automatically; inputs without a
#' CRS are assumed to share the DTM's CRS.
#'
#' @section Terrain (the \code{dtm} argument of \code{sl_surface}):
#' \itemize{
#'   \item a \code{terra} \code{SpatRaster};
#'   \item the path to a raster file in any format GDAL reads (GeoTIFF,
#'     ESRI ASCII grid, Erdas Imagine, SAGA, NetCDF, ...);
#'   \item a \code{raster} package object (\code{RasterLayer});
#'   \item any movecost (>= 3.0) result, whose DTM is used.
#' }
#'
#' @section Locations (observers, targets, sites, 'from' points):
#' \itemize{
#'   \item the path to a vector file in any format GDAL reads: Shapefile
#'     (\code{.shp}), GeoPackage (\code{.gpkg}), GeoJSON, KML, GML, GPX, ...
#'     For files holding several layers, the first is used (read another with
#'     \code{sf::st_read(file, layer = ...)} and pass the result);
#'   \item the path to a delimited text file (\code{.csv}, \code{.txt},
#'     \code{.tsv}) with coordinate columns;
#'   \item an \code{sf} or \code{sfc} object, a \code{terra}
#'     \code{SpatVector}, or an \code{sp} \code{Spatial*} object;
#'   \item a data frame or matrix of coordinates;
#'   \item a numeric vector \code{c(x, y)} for a single location;
#'   \item a movecost result (its origins, destinations or network nodes) or
#'     a sightlines result (its observers or sites).
#' }
#' Coordinate columns in data frames and text files are recognised by name:
#' \code{x}/\code{y}, \code{easting}/\code{northing}, \code{east}/\code{north},
#' \code{e}/\code{n}, or \code{lon}/\code{lat} (also \code{long},
#' \code{lng}, \code{longitude}, \code{latitude}), in any letter case.
#' Longitude/latitude columns are read as WGS84 (EPSG:4326) and reprojected
#' to the DTM's CRS. Otherwise the first two numeric columns are used, in the
#' DTM's CRS. Multipoints are split into points, and Z or M coordinates are
#' dropped.
#'
#' @section Routes (the \code{path} argument of \code{sl_path}):
#' Vector files (as above, including GPX tracks), \code{sf}, \code{SpatVector}
#' or \code{sp} lines, and movecost least-cost paths, ranked paths and
#' networks. Multilinestrings are split into lines.
#'
#' @section Areas (in sl_test and sl_points_in):
#' \itemize{
#'   \item polygons: vector files (as above), \code{sf}, \code{SpatVector} or
#'     \code{sp} objects;
#'   \item raster masks (cells that are not NA and not 0): raster files
#'     (\code{.tif}, \code{.asc}, ...), \code{SpatRaster} or \code{raster}
#'     objects, reprojected or resampled to the DTM grid if needed;
#'   \item movecost cost boundaries, or accumulated cost and corridor
#'     results together with a cost \code{limit};
#'   \item sightlines viewshed, cumulative or fuzzy results (their visible
#'     cells).
#' }
#'
#' @examples
#' surf <- sl_surface(sl_volc())
#' # a Shapefile of two observers, written and read back
#' obs <- sf::st_as_sf(data.frame(x = c(2667620, 2667700), y = c(6479150, 6479300)),
#'                     coords = c("x", "y"), crs = sf::st_crs(sl_volc()))
#' f <- file.path(tempdir(), "observers.shp")
#' unlink(list.files(tempdir(), "^observers\\.", full.names = TRUE))
#' sf::st_write(obs, f, quiet = TRUE)
#' vs <- sl_viewshed(surf, f)
#'
#' # a CSV file with x and y columns
#' f2 <- file.path(tempdir(), "observers.csv")
#' utils::write.csv(data.frame(x = c(2667620, 2667700), y = c(6479150, 6479300)),
#'                  f2, row.names = FALSE)
#' vs2 <- sl_viewshed(surf, f2)
#' @name sightlines-inputs
NULL
