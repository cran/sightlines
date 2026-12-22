#' Export results to GIS files
#'
#' Writes the raster layers of a sightlines result to GeoTIFF and its vector
#' components (observers, stations, routes, sightlines) to GeoPackage, for use
#' in QGIS or other GIS software.
#'
#' @param x a sightlines result (viewshed, cumulative, path, network or
#'   fuzzy or probable).
#' @param dir output folder (created if needed).
#' @param prefix file name prefix (default \code{"sightlines"}).
#' @param overwrite logical; overwrite existing files (default \code{FALSE}).
#' @return The paths of the files written, invisibly.
#' @examples
#' vs <- sl_viewshed(sl_surface(sl_volc()), c(2667620, 6479150))
#' f <- sl_export(vs, dir = tempdir())
#' basename(f)
#' @export
sl_export <- function(x, dir, prefix = "sightlines", overwrite = FALSE) {
  if (!inherits(x, c("sightlines_viewshed", "sightlines_cumulative", "sightlines_path",
                     "sightlines_network", "sightlines_fuzzy",
                     "sightlines_probable"))) {
    stop("'x' must be a sightlines result.", call. = FALSE)
  }
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  files <- character(0)
  for (nm in names(x)) {
    el <- x[[nm]]
    f <- NULL
    if (inherits(el, "SpatRaster")) {
      f <- file.path(dir, paste0(prefix, "_", nm, ".tif"))
      terra::writeRaster(el, f, overwrite = overwrite)
    } else if (inherits(el, "sf")) {
      f <- file.path(dir, paste0(prefix, "_", nm, ".gpkg"))
      if (file.exists(f)) {
        if (!overwrite) stop("File exists: ", f, call. = FALSE)
        unlink(f)
      }
      sf::st_write(el, f, quiet = TRUE)
    }
    files <- c(files, f)
  }
  invisible(files)
}

#' Save and load sightlines results
#'
#' Result objects contain \code{terra} rasters, which hold external pointers
#' and cannot be restored by a plain \code{saveRDS()}/\code{readRDS()}.
#' \code{sl_save()} wraps all rasters (\code{terra::wrap()}) before saving;
#' \code{sl_load()} unwraps them. Surface objects need no special treatment.
#'
#' @param x a sightlines object.
#' @param file path of the \code{.rds} file.
#' @return \code{sl_save()} returns \code{file} invisibly; \code{sl_load()}
#'   returns the restored object.
#' @examples
#' vs <- sl_viewshed(sl_surface(sl_volc()), c(2667620, 6479150))
#' f <- tempfile(fileext = ".rds")
#' sl_save(vs, f)
#' vs2 <- sl_load(f)
#' @export
sl_save <- function(x, file) {
  cls <- class(x)
  y <- lapply(unclass(x), function(el) if (inherits(el, "SpatRaster")) terra::wrap(el) else el)
  attr(y, "sl_class") <- cls
  saveRDS(y, file)
  invisible(file)
}

#' @rdname sl_save
#' @export
sl_load <- function(file) {
  y <- readRDS(file)
  cls <- attr(y, "sl_class")
  attr(y, "sl_class") <- NULL
  y <- lapply(y, function(el) if (inherits(el, "PackedSpatRaster")) terra::unwrap(el) else el)
  class(y) <- cls
  y
}
