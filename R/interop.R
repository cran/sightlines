# Input conversion, including seamless use of movecost (>= 3.0) results ------
#
# movecost 3.x returns S3 lists of known classes ("movecost_surface",
# "movecost_paths", "movecost_network", ...). sightlines reads their components
# directly, so movecost is not a dependency: results produced by movecost can
# simply be passed to any sightlines function.

.mc_classes <- c("movecost_surface", "movecost_accum", "movecost_paths",
                 "movecost_rank", "movecost_network", "movecost_boundary",
                 "movecost_corridor", "movecost_alloc")

.is_movecost <- function(x) inherits(x, .mc_classes)

# Obtain a DTM SpatRaster from a SpatRaster, a file path, or any object that
# carries one in `$dtm` (all movecost 3.x results do).
.get_dtm <- function(x) {
  if (inherits(x, "SpatRaster")) return(x)
  if (is.character(x) && length(x) == 1L) {
    x <- path.expand(x)
    if (!file.exists(x)) stop("File not found: ", x, call. = FALSE)
    return(terra::rast(x))
  }
  if (inherits(x, c("RasterLayer", "RasterBrick", "RasterStack"))) return(terra::rast(x))
  if (is.list(x) && !is.null(x$dtm)) {
    d <- x$dtm
    if (inherits(d, "PackedSpatRaster")) d <- terra::unwrap(d)
    if (!.valid_rast(d)) {
      stop("The DTM stored in this object is no longer valid (it was probably ",
           "restored with readRDS()). Reload it with movecost::mc_load() or ",
           "pass the DTM directly.", call. = FALSE)
    }
    return(d)
  }
  stop("'dtm' must be a SpatRaster, a raster file path (GeoTIFF, ASCII grid, ",
       "or any format GDAL reads), a 'raster' package object, or an object ",
       "carrying a DTM (for instance any movecost result).", call. = FALSE)
}

# Raster file extensions recognised when an area is given as a file path
.raster_ext <- c("tif", "tiff", "asc", "img", "vrt", "nc", "grd", "sdat",
                 "bil", "hgt", "dem", "adf", "jp2", "png")

# Lower-case file extension
.ext <- function(f) tolower(sub(".*\\.", "", basename(f)))

# Read a vector file of any format GDAL supports (Shapefile, GeoPackage,
# GeoJSON, KML, GML, GPX, ...), or a delimited text file of coordinates.
.read_vector <- function(f, arg) {
  f <- path.expand(f)
  if (!file.exists(f)) stop("File not found for '", arg, "': ", f, call. = FALSE)
  e <- .ext(f)
  if (e %in% c("csv", "txt", "tsv")) {
    df <- if (e == "csv") utils::read.csv(f, check.names = FALSE)
          else utils::read.delim(f, check.names = FALSE)
    return(df)
  }
  layers <- tryCatch(sf::st_layers(f)$name, error = function(e) character(0))
  if (length(layers) > 1) {
    message("'", basename(f), "' contains ", length(layers), " layers; using the ",
            "first ('", layers[1], "'). To use another, read it with ",
            "sf::st_read(file, layer = ...) and pass the result.")
  }
  x <- tryCatch(sf::st_read(f, quiet = TRUE),
                error = function(e) stop("Could not read '", f, "' as vector ",
                                         "data: ", conditionMessage(e), call. = FALSE))
  sf::st_zm(x)
}

# Recognise coordinate columns in a data frame; returns the two column names
# and whether they are geographic (longitude/latitude).
.coord_cols <- function(df) {
  nm <- tolower(names(df))
  pairs <- list(c("x", "y"), c("easting", "northing"), c("east", "north"),
                c("e", "n"), c("lon", "lat"), c("long", "lat"), c("lng", "lat"),
                c("longitude", "latitude"))
  for (p in pairs) {
    if (all(p %in% nm)) {
      return(list(cols = names(df)[match(p, nm)],
                  lonlat = p[2] %in% c("lat", "latitude")))
    }
  }
  num <- names(df)[vapply(df, is.numeric, logical(1))]
  if (length(num) < 2) {
    stop("Could not find coordinate columns: name them x and y (or ",
         "easting/northing, or lon/lat).", call. = FALSE)
  }
  list(cols = num[1:2], lonlat = FALSE)
}

# Convert any supported vector input to sf (no geometry-type check here).
# Accepted: sf, sfc, SpatVector, 'sp' Spatial* objects, file paths (any GDAL
# vector format, or CSV/TXT of coordinates), data frames and matrices of
# coordinates, and a numeric pair c(x, y).
.as_sf <- function(x, surface, arg) {
  if (is.character(x) && length(x) == 1L) x <- .read_vector(x, arg)
  if (inherits(x, "Spatial")) x <- sf::st_as_sf(x)
  if (inherits(x, "SpatVector")) x <- sf::st_as_sf(x)
  if (inherits(x, "sfc")) x <- sf::st_sf(geometry = x)
  if (is.numeric(x) && is.null(dim(x)) && length(x) == 2L) x <- matrix(x, ncol = 2)
  if (is.matrix(x) || (is.data.frame(x) && !inherits(x, "sf"))) {
    x <- as.data.frame(x)
    if (is.null(names(x)) || all(names(x) %in% c("V1", "V2"))) names(x)[1:2] <- c("x", "y")
    cc <- .coord_cols(x)
    crs <- if (cc$lonlat) sf::st_crs(4326) else sf::st_crs(surface$geom$crs)
    x <- sf::st_as_sf(x, coords = cc$cols, crs = crs, remove = FALSE)
  }
  if (!inherits(x, "sf")) return(NULL)
  .to_crs(sf::st_zm(x), surface)
}

# Bring an sf object to the CRS of the surface (assume it when missing)
.to_crs <- function(x, surface) {
  crs <- sf::st_crs(surface$geom$crs)
  if (is.na(sf::st_crs(x))) {
    sf::st_crs(x) <- crs
  } else if (sf::st_crs(x) != crs) {
    x <- sf::st_transform(x, crs)
  }
  x
}

# Convert locations to sf POINT with coordinates and cell numbers
# Accepted: sf/sfc points, SpatVector points, two-column matrix/data frame,
# numeric c(x, y), movecost results (nodes, origins, destinations), and
# sightlines results that carry observers.
.as_points <- function(x, surface, arg = "observer") {
  if (inherits(x, "movecost_network")) {
    x <- x$nodes
  } else if (inherits(x, c("movecost_paths", "movecost_rank"))) {
    x <- if (is.null(x$destin)) x$origin
         else rbind(x$origin[, attr(x$origin, "sf_column")],
                    x$destin[, attr(x$destin, "sf_column")])
  } else if (inherits(x, c("movecost_accum", "movecost_boundary", "movecost_alloc"))) {
    x <- x$origin
  } else if (inherits(x, c("sightlines_viewshed", "sightlines_cumulative",
                           "sightlines_fuzzy", "sightlines_probable"))) {
    x <- x$observers
  } else if (inherits(x, "sightlines_network")) {
    x <- x$sites
  }

  x <- .as_sf(x, surface, arg)
  if (is.null(x)) {
    stop("'", arg, "' must be point locations: a file (Shapefile, GeoPackage, ",
         "GeoJSON, KML, CSV of coordinates, ...), an sf, SpatVector or sp ",
         "object, a matrix or data frame of coordinates, c(x, y), or a ",
         "movecost/sightlines result.", call. = FALSE)
  }
  gt <- unique(as.character(sf::st_geometry_type(x)))
  if (any(gt == "MULTIPOINT")) x <- suppressWarnings(sf::st_cast(x, "POINT"))
  if (!all(as.character(sf::st_geometry_type(x)) == "POINT")) {
    stop("'", arg, "' must contain point geometries only.", call. = FALSE)
  }
  x <- .to_crs(x, surface)
  xy <- sf::st_coordinates(x)[, 1:2, drop = FALSE]
  cells <- .cells_of(surface, xy[, 1], xy[, 2])
  if (anyNA(cells)) {
    stop(sum(is.na(cells)), " location(s) in '", arg,
         "' fall outside the DTM extent.", call. = FALSE)
  }
  nodata <- is.na(surface$z[cells])
  if (any(nodata)) {
    stop(sum(nodata), " location(s) in '", arg, "' fall on NoData cells of ",
         "the DTM (for instance the sea): ", paste(which(nodata), collapse = ", "),
         call. = FALSE)
  }
  att <- sf::st_drop_geometry(x)
  # avoid names clashing with 'id' (GeoPackage field names are case-insensitive)
  clash <- tolower(names(att)) == "id"
  names(att)[clash] <- paste0("orig_", names(att)[clash])
  out <- sf::st_sf(id = seq_len(nrow(x)), att, geometry = sf::st_geometry(x))
  list(sf = out, x = xy[, 1], y = xy[, 2], cells = cells)
}

# Cell numbers (1-based, terra order) for coordinates; NA outside the grid
.cells_of <- function(surface, x, y) {
  g <- surface$geom
  col <- floor((x - g$xmin) / g$xres)
  row <- floor((g$ymax - y) / g$yres)
  # points exactly on the right or bottom edge of the DTM belong to the last cell
  col[col == g$nc & abs(x - g$xmax) < 1e-9] <- g$nc - 1
  row[row == g$nr & abs(y - g$ymin) < 1e-9] <- g$nr - 1
  out <- row * g$nc + col + 1
  out[col < 0 | col >= g$nc | row < 0 | row >= g$nr] <- NA
  out
}

# Convert routes to sf LINESTRING with a path_id column.
# Accepted: sf/sfc lines, SpatVector lines, movecost paths/rank/network results.
.as_lines <- function(x, surface) {
  if (inherits(x, c("movecost_paths", "movecost_rank", "movecost_network"))) {
    x <- x$paths
  } else if (inherits(x, "sightlines_path")) {
    x <- x$paths
  }
  x <- if (is.matrix(x) || is.data.frame(x) && !inherits(x, "sf")) NULL
       else .as_sf(x, surface, "path")
  if (is.null(x)) {
    stop("'path' must be lines: a file (Shapefile, GeoPackage, GeoJSON, KML, ",
         "GPX, ...), an sf, SpatVector or sp object, or a movecost paths, ",
         "rank or network result.", call. = FALSE)
  }
  gt <- as.character(sf::st_geometry_type(x))
  if (any(gt == "MULTILINESTRING")) x <- suppressWarnings(sf::st_cast(x, "LINESTRING"))
  if (!all(as.character(sf::st_geometry_type(x)) == "LINESTRING")) {
    stop("'path' must contain line geometries only.", call. = FALSE)
  }
  x <- .to_crs(x, surface)
  x$path_id <- seq_len(nrow(x))
  x
}

# Convert an area to a logical vector over the surface cells (TRUE = inside).
# Accepted: SpatRaster mask (non-NA, non-zero cells), polygons (sf,
# SpatVector), movecost_boundary, movecost_accum / movecost_corridor together
# with `limit`, and sightlines viewshed or cumulative results (visible cells).
.as_area <- function(x, surface, limit = NULL) {
  n <- surface$geom$nr * surface$geom$nc
  if (is.null(x)) return(!is.na(surface$z))
  if (inherits(x, "movecost_boundary")) x <- x$boundaries
  if (inherits(x, c("movecost_accum", "movecost_corridor"))) {
    if (is.null(limit)) {
      stop("A 'limit' (in the movecost cost unit) is needed to turn a ",
           class(x)[1], " result into an area.", call. = FALSE)
    }
    r <- if (inherits(x, "movecost_accum")) x$accum else x$corridor
    r <- .align(r, surface)
    v <- terra::values(r, mat = TRUE)
    inside <- apply(v <= limit, 1, function(z) any(z, na.rm = TRUE))
    return(inside & !is.na(surface$z))
  }
  if (inherits(x, "sightlines_viewshed")) {
    v <- terra::values(x$visible, mat = TRUE)
    return(apply(v == 1, 1, function(z) any(z, na.rm = TRUE)))
  }
  if (inherits(x, c("sightlines_cumulative", "sightlines_fuzzy"))) {
    v <- terra::values(x$count, mat = FALSE)
    return(!is.na(v) & v > 0)
  }
  if (is.character(x) && length(x) == 1L && .ext(x) %in% .raster_ext) {
    x <- path.expand(x)
    if (!file.exists(x)) stop("File not found: ", x, call. = FALSE)
    x <- terra::rast(x)
  }
  if (inherits(x, c("RasterLayer", "RasterBrick", "RasterStack"))) x <- terra::rast(x)
  if (inherits(x, "SpatRaster")) {
    v <- terra::values(.align(x[[1]], surface), mat = FALSE)
    return(!is.na(v) & v != 0 & !is.na(surface$z))
  }
  if (is.character(x) || inherits(x, c("sfc", "sf", "Spatial"))) {
    x <- .as_sf(x, surface, "area")
    x <- terra::vect(x)
  }
  if (inherits(x, "SpatVector")) {
    if (terra::geomtype(x) != "polygons") {
      stop("An area given as vector data must be made of polygons.", call. = FALSE)
    }
    r <- terra::rasterize(x, .dtm_of(surface), field = 1, background = NA)
    v <- terra::values(r, mat = FALSE)
    return(!is.na(v) & !is.na(surface$z))
  }
  stop("Unsupported area: use polygons (a file or an sf, SpatVector or sp ",
       "object), a raster mask (a file or a SpatRaster), or a movecost or ",
       "sightlines result.", call. = FALSE)
}

# Bring a raster onto the surface grid when geometries differ
.align <- function(r, surface) {
  tmpl <- .dtm_of(surface)
  if (!isTRUE(terra::compareGeom(r, tmpl, stopOnError = FALSE))) {
    if (terra::crs(r) != terra::crs(tmpl)) r <- terra::project(r, tmpl, method = "near")
    else r <- terra::resample(r, tmpl, method = "near")
  }
  r
}
