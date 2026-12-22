# Input formats: files, sp/raster objects, coordinate tables -----------------

surf <- sl_surface(sl_volc())
crs <- sf::st_crs(sl_volc())
xy <- data.frame(x = c(2667620, 2667700, 2667500), y = c(6479150, 6479300, 6478900))
pts <- sf::st_as_sf(xy, coords = c("x", "y"), crs = crs)
ref <- sl_viewshed(surf, pts, output = "binary")
same <- function(vs) {
  expect_equal(unname(terra::values(vs$visible)), unname(terra::values(ref$visible)))
}
td <- file.path(tempdir(), "sl_inputs")
dir.create(td, showWarnings = FALSE)

test_that("point locations are read from vector files of several formats", {
  for (ext in c("shp", "gpkg", "geojson")) {
    f <- file.path(td, paste0("obs.", ext))
    unlink(f); sf::st_write(pts, f, quiet = TRUE)
    same(sl_viewshed(surf, f, output = "binary"))
  }
})

test_that("point locations are read from CSV files and coordinate tables", {
  f <- file.path(td, "obs.csv")
  utils::write.csv(xy, f, row.names = FALSE)
  same(sl_viewshed(surf, f, output = "binary"))
  # other column names, and a matrix
  same(sl_viewshed(surf, data.frame(Easting = xy$x, Northing = xy$y), output = "binary"))
  same(sl_viewshed(surf, as.matrix(xy), output = "binary"))
  # longitude/latitude columns are reprojected to the DTM's CRS
  ll <- sf::st_coordinates(sf::st_transform(pts, 4326))
  f2 <- file.path(td, "obs_ll.csv")
  utils::write.csv(data.frame(lon = ll[, 1], lat = ll[, 2]), f2, row.names = FALSE)
  same(sl_viewshed(surf, f2, output = "binary"))
})

test_that("points in another CRS are reprojected", {
  same(sl_viewshed(surf, sf::st_transform(pts, 4326), output = "binary"))
  same(sl_viewshed(surf, terra::vect(pts), output = "binary"))
})

test_that("sp objects are accepted", {
  skip_if_not_installed("sp")
  same(sl_viewshed(surf, sf::as_Spatial(pts), output = "binary"))
})

test_that("routes and areas are read from files", {
  route <- sf::st_sf(geometry = sf::st_sfc(sf::st_linestring(rbind(
    c(2667450, 6478800), c(2667700, 6479200))), crs = crs))
  f <- file.path(td, "route.shp")
  unlink(f); sf::st_write(route, f, quiet = TRUE)
  a <- sl_path(surf, route); b <- sl_path(surf, f)
  expect_equal(terra::values(a$seen), terra::values(b$seen))

  poly <- sf::st_buffer(sf::st_sfc(sf::st_point(c(2667700, 6479100)), crs = crs), 150)
  fp <- file.path(td, "area.gpkg")
  unlink(fp); sf::st_write(sf::st_sf(geometry = poly), fp, quiet = TRUE)
  set.seed(1); p1 <- sl_points_in(surf, area = poly, spacing = 50)
  set.seed(1); p2 <- sl_points_in(surf, area = fp, spacing = 50)
  expect_equal(nrow(p1), nrow(p2))

  mask <- terra::rasterize(terra::vect(poly), sl_volc())
  fr <- file.path(td, "mask.tif")
  terra::writeRaster(mask, fr, overwrite = TRUE)
  p3 <- sl_points_in(surf, area = fr, spacing = 50)
  expect_equal(nrow(p3), nrow(p1))
})

test_that("missing files give a clear error", {
  expect_error(sl_viewshed(surf, file.path(td, "nothere.shp")), "File not found")
  expect_error(sl_surface(file.path(td, "nothere.tif")), "File not found")
})

test_that("raster package objects are accepted as DTM", {
  skip_if_not_installed("raster")
  s2 <- sl_surface(raster::raster(sl_volc()))
  expect_equal(s2$z, surf$z)
})
