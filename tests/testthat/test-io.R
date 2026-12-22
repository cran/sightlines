# Inputs, outputs and the movecost link -------------------------------------------

surf <- sl_surface(sl_volc())

test_that("invalid inputs are rejected with clear messages", {
  ll <- terra::rast(nrows = 10, ncols = 10, xmin = 14, xmax = 15, ymin = 35, ymax = 36,
                    crs = "EPSG:4326", vals = 1)
  expect_error(sl_surface(ll), "geographic")
  expect_error(sl_viewshed(surf, c(0, 0)), "outside the DTM")
  expect_error(sl_viewshed(surf, c(2667620, 6479150), algorithm = "terra",
                           output = "angle"), "binary")
  expect_error(sl_viewshed(list(), c(0, 0)), "sl_surface")
})

test_that("observers on NoData cells are rejected", {
  m <- sl_surface(sl_malta_dtm())
  sea <- c(440000, 3983000)
  expect_error(sl_viewshed(m, sea), "NoData")
})

test_that("surfaces survive saveRDS and results survive sl_save", {
  f <- tempfile(fileext = ".rds")
  saveRDS(surf, f)
  s2 <- readRDS(f)
  expect_s4_class(sl_dtm(s2), "SpatRaster")
  vs <- sl_viewshed(surf, c(2667620, 6479150))
  sl_save(vs, f)
  vs2 <- sl_load(f)
  expect_equal(terra::values(vs2$visible), terra::values(vs$visible))
})

test_that("results export to GIS files", {
  vs <- sl_viewshed(surf, c(2667620, 6479150))
  d <- file.path(tempdir(), "sl_export_test")
  f <- sl_export(vs, d, overwrite = TRUE)
  expect_true(all(file.exists(f)))
})

test_that("plot methods return ggplot objects", {
  set.seed(1)
  p <- sl_points_in(surf, n = 3)
  expect_s3_class(plot(surf), "ggplot")
  expect_s3_class(plot(sl_viewshed(surf, p[1, ])), "ggplot")
  expect_s3_class(plot(sl_cumulative(surf, p)), "ggplot")
  expect_s3_class(plot(sl_network(surf, p)), "ggplot")
})

test_that("movecost results are accepted directly", {
  skip_if_not_installed("movecost", minimum_version = "3.0.0")
  mcs <- movecost::mc_surface(movecost::mc_volc(), funct = "t")
  s <- sl_surface(mcs)
  expect_equal(s$source, "movecost_surface")
  expect_equal(s$z, surf$z)
  lcp <- movecost::mc_paths(mcs, origin = movecost::mc_volc_loc(),
                            destin = movecost::mc_destin_loc()[1:2, ])
  vp <- sl_path(s, lcp)
  expect_equal(terra::nlyr(vp$seen), 2)
  vs <- sl_viewshed(s, lcp)       # origin and destinations as observers
  expect_equal(nrow(vs$observers), 3)
  net <- movecost::mc_network(mcs, nodes = movecost::mc_destin_loc()[1:4, ])
  sn <- sl_network(s, net, nperm = 19)
  expect_equal(nrow(sn$sites), 4)
  expect_false(is.null(sn$edges$cost))
  acc <- movecost::mc_accum(mcs, origin = movecost::mc_volc_loc(), time = "m")
  pin <- sl_points_in(s, area = acc, limit = 3, spacing = 40)
  expect_gt(nrow(pin), 0)
  expect_error(sl_points_in(s, area = acc, spacing = 40), "limit")
  bnd <- movecost::mc_boundary(mcs, origin = movecost::mc_volc_loc(), limit = 3, time = "m")
  set.seed(1)
  cv <- sl_cumulative(s, sl_points_in(s, n = 4))
  tt <- sl_test(cv, nsim = 19, background = bnd)
  expect_lt(tt$background.cells, sum(!is.na(s$z)))
})

test_that("the edge-effect message appears once per session for each DTM", {
  old <- options(sightlines.edge_warning = TRUE)
  on.exit(options(old))
  r <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 300, ymin = 0,
                   ymax = 300, crs = "EPSG:32633", vals = 0)
  s <- sl_surface(r)
  expect_message(sl_viewshed(s, c(155, 155)), "Edge effect")
  expect_no_message(sl_viewshed(s, c(105, 105)))
})
