# Correctness of the line-of-sight engines against analytical cases ---------

flat <- function(n = 201, res = 100, z = 0) {
  r <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = n * res, ymin = 0,
                   ymax = n * res, crs = "EPSG:32633")
  terra::values(r) <- z
  r
}

test_that("a flat plane without curvature is entirely visible", {
  r <- flat(51, 10)
  s <- sl_surface(r, curvature = FALSE)
  vs <- suppressMessages(sl_viewshed(s, c(255, 255)))
  expect_true(all(terra::values(vs$visible) == 1))
  expect_true(all(terra::values(vs$offset) == 0))
})

test_that("the horizon on a curved flat Earth matches theory", {
  r <- flat()
  s <- sl_surface(r, obs_h = 1.6, refraction = 0.13)
  vs <- suppressMessages(sl_viewshed(s, c(10050, 10050)))
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  d <- sqrt((xy[, 1] - 10050)^2 + (xy[, 2] - 10050)^2)
  v <- terra::values(vs$visible)[, 1]
  Rp <- 6371008.8 / (1 - 0.13)
  horizon <- sqrt(2 * Rp * 1.6)
  # within one cell of the theoretical horizon
  expect_lt(abs(max(d[v == 1]) - horizon), 100)
  # offset beyond the horizon: height needed to rise above it
  i <- which.min(abs(d - 8000))
  theory <- (d[i] - horizon)^2 / (2 * Rp)
  expect_equal(unname(terra::values(vs$offset)[i, 1]), theory, tolerance = 1e-3)
})

test_that("a wall casts a shadow and the offset is geometrically correct", {
  r <- terra::rast(nrows = 50, ncols = 200, xmin = 0, xmax = 2000, ymin = 0,
                   ymax = 500, crs = "EPSG:32633")
  terra::values(r) <- 0
  xs <- terra::xFromCell(r, seq_len(terra::ncell(r)))
  r[xs > 500 & xs < 520] <- 10
  s <- sl_surface(r, curvature = FALSE)
  vs <- suppressMessages(sl_viewshed(s, c(105, 245)))
  row <- 26
  v <- terra::values(vs$visible)[((row - 1) * 200 + 1):(row * 200), 1]
  xc <- terra::xFromCol(r, 1:200)
  expect_true(all(v[xc < 500] == 1))
  expect_true(all(v[xc > 530] == 0))
  # target at x = 1005 must rise above the line from the eye over the wall
  off <- unname(terra::values(vs$offset)[(row - 1) * 200 + 101, 1])
  expect_equal(off, 1.6 + (10 - 1.6) / (505 - 105) * (1005 - 105), tolerance = 0.02)
  # angle sign agrees with visibility
  a <- terra::values(vs$angle)[, 1]; b <- terra::values(vs$visible)[, 1]
  ok <- !is.na(a)
  expect_true(all((a[ok] >= 0) == (b[ok] == 1)))
})

test_that("r3, r2 and terra engines agree closely on real terrain", {
  s <- sl_surface(sl_volc())
  o <- c(2667620, 6479150)
  a <- terra::values(sl_viewshed(s, o, output = "binary")$visible)[, 1]
  b <- terra::values(sl_viewshed(s, o, output = "binary", algorithm = "r2")$visible)[, 1]
  cc <- terra::values(sl_viewshed(s, o, algorithm = "terra")$visible)[, 1]
  ok <- !is.na(a) & !is.na(cc)
  expect_gt(mean(a[ok] == b[ok]), 0.98)
  expect_gt(mean(a[ok] == cc[ok]), 0.95)
})

test_that("max_dist limits the analysed area", {
  s <- sl_surface(sl_volc())
  vs <- sl_viewshed(s, c(2667620, 6479150), max_dist = 100)
  xy <- terra::xyFromCell(sl_volc(), seq_len(terra::ncell(sl_volc())))
  d <- sqrt((xy[, 1] - 2667620)^2 + (xy[, 2] - 6479150)^2)
  v <- terra::values(vs$visible)[, 1]
  expect_true(all(is.na(v[d > 100])))
  expect_false(anyNA(v[d <= 90]))
})

test_that("a tilted plane is fully visible wherever the observer stands in its cell", {
  # 20% slope, 40 m cells: every point on a plane is visible from above it
  r <- terra::rast(nrows = 60, ncols = 60, xmin = 0, xmax = 2400, ymin = 0,
                   ymax = 2400, crs = "EPSG:32633")
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  terra::values(r) <- 0.2 * xy[, 1]
  s <- sl_surface(r, curvature = FALSE)
  for (o in list(c(1220, 1220), c(1230, 1220), c(1210, 1235))) {
    v <- terra::values(suppressMessages(sl_viewshed(s, o, output = "binary"))$visible)[, 1]
    expect_true(all(v == 1))
  }
  # point-to-point sightlines from off-centre points
  set.seed(1)
  p <- cbind(runif(10, 100, 2300), runif(10, 100, 2300))
  net <- sl_network(s, p, obs_h = 1.6, tgt_h = 0)
  expect_true(all(net$matrix[row(net$matrix) != col(net$matrix)]))
})

test_that("observers on the right and bottom DTM edges are accepted", {
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 100, ymin = 0,
                   ymax = 100, crs = "EPSG:32633", vals = 0)
  s <- sl_surface(r, curvature = FALSE)
  expect_s3_class(suppressMessages(sl_viewshed(s, c(100, 0))), "sightlines_viewshed")
})

test_that("the probable viewshed's range is where error correlation falls to 0.5", {
  h <- sightlines:::.blur_h50(5)
  expect_equal(h, 7.45, tolerance = 0.01)
  expect_equal(sightlines:::.blur_radius(74.5, 10), 5L)
  expect_message(sightlines:::.blur_radius(5, 40), "independent")
})
