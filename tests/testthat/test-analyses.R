# Analysis functions ------------------------------------------------------------

surf <- sl_surface(sl_volc())

test_that("cumulative count equals the sum of individual viewsheds", {
  set.seed(1)
  p <- sl_points_in(surf, n = 4)
  cv <- sl_cumulative(surf, p)
  vs <- sl_viewshed(surf, p, output = "binary")
  s <- rowSums(terra::values(vs$visible), na.rm = TRUE)
  expect_equal(as.numeric(terra::values(cv$count)[, 1]), s)
  expect_equal(cv$n, 4)
  expect_true(all(terra::values(cv$proportion) <= 1, na.rm = TRUE))
})

test_that("fuzzy viewshed clarity follows the decay functions", {
  o <- c(2667620, 6479150)
  vs <- sl_viewshed(surf, o, output = "binary")
  v <- terra::values(vs$visible)[, 1]
  xy <- terra::xyFromCell(sl_volc(), seq_along(v))
  d <- sqrt((xy[, 1] - o[1])^2 + (xy[, 2] - o[2])^2)
  for (dc in c("fisher", "exponential", "linear")) {
    fz <- sl_fuzzy(surf, o, b1 = 100, b2 = 150, decay = dc)
    cl <- terra::values(fz$clarity)[, 1]
    expect_true(all(cl[which(v == 0)] == 0))
    vis <- which(v == 1)
    expect_equal(unname(cl[vis]), sightlines:::.decay_r(d[vis], dc, 100, 150))
  }
  # clarity is 0.5 at b1 + b2 for every form
  for (dc in c("fisher", "exponential", "linear")) {
    expect_equal(sightlines:::.decay_r(250, dc, 100, 150), 0.5)
  }
  expect_error(sl_fuzzy(surf, o, b1 = 100), "b2")
})

test_that("Ogburn's (2006) size-sensitive rule reproduces the published values", {
  o <- c(2667620, 6479150)
  # 5 m wide object: 1 arc-minute at 17.2 km, b2 = 16.2 km (Ogburn 2006, Fig. 3)
  b <- sightlines:::.ogburn(NULL, NULL, 5, 1)
  expect_equal(b$b1, 1000)
  expect_equal(b$half, 17189, tolerance = 1e-3)
  expect_equal(b$b2 / 1000, 16.2, tolerance = 0.01)
  # clarity 1/3 at the 1 arc-minute distance, about 0.1 at 30 arc-seconds
  expect_equal(sightlines:::.decay_r(b$half, "ogburn", b$b1, b$b2), 1 / 3)
  d30 <- 5 / (2 * tan(pi / (180 * 120) / 2))
  expect_equal(sightlines:::.decay_r(d30, "ogburn", b$b1, b$b2), 0.1, tolerance = 0.1)
  # in sl_fuzzy: decay defaults to "ogburn" with size; target height = size
  fz <- sl_fuzzy(surf, o, size = 0.1, b1 = 100)
  expect_equal(fz$params$decay, "ogburn")
  expect_equal(fz$params$tgt_h, 0.1)
  expect_equal(fz$params$b1 + fz$params$b2, 0.1 / (2 * tan(pi / (180 * 60) / 2)))
  # Fisher's decay with Ogburn's parameters (FuzzyViewshed toolbox)
  fz2 <- sl_fuzzy(surf, o, size = 0.1, b1 = 100, decay = "fisher")
  expect_equal(fz2$params$decay, "fisher")
  expect_error(sl_fuzzy(surf, o, size = 3, b2 = 10), "not both")
  expect_error(sl_fuzzy(surf, o, size = 0.1), "not beyond b1")
})

test_that("fuzzy max and sum combine observers correctly", {
  set.seed(2)
  p <- sl_points_in(surf, n = 3)
  fmax <- sl_fuzzy(surf, p, b1 = 100, b2 = 150, combine = "max")
  fsum <- sl_fuzzy(surf, p, b1 = 100, b2 = 150, combine = "sum")
  per <- terra::values(fmax$observer_clarity)
  expect_equal(unname(terra::values(fmax$clarity)[, 1]), unname(apply(per, 1, max)))
  expect_equal(unname(terra::values(fsum$clarity)[, 1]), unname(rowSums(per)))
  expect_true(all(terra::values(fmax$clarity) <= 1, na.rm = TRUE))
  cnt <- terra::values(fsum$count)[, 1]
  expect_true(all(terra::values(fsum$clarity)[, 1] <= cnt + 1e-12, na.rm = TRUE))
})

test_that("Monte Carlo test returns a valid p-value and excludes self-visibility", {
  set.seed(3)
  p <- sl_points_in(surf, n = 5)
  cv <- sl_cumulative(surf, p)
  t1 <- sl_test(cv, nsim = 99)
  t2 <- sl_test(cv, nsim = 99, exclude_self = FALSE)
  expect_true(t1$p.value > 0 && t1$p.value <= 1)
  expect_equal(t2$values$value - t1$values$value, rep(1, 5))
  expect_length(t1$null, 99)
})

test_that("self-visibility is excluded correctly for fuzzy viewsheds", {
  set.seed(3)
  p <- sl_points_in(surf, n = 5)
  fmax <- sl_fuzzy(surf, p, b1 = 100, b2 = 150, combine = "max")
  fsum <- sl_fuzzy(surf, p, b1 = 100, b2 = 150, combine = "sum")
  tmax <- sl_test(fmax, nsim = 49)
  tsum <- sl_test(fsum, nsim = 49)
  per <- terra::values(fmax$observer_clarity)
  # expected: for each site, the best / summed clarity from the other sites
  ex_max <- ex_sum <- numeric(5)
  for (i in 1:5) {
    others <- per[fmax$observer_cells[i], -i]
    ex_max[i] <- max(others); ex_sum[i] <- sum(others)
  }
  expect_equal(tmax$values$value, ex_max, tolerance = 1e-6)
  expect_equal(tsum$values$value, ex_sum, tolerance = 1e-6)
  expect_true(all(tmax$values$value <= 1))
})

test_that("points within an area respect n and spacing", {
  set.seed(4)
  expect_equal(nrow(sl_points_in(surf, n = 7)), 7)
  g <- sl_points_in(surf, spacing = 100)
  expect_gt(nrow(g), 10)
  expect_error(sl_points_in(surf), "exactly one")
})

test_that("route visibility and exposure are consistent", {
  route <- sf::st_sf(geometry = sf::st_sfc(sf::st_linestring(rbind(
    c(2667450, 6478800), c(2667700, 6479200), c(2667950, 6479400))),
    crs = sf::st_crs(sl_volc())))
  vp <- sl_path(surf, route, from = c(2667800, 6478850))
  expect_s3_class(vp, "sightlines_path")
  expect_equal(terra::nlyr(vp$seen), 1)
  s <- terra::values(vp$seen)[, 1]
  expect_true(all(s >= 0 & s <= 1, na.rm = TRUE))
  expect_equal(nrow(vp$exposure), nrow(vp$stations))
  expect_equal(vp$stations$n_from, as.numeric(rowSums(vp$exposure)))
  expect_equal(max(vp$stations$along), as.numeric(sf::st_length(route)), tolerance = 1e-6)
})

test_that("intervisibility network is directed and consistent", {
  set.seed(5)
  p <- sl_points_in(surf, n = 6)
  net <- sl_network(surf, p, obs_h = 1.6, tgt_h = 1.6)
  expect_s3_class(net$graph, "igraph")
  expect_equal(igraph::ecount(net$graph), sum(net$matrix))
  expect_equal(net$sites$sees, as.numeric(rowSums(net$matrix)))
  mut <- net$edges$mutual
  expect_true(all(net$edges$visible[mut]))
  # with equal heights sightlines are (almost always) reciprocal
  expect_gt(mean(net$matrix == t(net$matrix)), 0.9)
  cm <- as.matrix(stats::dist(sf::st_coordinates(p)))
  net2 <- sl_network(surf, p, cost = cm, nperm = 49)
  expect_true(is.list(net2$cost_test))
})

test_that("probable viewshed is a probability and reproducible", {
  set.seed(6); a <- sl_probable(surf, c(2667620, 6479150), rmse = 1, nsim = 5)
  set.seed(6); b <- sl_probable(surf, c(2667620, 6479150), rmse = 1, nsim = 5)
  v <- terra::values(a$probability)[, 1]
  expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
  expect_equal(v, terra::values(b$probability)[, 1])
  c2 <- sl_probable(surf, c(2667620, 6479150), rmse = 1, range = 30, nsim = 3)
  expect_s3_class(c2, "sightlines_probable")
})

test_that("sightline profiles agree with the viewshed engine", {
  o <- c(2667620, 6479150)
  vs <- sl_viewshed(surf, o)
  v <- terra::values(vs$visible)[, 1]
  xy <- terra::xyFromCell(sl_dtm(surf), seq_along(v))
  set.seed(7)
  for (k in sample(which(!is.na(v) & v >= 0), 10)) {
    pr <- sl_profile(surf, o, xy[k, ])
    if (sqrt(sum((xy[k, ] - o)^2)) > 15) expect_equal(as.numeric(pr$visible), unname(v[k]))
  }
  expect_s3_class(plot(pr), "ggplot")
})

test_that("Monte Carlo test plot builds with automatic bins", {
  set.seed(8)
  cv <- sl_cumulative(surf, sl_points_in(surf, n = 5))
  expect_s3_class(plot(sl_test(cv, nsim = 49)), "ggplot")
  expect_s3_class(plot(sl_test(cv, nsim = 49, alternative = "two.sided"), bins = 12), "ggplot")
})
