## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6.5,
                      fig.height = 5, dpi = 72, out.width = "90%")
options(sightlines.edge_warning = FALSE)
has_mc <- requireNamespace("movecost", quietly = TRUE) &&
  utils::packageVersion("movecost") >= "3.0.0"

## -----------------------------------------------------------------------------
library(sightlines)

## -----------------------------------------------------------------------------
# apparent drop of distant terrain (m), with refraction coefficient k = 0.13
d <- c(1, 2, 5, 10, 20, 50) * 1000
data.frame(distance_km = d / 1000,
           drop_m = round((1 - 0.13) * d^2 / (2 * 6371008.8), 2))

## -----------------------------------------------------------------------------
surf <- sl_surface(sl_volc(), obs_h = 1.6, tgt_h = 0)
surf
plot(surf)

## ----fig.height = 3.6---------------------------------------------------------
obs <- c(2667620, 6479150)
pr1 <- sl_profile(surf, obs, target = c(2667410, 6479402))
pr2 <- sl_profile(surf, obs, target = c(2667538, 6479540))
plot(pr1)
plot(pr2)

## -----------------------------------------------------------------------------
vs <- sl_viewshed(surf, obs)
vs$summary
plot(vs)

## -----------------------------------------------------------------------------
plot(vs, layer = "angle")

## -----------------------------------------------------------------------------
plot(vs, layer = "offset")

## ----echo = FALSE, fig.height = 3.5-------------------------------------------
# illustrative diagram: sightlines used by the r3 and r2 engines on a 13 x 13 grid
n <- 13; ctr <- (n + 1) / 2
cells <- expand.grid(x = 1:n, y = 1:n)
per <- cells[cells$x %in% c(1, n) | cells$y %in% c(1, n), ]
mk <- function(tg, lab) data.frame(x = ctr, y = ctr, xend = tg$x, yend = tg$y, engine = lab)
rays <- rbind(mk(cells[!(cells$x == ctr & cells$y == ctr), ], "r3: a sightline to every cell"),
              mk(per, "r2: sightlines to the edge cells only"))
ggplot2::ggplot() +
  ggplot2::geom_tile(data = cells, ggplot2::aes(x = x, y = y), fill = "white",
                     colour = "grey80") +
  ggplot2::geom_segment(data = rays, ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
                        colour = "#B2182B", linewidth = 0.25) +
  ggplot2::annotate("point", x = ctr, y = ctr, shape = 24, fill = "yellow", size = 3) +
  ggplot2::facet_wrap(~ factor(engine, levels = unique(rays$engine))) + ggplot2::coord_equal() +
  ggplot2::theme_void()

## -----------------------------------------------------------------------------
o <- c(2667500, 6478900)
v3 <- terra::values(sl_viewshed(surf, o, output = "binary")$visible)[, 1]
v2 <- terra::values(sl_viewshed(surf, o, output = "binary", algorithm = "r2")$visible)[, 1]
vt <- terra::values(sl_viewshed(surf, o, algorithm = "terra")$visible)[, 1]
ok <- !is.na(v3) & !is.na(vt)
c(r3_vs_r2 = mean(v3[ok] == v2[ok]), r3_vs_terra = mean(v3[ok] == vt[ok]))

## -----------------------------------------------------------------------------
malta <- sl_surface(sl_malta_dtm(), max_dist = 5000, algorithm = "r2")
springs <- sl_springs()
cv <- sl_cumulative(malta, springs)
cv
plot(cv)

## -----------------------------------------------------------------------------
set.seed(123)
tst <- sl_test(cv, nsim = 199)
tst
plot(tst)

## -----------------------------------------------------------------------------
dtm <- sl_malta_dtm()
el <- terra::extract(dtm, springs)[, 2]
same_range <- (dtm >= min(el)) & (dtm <= max(el))
set.seed(123)
sl_test(cv, nsim = 199, background = same_range)

## ----echo = FALSE, fig.height = 3.2-------------------------------------------
# the three decay functions offered by sl_fuzzy(), with b1 = 500 and b2 = 1000
dd <- seq(0, 5000, by = 25)
u <- pmax(dd - 500, 0) / 1000
dec <- rbind(data.frame(d = dd, w = 1 / (1 + u^2), f = "fisher"),
             data.frame(d = dd, w = 2^(-u), f = "exponential"),
             data.frame(d = dd, w = pmax(0, 1 - 0.5 * u), f = "linear"))
ggplot2::ggplot(dec, ggplot2::aes(d, w, colour = f)) +
  ggplot2::geom_line(linewidth = 1) +
  ggplot2::geom_vline(xintercept = c(500, 1500), linetype = "dotted") +
  ggplot2::annotate("text", x = c(500, 1500), y = 0.05, hjust = -0.1, size = 3,
                    label = c("b1", "b1 + b2")) +
  ggplot2::labs(x = "distance (m)", y = "clarity", colour = "decay") +
  ggplot2::theme_minimal() + ggplot2::theme(legend.position = "bottom")

## -----------------------------------------------------------------------------
fz1 <- sl_fuzzy(surf, obs, b1 = 100, b2 = 150)
fz1
plot(fz1)

## -----------------------------------------------------------------------------
# distance (m) at which objects of different widths subtend 1 arc-minute
s <- c(1, 2, 5, 10, 20)
data.frame(width_m = s, one_arcmin_m = round(s / (2 * tan(pi / (180 * 60) / 2))))

## -----------------------------------------------------------------------------
malta15 <- sl_surface(sl_malta_dtm(), max_dist = 15000, algorithm = "r2")
mon <- sl_fuzzy(malta15, springs[1, ], size = 3)
mon
plot(mon)

## -----------------------------------------------------------------------------
fz_max <- sl_fuzzy(malta, springs, b1 = 500, b2 = 1000, combine = "max")
fz_sum <- sl_fuzzy(malta, springs, b1 = 500, b2 = 1000, combine = "sum")
plot(fz_max)
plot(fz_sum)

## -----------------------------------------------------------------------------
set.seed(123)
tst_fz <- sl_test(fz_max, nsim = 199)
tst_fz

## ----eval = has_mc------------------------------------------------------------
mcs <- movecost::mc_surface(movecost::mc_volc(), funct = "t")
lcp <- movecost::mc_paths(mcs, origin = movecost::mc_volc_loc(),
                          destin = movecost::mc_destin_loc()[1:2, ])
surf_mc <- sl_surface(mcs)                   # the same terrain as movecost
watch <- movecost::mc_destin_loc()[5:6, ]    # two viewpoints
vp <- sl_path(surf_mc, lcp, from = watch)
vp$summary
plot(vp, path = 1)
plot(vp, path = 1, exposure = "count")   # how many viewpoints see each stretch
plot(vp, type = "profile")

## ----eval = has_mc------------------------------------------------------------
acc <- movecost::mc_accum(mcs, origin = movecost::mc_volc_loc(), time = "m")
obs5 <- sl_points_in(surf_mc, area = acc, limit = 5, spacing = 40)
cv5 <- sl_cumulative(surf_mc, obs5, algorithm = "r2")
plot(cv5, layer = "proportion", show_observers = FALSE)

## ----eval = has_mc------------------------------------------------------------
net <- movecost::mc_network(mcs, nodes = movecost::mc_destin_loc())
set.seed(42)                             # for the permutation test
sn <- sl_network(surf_mc, net, obs_h = 1.6, tgt_h = 1.6)
sn
plot(sn)
igraph::degree(sn$graph, mode = "in")   # how many sites see each site

## -----------------------------------------------------------------------------
set.seed(1)
pv <- sl_probable(surf, obs, rmse = 1, range = 30, nsim = 30, algorithm = "r2")
pv$summary
plot(pv)

