# Internal helpers shared across the package -----------------------------------

# Format a number compactly for printing
.fmt <- function(x, digits = 3) {
  format(signif(x, digits), big.mark = ",", scientific = FALSE, trim = TRUE)
}

# Algorithm label -> integer code used by the C++ engine
.algo_code <- function(algorithm) {
  switch(algorithm, r3 = 1L, r2 = 2L,
         stop("Unknown algorithm '", algorithm, "'.", call. = FALSE))
}

# Distance-decay label -> integer code used by the C++ engine
.decay_code <- function(decay) {
  switch(decay, none = 0L, linear = 1L, exponential = 2L, fisher = 3L, ogburn = 4L,
         stop("Unknown decay '", decay, "'.", call. = FALSE))
}

# Resolve an analysis parameter: explicit argument, otherwise surface default
.par <- function(value, surface, name) {
  if (is.null(value)) surface$params[[name]] else value
}

# Rebuild the DTM SpatRaster from the values stored in a sightlines_surface.
# Keeping plain values (rather than only a SpatRaster pointer) makes surface
# objects safe to save with saveRDS() and reload in a new session.
.dtm_of <- function(surface) {
  g <- surface$geom
  r <- terra::rast(nrows = g$nr, ncols = g$nc,
                   xmin = g$xmin, xmax = g$xmax, ymin = g$ymin, ymax = g$ymax,
                   crs = g$crs)
  terra::values(r) <- surface$z
  names(r) <- "elevation"
  r
}

# Empty SpatRaster on the surface grid, filled with `vals`
.rast_like <- function(surface, vals, name) {
  r <- .dtm_of(surface)
  k <- if (is.matrix(vals)) ncol(vals) else 1L
  if (k > 1) r <- terra::rast(r, nlyrs = k)
  terra::values(r) <- vals
  names(r) <- name
  r
}

# Check that a SpatRaster pointer is still valid (not a stale object restored
# with readRDS without unwrapping)
.valid_rast <- function(x) {
  inherits(x, "SpatRaster") &&
    isTRUE(tryCatch({ terra::nrow(x); TRUE }, error = function(e) FALSE))
}

# Count of observers whose own cell coincides with each of the given cells
.self_counts <- function(target_cells, observer_cells) {
  tab <- table(observer_cells)
  out <- as.numeric(tab[as.character(target_cells)])
  out[is.na(out)] <- 0
  out
}

# Area of one cell in square kilometres
.cell_km2 <- function(surface) surface$geom$xres * surface$geom$yres / 1e6

# Distance-decay weight ("clarity"), identical to the C++ engine: full clarity
# up to b1, clarity 0.5 at b1 + b2.
.decay_r <- function(d, decay, b1, b2) {
  if (decay == "none") return(rep(1, length(d)))
  u <- pmax(d - b1, 0) / b2
  switch(decay,
         fisher = 1 / (1 + u^2),
         ogburn = 1 / (1 + 2 * u^2),
         linear = pmax(0, 1 - 0.5 * u),
         exponential = 2^(-u))
}

# Display label of a decay form (argument values stay lower case)
.decay_label <- function(decay) {
  switch(decay, fisher = "Fisher", ogburn = "Ogburn", exponential = "exponential",
         linear = "linear", decay)
}
