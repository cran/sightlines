# R wrappers around the C++ engines -------------------------------------------

# One observer: returns a list of numeric vectors (visible, angle, offset,
# distance) over all cells of the surface.
.run_viewshed <- function(surface, x, y, obs_h, tgt_h, max_dist, algorithm,
                          z = surface$z) {
  g <- surface$geom; p <- surface$params
  if (algorithm == "terra") return(.run_terra(surface, x, y, obs_h, tgt_h, max_dist, z))
  res <- .sl_viewshed_cpp(z, g$nr, g$nc, g$xmin, g$ymax, g$xres, g$yres,
                          x, y, obs_h, tgt_h, max_dist, p$refraction,
                          p$curvature, .algo_code(algorithm), p$step)
  if (!isTRUE(res$ok)) stop("Observer at (", x, ", ", y, ") is outside the DTM ",
                            "or on a NoData cell.", call. = FALSE)
  res
}

# terra::viewshed() as an alternative (binary only) engine
.run_terra <- function(surface, x, y, obs_h, tgt_h, max_dist, z) {
  g <- surface$geom; p <- surface$params
  r <- .dtm_of(surface)
  terra::values(r) <- z
  curvcoef <- if (p$curvature) 1 - p$refraction else 0
  v <- terra::viewshed(r, loc = c(x, y), observer = obs_h, target = tgt_h,
                       curvcoef = curvcoef, output = "yes/no")
  vis <- as.numeric(terra::values(v, mat = FALSE))
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  d <- sqrt((xy[, 1] - x)^2 + (xy[, 2] - y)^2)
  vis[is.na(z) | d > max_dist] <- NA
  d[is.na(vis)] <- NA
  list(visible = vis, angle = rep(NA_real_, length(vis)),
       offset = rep(NA_real_, length(vis)), distance = d, ok = TRUE)
}

# Several observers: count, summed clarity and maximum clarity vectors
.run_cumulative <- function(surface, x, y, obs_h, tgt_h, max_dist, algorithm,
                            decay = "none", b1 = NA_real_, b2 = NA_real_,
                            z = surface$z) {
  g <- surface$geom; p <- surface$params
  obs_h <- rep_len(obs_h, length(x))
  if (algorithm == "terra") {
    cnt <- wsum <- wmax <- rep(NA_real_, length(z))
    for (i in seq_along(x)) {
      r <- .run_terra(surface, x[i], y[i], obs_h[i], tgt_h, max_dist, z)
      v <- r$visible
      ev <- !is.na(v)
      fresh <- ev & is.na(cnt)
      cnt[fresh] <- 0; wsum[fresh] <- 0; wmax[fresh] <- 0
      w <- ifelse(ev & v == 1, .decay_r(r$distance, decay, b1, b2), 0)
      cnt[ev] <- cnt[ev] + v[ev]
      wsum[ev] <- wsum[ev] + w[ev]
      wmax[ev] <- pmax(wmax[ev], w[ev])
    }
    return(list(count = cnt, weighted = wsum, wmax = wmax, ok = rep(TRUE, length(x))))
  }
  .sl_cumulative_cpp(z, g$nr, g$nc, g$xmin, g$ymax, g$xres, g$yres,
                     as.numeric(x), as.numeric(y), as.numeric(obs_h), tgt_h,
                     max_dist, p$refraction, p$curvature, .algo_code(algorithm),
                     p$step, .decay_code(decay), as.numeric(b1), as.numeric(b2))
}

# Point-to-point sightlines (vectorised over pairs)
.run_los <- function(surface, ox, oy, tx, ty, obs_h, tgt_h, z = surface$z) {
  g <- surface$geom; p <- surface$params
  n <- length(ox)
  .sl_los_cpp(z, g$nr, g$nc, g$xmin, g$ymax, g$xres, g$yres,
              as.numeric(ox), as.numeric(oy), as.numeric(tx), as.numeric(ty),
              rep_len(as.numeric(obs_h), n), rep_len(as.numeric(tgt_h), n),
              p$refraction, p$curvature, p$step)
}

# Edge effects: report observers whose analysis window reaches DTM border
# cells holding data (the viewshed may be truncated there). The message is
# shown once per R session for each DTM, to avoid repeating it at every call.
.sl_env <- new.env(parent = emptyenv())

.dtm_key <- function(surface, max_dist = Inf) {
  g <- surface$geom
  paste(g$nr, g$nc, g$xmin, g$ymax, g$xres, g$yres, length(surface$border),
        max_dist, sep = "_")
}

.edge_check <- function(surface, x, y, max_dist) {
  b <- surface$border
  if (!nrow(b) || !isTRUE(getOption("sightlines.edge_warning", TRUE))) {
    return(invisible(integer(0)))
  }
  hit <- vapply(seq_along(x), function(i) {
    any(sqrt((b[, 1] - x[i])^2 + (b[, 2] - y[i])^2) <= max_dist)
  }, logical(1))
  key <- .dtm_key(surface, max_dist)
  if (any(hit) && is.null(.sl_env$edge_shown[[key]])) {
    if (is.null(.sl_env$edge_shown)) .sl_env$edge_shown <- list()
    .sl_env$edge_shown[[key]] <- TRUE
    message("Edge effect: the analysis window of ", sum(hit), " observer(s) ",
            "reaches the DTM border where terrain data continue; visibility ",
            "beyond the DTM extent is unknown (consider a larger DTM or a ",
            "smaller 'max_dist'). This message is shown once per session for ",
            "each DTM and maximum distance; silence it with ",
            "options(sightlines.edge_warning = FALSE).")
  }
  invisible(which(hit))
}

# Check algorithm/output compatibility
.check_algo <- function(algorithm, output = "binary") {
  algorithm <- match.arg(algorithm, c("r3", "r2", "terra"))
  if (algorithm == "terra" && any(output != "binary")) {
    stop("The 'terra' engine returns binary visibility only; use algorithm ",
         "'r3' or 'r2' for angle and offset outputs.", call. = FALSE)
  }
  algorithm
}

# Distance-decay parameter checks (all forms: b1 >= 0, b2 > 0)
.check_decay <- function(decay, b1, b2) {
  if (decay == "none") return(invisible(TRUE))
  ok <- function(v) is.numeric(v) && length(v) == 1 && is.finite(v)
  if (!ok(b1) || b1 < 0 || !ok(b2) || b2 <= 0) {
    stop("Distance decay needs 'b1' (distance of full clarity, >= 0) and 'b2' ",
         "(further distance at which clarity halves, > 0), in map units.",
         call. = FALSE)
  }
  invisible(TRUE)
}
