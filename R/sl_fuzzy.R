#' Fuzzy viewshed (distance decay of visual clarity)
#'
#' A binary viewshed treats a cell seen at 200 m exactly like one seen at
#' 10 km. Fisher's (1994) \emph{fuzzy viewshed} replaces the yes/no answer
#' with a degree of visual clarity between 0 and 1: 1 for visible cells close
#' to the observer, decreasing with distance, and 0 for hidden cells.
#'
#' @details
#' \strong{Clarity.} For a visible cell at distance \emph{d}, clarity is 1 up
#' to \code{b1} and then declines; hidden cells have clarity 0. With
#' \eqn{u = (d - b_1) / b_2} beyond \code{b1}, four decay forms are offered:
#' \itemize{
#'   \item \code{"fisher"}: \eqn{1 / (1 + u^2)}, the membership function of
#'     Fisher (1994). Clarity is 0.5 at \code{b1 + b2} (the "crossover point").
#'   \item \code{"ogburn"}: \eqn{1 / (1 + 2 u^2)}, Ogburn's (2006, p. 410)
#'     size-sensitive modification. Clarity is 1/3 at \code{b1 + b2} and 0.5
#'     at \eqn{b_1 + b_2 / \sqrt{2}}. It is the default when \code{size} is
#'     given (see below).
#'   \item \code{"exponential"}: \eqn{2^{-u}}, clarity 0.5 at \code{b1 + b2};
#'   \item \code{"linear"}: \eqn{1 - 0.5 u}, clarity 0.5 at \code{b1 + b2},
#'     reaching 0 at \code{b1 + 2 b2}.
#' }
#' The first two come from the literature. The exponential and linear forms
#' do not: they are offered so that the sensitivity of a conclusion to the
#' \emph{shape} of the decay can be checked with parameters of the same
#' meaning as Fisher's.\cr
#'
#' \strong{Target size-sensitive fuzzy viewshed (Ogburn 2006).} Fisher's
#' parameters describe the general clarity of a view, whatever is looked at.
#' Ogburn (2006) made the decay depend on the size of the object, through the
#' visual angle it subtends: an object of width \emph{s} subtends an angle
#' \eqn{\beta} at the distance \eqn{d = s / (2 \tan(\beta / 2))}, that is
#' about 3,440 times its width for \eqn{\beta} = 1 arc-minute, the limit of
#' recognition acuity for normal (20/20) vision. Ogburn's rule, used when
#' \code{size} is given, is:
#' \itemize{
#'   \item \code{b1} = 1 km (following Fisher; the foreground where
#'     atmospheric extinction is negligible);
#'   \item \code{b2} = the distance from \code{b1} to the point where the
#'     object subtends 1 arc-minute: \eqn{b_2 = s / (2 \tan(\beta/2)) - b_1};
#'   \item the decay \eqn{1 / (1 + 2 u^2)}: the factor 2 gives the 1
#'     arc-minute distance a clarity of 1/3 rather than 0.5, because objects
#'     at the limit of recognition under ideal conditions should not be rated
#'     as half visible; it also places the 30 arc-second distance (the
#'     extreme of recognition acuity) at a clarity of about 0.1 (Ogburn 2006,
#'     p. 410).
#' }
#' For example, a 5 m wide object subtends 1 arc-minute at 17.2 km, so
#' \code{b2} = 16.2 km, as in Ogburn's Fig. 3. The \code{acuity} argument
#' changes the visual angle (Ogburn's Fig. 3 also shows 2 and 3
#' arc-minutes). Ogburn's \emph{s} is the object's \emph{width}, i.e. the
#' dimension facing the viewer. Sightlines, however, need the object's
#' height: when \code{size} is given and \code{tgt_h} is not, the target
#' height is set to \code{size}, which assumes an object about as tall as it
#' is wide (as Ogburn's Inca storehouses, about 4 x 4.5 m and 4-5 m high).
#' Set \code{tgt_h} explicitly otherwise. To reproduce the FuzzyViewshed
#' toolbox for ArcGIS (Alberti 2017), which uses Fisher's decay without
#' Ogburn's factor 2, use \code{decay = "fisher"} together with \code{size}.\cr
#'
#' \strong{Several observers.} The clarity layers of several observers can be
#' combined in two ways (\code{combine}):
#' \itemize{
#'   \item \code{"max"} (default): each cell takes the clarity of the best
#'     view any observer has of it. This is the standard union of fuzzy sets
#'     (Zadeh 1965), so the result remains a fuzzy viewshed (values 0-1),
#'     answering "how clearly can this cell be seen from at least one
#'     observer?".
#'   \item \code{"sum"}: the clarities are added. This is not a fuzzy-set
#'     operation: it extends Wheatley's (1995) cumulative viewshed by weighting
#'     each sightline by its clarity. Values range from 0 to the number of
#'     observers, and read as an "equivalent number of observers seeing the
#'     cell at close range". It answers "how much visual attention does this
#'     cell receive overall?".
#' }
#' Both combined layers can be tested with \code{\link{sl_test}}.\cr
#'
#' \strong{Terminology.} Fisher (1994) distinguishes the \emph{fuzzy}
#' viewshed (vagueness due to distance, this function) from the
#' \emph{probable} viewshed (uncertainty due to DTM error, see
#' \code{\link{sl_probable}}).
#'
#' @param surface a \code{sightlines_surface}.
#' @param observers observer location(s) (formats as in
#'   \code{\link{sl_viewshed}}).
#' @param b1 distance of full clarity (map units, >= 0). With \code{size},
#'   defaults to 1000 (Fisher 1994; Ogburn 2006).
#' @param size width (m) of the object looked at, i.e. its dimension facing
#'   the viewer (Ogburn 2006); if given, \code{b2} is derived from it with
#'   Ogburn's rule (see Details), and must not be given.
#' @param acuity visual angle (arc-minutes) at which the object is rated at
#'   Ogburn's threshold clarity, used with \code{size} (default 1, the limit
#'   of recognition acuity for normal vision).
#' @param b2 further distance beyond \code{b1} at which clarity halves (map
#'   units, > 0).
#' @param decay decay form: \code{"fisher"}, \code{"ogburn"},
#'   \code{"exponential"} or \code{"linear"} (see Details). Default:
#'   \code{"ogburn"} when \code{size} is given, \code{"fisher"} otherwise.
#' @param combine how several observers are combined: \code{"max"} (default)
#'   or \code{"sum"} (see Details).
#' @param per_observer logical; also return one clarity layer per observer
#'   (default \code{TRUE} for up to 20 observers).
#' @param obs_h,tgt_h,max_dist,algorithm override the surface defaults.
#'
#' @return An object of class \code{sightlines_fuzzy}: a list with
#'   \code{clarity} (\code{SpatRaster}: the combined clarity), \code{count}
#'   (number of observers that see each cell, for reference),
#'   \code{observer_clarity} (one layer per observer, or \code{NULL}),
#'   \code{observers} (\code{sf}), \code{summary} (areas with clarity >= 0.5
#'   and >= 0.9), \code{params} and \code{surface}.
#'
#' @references
#' Fisher, P. F. (1994). Probable and fuzzy models of the viewshed operation.
#' In: Worboys, M. F. (ed.), \emph{Innovations in GIS}. London: Taylor and
#' Francis, 161-175.
#'
#' Ogburn, D. E. (2006). Assessing the level of visibility of cultural objects
#' in past landscapes. \emph{Journal of Archaeological Science} 33(3),
#' 405-413. \doi{10.1016/j.jas.2005.08.005}
#'
#' Alberti, G. (2017). Fuzzy Viewshed ArcGIS toolbox.
#' \url{https://github.com/gianmarcoalberti/FuzzyViewshed}
#'
#' Wheatley, D. (1995). Cumulative viewshed analysis: a GIS-based method for
#' investigating intervisibility, and its archaeological application. In:
#' Lock, G. and Stancic, Z. (eds), \emph{Archaeology and Geographical
#' Information Systems: A European Perspective}. London: Taylor and Francis,
#' 171-186.
#'
#' Zadeh, L. A. (1965). Fuzzy sets. \emph{Information and Control} 8(3),
#' 338-353.
#'
#' @seealso \code{\link{sl_cumulative}}, \code{\link{sl_test}},
#'   \code{\link{sl_probable}}
#'
#' @examples
#' surf <- sl_surface(sl_volc(), algorithm = "r2")
#' fz <- sl_fuzzy(surf, c(2667620, 6479150), b1 = 100, b2 = 150)
#' fz
#' plot(fz)
#'
#' # several observers: best view (max) or overall attention (sum)
#' set.seed(1)
#' obs <- sl_points_in(surf, n = 4)
#' plot(sl_fuzzy(surf, obs, b1 = 100, b2 = 150, combine = "max"))
#' plot(sl_fuzzy(surf, obs, b1 = 100, b2 = 150, combine = "sum"))
#'
#' # Ogburn's (2006) size-sensitive rule: an object 3 m wide
#' \donttest{
#' malta <- sl_surface(sl_malta_dtm(), max_dist = 15000, algorithm = "r2")
#' mon <- sl_fuzzy(malta, sl_springs()[1, ], size = 3)
#' mon
#' plot(mon)
#' }
#' @export
sl_fuzzy <- function(surface, observers, b1 = NULL, b2 = NULL, size = NULL,
                     acuity = 1, decay = c("fisher", "ogburn", "exponential", "linear"),
                     combine = c("max", "sum"), per_observer = NULL,
                     obs_h = NULL, tgt_h = NULL, max_dist = NULL,
                     algorithm = NULL) {
  .check_surface(surface)
  decay <- if (missing(decay)) { if (is.null(size)) "fisher" else "ogburn" } else match.arg(decay)
  combine <- match.arg(combine)
  ogb <- .ogburn(b1, b2, size, acuity)
  b1 <- ogb$b1; b2 <- ogb$b2
  .check_decay(decay, b1, b2)
  obs_h <- .par(obs_h, surface, "obs_h")
  if (is.null(tgt_h) && !is.null(size)) tgt_h <- size
  tgt_h <- .par(tgt_h, surface, "tgt_h")
  max_dist <- .par(max_dist, surface, "max_dist")
  algorithm <- .check_algo(.par(algorithm, surface, "algorithm"))

  pts <- .as_points(observers, surface, "observers")
  n <- length(pts$x)
  obs_h <- rep_len(obs_h, n)
  if (is.null(per_observer)) per_observer <- n <= 20
  .edge_check(surface, pts$x, pts$y, max_dist)

  res <- .run_cumulative(surface, pts$x, pts$y, obs_h, tgt_h, max_dist,
                         algorithm, decay, b1, b2)
  comb <- if (combine == "max") res$wmax else res$weighted

  per <- NULL
  if (isTRUE(per_observer)) {
    lst <- lapply(seq_len(n), function(i) {
      r <- .run_viewshed(surface, pts$x[i], pts$y[i], obs_h[i], tgt_h,
                         max_dist, algorithm)
      ifelse(r$visible == 1, .decay_r(r$distance, decay, b1, b2), r$visible)
    })
    per <- .rast_like(surface, do.call(cbind, lst), paste0("clarity_", seq_len(n)))
  }

  km2 <- .cell_km2(surface)
  summ <- data.frame(
    visible_km2 = sum(res$count > 0, na.rm = TRUE) * km2,
    clarity_ge_0.9_km2 = sum(res$wmax >= 0.9, na.rm = TRUE) * km2,
    clarity_ge_0.5_km2 = sum(res$wmax >= 0.5, na.rm = TRUE) * km2)

  out <- list(clarity = .rast_like(surface, comb,
                                   if (combine == "max") "clarity_max" else "clarity_sum"),
              count = .rast_like(surface, res$count, "count"),
              observer_clarity = per,
              observers = pts$sf,
              observer_cells = pts$cells,
              observer_xy = cbind(pts$x, pts$y),
              n = n, summary = summ,
              params = list(b1 = b1, b2 = b2, size = size, acuity = acuity,
                            half_dist = ogb$half, decay = decay, combine = combine,
                            obs_h = obs_h, tgt_h = tgt_h, max_dist = max_dist,
                            algorithm = algorithm),
              surface = surface)
  class(out) <- "sightlines_fuzzy"
  out
}

#' @export
print.sightlines_fuzzy <- function(x, ...) {
  p <- x$params
  cat("sightlines fuzzy viewshed (distance decay):", x$n, "observer(s)\n")
  m <- function(v) format(round(v), big.mark = ",", scientific = FALSE, trim = TRUE)
  cat("  decay      :", .decay_label(p$decay), "; full clarity up to", m(p$b1),
      "; clarity 0.5 at", m(.half50(p$decay, p$b1, p$b2)), "map units\n")
  if (!is.null(p$size)) cat("  size rule  : object", p$size, "m wide subtends", p$acuity,
                            "arc-minute(s) at", m(p$half_dist), "m (clarity",
                            sprintf("%.2f)", .decay_r(p$half_dist, p$decay, p$b1, p$b2)), "\n")
  if (x$n > 1) cat("  combined by:", p$combine,
                   if (p$combine == "max") "(best view, 0-1)" else
                     "(summed clarity, equivalent observers)", "\n")
  cat("  areas (km2), best view: visible", .fmt(x$summary$visible_km2),
      "; clarity >= 0.5", .fmt(x$summary$clarity_ge_0.5_km2),
      "; clarity >= 0.9", .fmt(x$summary$clarity_ge_0.9_km2), "\n")
  invisible(x)
}

# Resolve b1/b2, possibly from object size (Ogburn 2006)
.ogburn <- function(b1, b2, size, acuity) {
  if (!is.null(size)) {
    if (!is.null(b2)) stop("Give either 'b2' or 'size', not both.", call. = FALSE)
    if (!is.numeric(size) || length(size) != 1 || !is.finite(size) || size <= 0) {
      stop("'size' must be a single positive number (m).", call. = FALSE)
    }
    if (!is.numeric(acuity) || length(acuity) != 1 || acuity <= 0) {
      stop("'acuity' must be a single positive number (arc-minutes).", call. = FALSE)
    }
    if (is.null(b1)) b1 <- 1000
    # Ogburn (2006, p. 410): tan(beta / 2) = s / (2 d)
    half <- size / (2 * tan(acuity / 60 * pi / 180 / 2))
    if (half <= b1) {
      stop("An object of ", size, " m subtends ", acuity, " arc-minute(s) at ",
           round(half), " m, which is not beyond b1 = ", b1, " m. Use a smaller ",
           "'b1' or a larger 'size'.", call. = FALSE)
    }
    return(list(b1 = b1, b2 = half - b1, half = half))
  }
  if (is.null(b1) || is.null(b2)) {
    stop("Give 'b1' and 'b2', or 'size' (and optionally 'b1') to derive them ",
         "from the object's size (Ogburn 2006).", call. = FALSE)
  }
  list(b1 = b1, b2 = b2, half = NULL)
}

# Distance at which clarity is 0.5, for each decay form
.half50 <- function(decay, b1, b2) {
  if (decay == "ogburn") b1 + b2 / sqrt(2) else b1 + b2
}
