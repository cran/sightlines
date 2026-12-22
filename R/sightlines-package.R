#' sightlines: visibility analysis on terrain rasters
#'
#' sightlines computes viewsheds from Digital Terrain Models with a native
#' C++ line-of-sight engine, and provides the analyses most used in landscape
#' archaeology and landscape studies that are not otherwise available in R:
#' continuous visibility outputs (angle above the horizon, offset needed to be
#' visible), cumulative viewsheds with Monte Carlo significance testing, fuzzy
#' viewsheds (distance decay of visual clarity), probable viewsheds
#' (uncertainty due to DTM error), visibility from and of routes, and directed
#' intervisibility networks.
#'
#' \strong{Workflow}: build a visibility surface once with
#' \code{\link{sl_surface}}, then reuse it with the analysis functions. All
#' results are plotted on demand with \code{plot()} (ggplot2), exported with
#' \code{\link{sl_export}}, and saved with \code{\link{sl_save}}.
#'
#' \strong{Link with movecost}: results of the \emph{movecost} package
#' (version 3.0 or later) can be passed directly: a movecost surface (or any
#' movecost result) as the terrain of \code{\link{sl_surface}}; least-cost
#' paths, ranked paths and networks as routes in \code{\link{sl_path}};
#' movecost networks as sites (with their cost matrix) in
#' \code{\link{sl_network}}; cost boundaries and accumulated cost surfaces as
#' areas in \code{\link{sl_points_in}} and as backgrounds in
#' \code{\link{sl_test}}. movecost is not a dependency.
#'
#' @section Function reference by category:
#' \strong{Core}: \code{\link{sl_surface}}, \code{\link{sl_dtm}}.\cr
#' \strong{Analyses}: \code{\link{sl_profile}} (one sightline),
#' \code{\link{sl_viewshed}} (single or multiple viewsheds),
#' \code{\link{sl_cumulative}} (cumulative viewshed),
#' \code{\link{sl_fuzzy}} (fuzzy viewshed: distance decay),
#' \code{\link{sl_test}} (Monte Carlo test of cumulative or fuzzy
#' viewsheds), \code{\link{sl_probable}} (probable viewshed: DTM error),
#' \code{\link{sl_path}} (visibility along routes), \code{\link{sl_network}}
#' (intervisibility network), \code{\link{sl_points_in}} (locations within an
#' area).\cr
#' \strong{Visualisation}: \code{plot()} methods for every result.\cr
#' \strong{Input/output}: \code{\link{sl_export}}, \code{\link{sl_save}},
#' \code{\link{sl_load}}.\cr
#' \strong{Sample data}: \code{\link{sl_volc}}, \code{\link{sl_malta_dtm}},
#' \code{\link{sl_springs}}.
#'
#' @name sightlines-package
#' @aliases sightlines
#' @keywords internal
#' @useDynLib sightlines, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom rlang .data
#' @importFrom terra rast
#' @importFrom sf st_crs
"_PACKAGE"
