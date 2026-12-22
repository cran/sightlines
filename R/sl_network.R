#' Intervisibility network among sites
#'
#' Checks the sightline between every ordered pair of sites and returns the
#' resulting directed intervisibility network, both as an \code{igraph} graph
#' and as \code{sf} lines.
#'
#' @details
#' \strong{Direction matters}: site A seeing site B does not imply B seeing A
#' when observer and target heights differ (for instance a 1.6 m observer and
#' a 5 m tower). The network is therefore directed; reciprocal edges are
#' flagged as \code{mutual}.\cr
#'
#' \strong{Movement and visibility}: if \code{sites} is a
#' \code{movecost_network} result, its nodes are used as sites and its cost
#' matrix is attached to the edges. A cost matrix can also be passed through
#' \code{cost}. The function then compares the movement cost between pairs of
#' sites that see each other with that of pairs that do not, and assesses the
#' difference by a permutation test that shuffles site labels (as in a Mantel
#' test). This respects the dependence among pairs that share a site, which
#' an ordinary two-sample test would ignore.
#'
#' @param surface a \code{sightlines_surface}.
#' @param sites site locations (formats as in \code{\link{sl_viewshed}}), or a
#'   \code{movecost_network} result.
#' @param obs_h,tgt_h observer and target heights (default: surface
#'   defaults); vectors with one value per site are allowed (heights of
#'   viewers and of seen features, for instance a tower).
#' @param max_dist maximum sightline length; longer pairs are not connected.
#' @param cost optional square matrix of movement costs between sites (rows:
#'   from, columns: to); taken from \code{sites} if it is a movecost network.
#' @param nperm number of permutations for the cost comparison (default 999).
#'
#' @return An object of class \code{sightlines_network}: a list with
#'   \itemize{
#'     \item \code{graph}: directed \code{igraph} graph of visible sightlines;
#'     \item \code{matrix}: logical visibility matrix (rows see columns);
#'     \item \code{edges}: \code{sf} lines for all ordered pairs, with
#'       \code{from}, \code{to}, \code{distance}, \code{visible},
#'       \code{mutual}, \code{angle}, \code{offset} and (if available)
#'       \code{cost};
#'     \item \code{sites}: \code{sf} points with \code{sees} (out-degree),
#'       \code{seen_by} (in-degree) and \code{mutual} counts;
#'     \item \code{cost_test}: the movement cost comparison (if a cost matrix
#'       is available);
#'     \item \code{params}, \code{surface}.
#'   }
#'
#' @examples
#' surf <- sl_surface(sl_volc())
#' set.seed(4)
#' sites <- sl_points_in(surf, n = 8)
#' net <- sl_network(surf, sites)
#' net
#' plot(net)
#' igraph::degree(net$graph, mode = "in")
#' @export
sl_network <- function(surface, sites, obs_h = NULL, tgt_h = NULL,
                       max_dist = NULL, cost = NULL, nperm = 999) {
  .check_surface(surface)
  if (inherits(sites, "movecost_network") && is.null(cost)) cost <- sites$cost.matrix
  obs_h <- .par(obs_h, surface, "obs_h")
  tgt_h <- .par(tgt_h, surface, "tgt_h")
  max_dist <- .par(max_dist, surface, "max_dist")
  pts <- .as_points(sites, surface, "sites")
  n <- length(pts$x)
  if (n < 2) stop("At least two sites are needed.", call. = FALSE)
  obs_h <- rep_len(obs_h, n); tgt_h <- rep_len(tgt_h, n)

  pr <- expand.grid(to = seq_len(n), from = seq_len(n))[, c("from", "to")]
  pr <- pr[pr$from != pr$to, ]
  los <- .run_los(surface, pts$x[pr$from], pts$y[pr$from], pts$x[pr$to],
                  pts$y[pr$to], obs_h[pr$from], tgt_h[pr$to])
  pr$distance <- los$distance
  pr$visible <- los$visible == 1 & los$distance <= max_dist
  pr$visible[is.na(pr$visible)] <- FALSE
  pr$angle <- los$angle
  pr$offset <- los$offset
  m <- matrix(FALSE, n, n)
  m[cbind(pr$from, pr$to)] <- pr$visible
  pr$mutual <- pr$visible & m[cbind(pr$to, pr$from)]

  cost_test <- NULL
  if (!is.null(cost)) {
    cost <- as.matrix(cost)
    if (!all(dim(cost) == c(n, n))) {
      stop("'cost' must be a ", n, " x ", n, " matrix.", call. = FALSE)
    }
    storage.mode(cost) <- "numeric"
    pr$cost <- cost[cbind(pr$from, pr$to)]
    cost_test <- .cost_perm(m, cost, nperm)
  }

  geoms <- lapply(seq_len(nrow(pr)), function(i) {
    sf::st_linestring(rbind(c(pts$x[pr$from[i]], pts$y[pr$from[i]]),
                            c(pts$x[pr$to[i]], pts$y[pr$to[i]])))
  })
  edges <- sf::st_sf(pr, geometry = sf::st_sfc(geoms, crs = sf::st_crs(surface$geom$crs)))
  rownames(edges) <- NULL

  vis_e <- pr[pr$visible, c("from", "to", "distance", "mutual")]
  gr <- igraph::graph_from_data_frame(vis_e, directed = TRUE,
                                      vertices = data.frame(name = seq_len(n)))
  s <- pts$sf
  s$sees <- rowSums(m)
  s$seen_by <- colSums(m)
  s$mutual <- rowSums(m & t(m))

  out <- list(graph = gr, matrix = m, edges = edges, sites = s,
              cost_test = cost_test,
              params = list(obs_h = obs_h, tgt_h = tgt_h, max_dist = max_dist),
              surface = surface)
  class(out) <- "sightlines_network"
  out
}

# Permutation comparison of movement cost between intervisible and other pairs
.cost_perm <- function(m, cost, nperm) {
  n <- nrow(m)
  off <- row(m) != col(m)
  stat <- function(cm) {
    v <- m[off]; cc <- cm[off]
    ok <- is.finite(cc)
    if (!any(v & ok) || !any(!v & ok)) return(NA_real_)
    mean(cc[v & ok]) - mean(cc[!v & ok])
  }
  obs <- stat(cost)
  if (is.na(obs)) {
    return(list(statistic = NA_real_, p.value = NA_real_,
                note = "All pairs are visible, or none is: no comparison possible."))
  }
  null <- vapply(seq_len(nperm), function(i) {
    p <- sample.int(n)
    stat(cost[p, p])
  }, numeric(1))
  null <- null[!is.na(null)]
  p_less <- (1 + sum(null <= obs)) / (length(null) + 1)
  p_greater <- (1 + sum(null >= obs)) / (length(null) + 1)
  list(mean_cost_visible = mean(cost[off][m[off]], na.rm = TRUE),
       mean_cost_hidden = mean(cost[off][!m[off]], na.rm = TRUE),
       statistic = obs, null = null,
       p.value = min(1, 2 * min(p_less, p_greater)),
       p.less = p_less, nperm = length(null))
}

#' @export
print.sightlines_network <- function(x, ...) {
  n <- nrow(x$sites)
  nv <- sum(x$matrix)
  cat("sightlines intervisibility network:", n, "sites\n")
  cat("  visible sightlines :", nv, "of", n * (n - 1), "ordered pairs (",
      .fmt(100 * nv / (n * (n - 1))), "% )\n")
  cat("  mutual pairs       :", sum(x$matrix & t(x$matrix)) / 2, "\n")
  if (!is.null(x$cost_test) && !is.na(x$cost_test$statistic)) {
    ct <- x$cost_test
    cat("  movement cost      : intervisible pairs", .fmt(ct$mean_cost_visible),
        "vs others", .fmt(ct$mean_cost_hidden), "\n")
    cat("  permutation test   : p =", format.pval(ct$p.value, digits = 3),
        "(two-sided;", ct$nperm, "permutations)\n")
  }
  invisible(x)
}
