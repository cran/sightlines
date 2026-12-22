// sightlines: line-of-sight engines on a regular elevation grid.
//
// Conventions
//   * The elevation grid is passed as a numeric vector in terra's cell order
//     (row-major, first row at the top), together with its geometry.
//   * Missing elevations (NA/NaN) never obstruct a line of sight and are never
//     evaluated as targets (their outputs stay NA).
//   * The terrain is treated as one continuous surface: bilinear
//     interpolation between cell centres gives the ground elevation of
//     observers and targets at their exact coordinates, and of the terrain
//     sampled along the sightline. (At a cell centre this equals the cell
//     value.) The containing cell must hold data.
//   * Earth curvature and atmospheric refraction lower distant terrain by
//     (1 - k) * d^2 / (2 * R), with k the refraction coefficient.
//
// Two engines are provided:
//   "r3": exact sightline from the observer to every target cell centre;
//   "r2": rays cast to the perimeter of the analysis window, every crossed
//         cell being evaluated from the ray passing closest to its centre
//         (Franklin and Ray 1994). Much faster, slightly approximate.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>

using namespace Rcpp;

namespace {

const double NEG_INF = -std::numeric_limits<double>::infinity();
const double PI = 3.14159265358979323846;
const double RAD2DEG = 180.0 / PI;

// --------------------------------------------------------------------------
// Grid geometry and elevation access
// --------------------------------------------------------------------------
struct Grid {
  const double* z;
  int nr, nc;
  double xmin, ymax, xres, yres;
  double curv;   // (1 - k) / (2 R), or 0 when curvature is ignored
  double step;   // sampling interval along sightlines (map units)
  double half;   // half the smaller cell side: target-cell exclusion zone

  inline bool ok(double v) const { return !std::isnan(v); }
  inline double cell(int r, int c) const { return z[(size_t)r * nc + c]; }
  inline double cx(int c) const { return xmin + (c + 0.5) * xres; }
  inline double cy(int r) const { return ymax - (r + 0.5) * yres; }
  inline int col_of(double x) const { return (int)std::floor((x - xmin) / xres); }
  inline int row_of(double y) const { return (int)std::floor((ymax - y) / yres); }
  inline bool inside(int r, int c) const { return r >= 0 && r < nr && c >= 0 && c < nc; }
  // cell of a point, counting the right and bottom DTM edges as inside
  inline int pcol(double x) const { int c = col_of(x); return (c == nc && x <= xmin + nc * xres + 1e-9) ? nc - 1 : c; }
  inline int prow(double y) const { int r = row_of(y); return (r == nr && y >= ymax - nr * yres - 1e-9) ? nr - 1 : r; }
  // ground elevation at a point (bilinear; the cell value if interpolation fails)
  inline double ground(double x, double y, double cellv) const {
    double v = interp(x, y);
    return ok(v) ? v : cellv;
  }
  inline double drop(double d) const { return curv * d * d; }

  // Bilinear interpolation between cell centres; missing neighbours are
  // dropped and the remaining weights renormalised.
  double interp(double x, double y) const {
    double u = (x - xmin) / xres - 0.5;
    double v = (ymax - y) / yres - 0.5;
    if (u < 0) u = 0;
    if (v < 0) v = 0;
    if (u > nc - 1) u = nc - 1;
    if (v > nr - 1) v = nr - 1;
    int c0 = (int)std::floor(u), r0 = (int)std::floor(v);
    int c1 = std::min(c0 + 1, nc - 1), r1 = std::min(r0 + 1, nr - 1);
    double fu = u - c0, fv = v - r0;
    double w[4] = {(1 - fu) * (1 - fv), fu * (1 - fv), (1 - fu) * fv, fu * fv};
    double zz[4] = {cell(r0, c0), cell(r0, c1), cell(r1, c0), cell(r1, c1)};
    double s = 0, ws = 0;
    for (int i = 0; i < 4; ++i) {
      if (ok(zz[i]) && w[i] > 0) { s += w[i] * zz[i]; ws += w[i]; }
    }
    if (ws <= 0) {
      // the point coincides with a centre whose weight is 1 but missing,
      // or all neighbours are missing
      return std::numeric_limits<double>::quiet_NaN();
    }
    return s / ws;
  }

  // Maximum vertical gradient of the terrain between observer (eye level
  // `eye`) and a target at distance d along (dx, dy)/d. Terrain within half a
  // cell of the target is excluded so that a target cannot hide itself.
  double horizon(double ox, double oy, double eye, double tx, double ty) const {
    double dx = tx - ox, dy = ty - oy;
    double d = std::sqrt(dx * dx + dy * dy);
    double maxg = NEG_INF;
    double tmax = d - half;
    for (double t = step; t < tmax; t += step) {
      double f = t / d;
      double zs = interp(ox + dx * f, oy + dy * f);
      if (!ok(zs)) continue;
      double g = (zs - drop(t) - eye) / t;
      if (g > maxg) maxg = g;
    }
    return maxg;
  }
};

Grid make_grid(const NumericVector& z, int nr, int nc, double xmin, double ymax,
               double xres, double yres, double refraction, bool curvature,
               double step_frac) {
  Grid g;
  g.z = z.begin();
  g.nr = nr; g.nc = nc;
  g.xmin = xmin; g.ymax = ymax; g.xres = xres; g.yres = yres;
  const double R = 6371008.8;   // mean Earth radius (m)
  g.curv = curvature ? (1.0 - refraction) / (2.0 * R) : 0.0;
  double m = std::min(xres, yres);
  g.step = step_frac * m;
  g.half = 0.5 * m;
  return g;
}

// Result of one target evaluation
struct Target {
  double vis, angle, offset;
};

inline Target evaluate(double gt, double maxg, double d) {
  Target t;
  if (maxg == NEG_INF) {
    // no intervening terrain: visible, horizon undefined
    t.vis = 1.0; t.angle = NA_REAL; t.offset = 0.0;
    return t;
  }
  t.vis = (gt >= maxg) ? 1.0 : 0.0;
  t.angle = (std::atan(gt) - std::atan(maxg)) * RAD2DEG;
  t.offset = (gt >= maxg) ? 0.0 : (maxg - gt) * d;
  return t;
}

// Analysis window (cell index bounds) for an observer and a maximum distance
struct Window { int r0, r1, c0, c1; };

Window make_window(const Grid& g, double ox, double oy, double md) {
  Window w;
  double diag = std::sqrt(std::pow(g.nc * g.xres, 2) + std::pow(g.nr * g.yres, 2));
  if (!std::isfinite(md) || md > diag) { w.r0 = 0; w.r1 = g.nr - 1; w.c0 = 0; w.c1 = g.nc - 1; return w; }
  w.c0 = std::max(0, g.col_of(ox - md));
  w.c1 = std::min(g.nc - 1, g.col_of(ox + md));
  w.r0 = std::max(0, g.row_of(oy + md));
  w.r1 = std::min(g.nr - 1, g.row_of(oy - md));
  return w;
}

// --------------------------------------------------------------------------
// Single-observer viewshed. Buffers must have length nr * nc; they are only
// written within the analysis window (callers initialise them with NA).
// --------------------------------------------------------------------------
bool viewshed_one(const Grid& g, double ox, double oy, double obs_h, double tgt_h,
                  double md, int algo, double* vis, double* ang, double* off,
                  double* dist) {
  int orow = g.prow(oy), ocol = g.pcol(ox);
  if (!g.inside(orow, ocol)) return false;
  double oc = g.cell(orow, ocol);
  if (!g.ok(oc)) return false;
  double eye = g.ground(ox, oy, oc) + obs_h;
  Window w = make_window(g, ox, oy, md);

  if (algo == 1) {
    // ---------------- R3: exact sightline to every cell centre -----------
    for (int r = w.r0; r <= w.r1; ++r) {
      double y = g.cy(r);
      for (int c = w.c0; c <= w.c1; ++c) {
        size_t k = (size_t)r * g.nc + c;
        double zt = g.cell(r, c);
        if (!g.ok(zt)) continue;
        double x = g.cx(c);
        double d = std::sqrt((x - ox) * (x - ox) + (y - oy) * (y - oy));
        if (d > md) continue;
        if (dist) dist[k] = d;
        if (r == orow && c == ocol) {
          vis[k] = 1.0; if (ang) ang[k] = NA_REAL; if (off) off[k] = 0.0;
          continue;
        }
        double gt = (zt - g.drop(d) + tgt_h - eye) / d;
        double maxg = g.horizon(ox, oy, eye, x, y);
        Target t = evaluate(gt, maxg, d);
        vis[k] = t.vis;
        if (ang) ang[k] = t.angle;
        if (off) off[k] = t.offset;
      }
    }
    return true;
  }

  // ------------------- R2: rays to the window perimeter --------------------
  int wr = w.r1 - w.r0 + 1, wc = w.c1 - w.c0 + 1;
  std::vector<double> best((size_t)wr * wc, std::numeric_limits<double>::infinity());
  // perimeter cells of the window
  std::vector<std::pair<int, int> > perim;
  for (int c = w.c0; c <= w.c1; ++c) { perim.push_back(std::make_pair(w.r0, c)); if (w.r1 != w.r0) perim.push_back(std::make_pair(w.r1, c)); }
  for (int r = w.r0 + 1; r < w.r1; ++r) { perim.push_back(std::make_pair(r, w.c0)); if (w.c1 != w.c0) perim.push_back(std::make_pair(r, w.c1)); }

  for (size_t p = 0; p < perim.size(); ++p) {
    double px = g.cx(perim[p].second), py = g.cy(perim[p].first);
    double dx = px - ox, dy = py - oy;
    double L = std::sqrt(dx * dx + dy * dy);
    if (L <= 0) continue;
    double ux = dx / L, uy = dy / L;
    double Lmax = std::min(L, md);
    double maxg = NEG_INF, maxg_before = NEG_INF;
    int cur_r = orow, cur_c = ocol;
    for (double t = g.step; t <= Lmax + 1e-9; t += g.step) {
      double sx = ox + ux * t, sy = oy + uy * t;
      int r = g.row_of(sy), c = g.col_of(sx);
      if (r < w.r0 || r > w.r1 || c < w.c0 || c > w.c1) break;
      if (r != cur_r || c != cur_c) { maxg_before = maxg; cur_r = r; cur_c = c; }
      if (!(r == orow && c == ocol)) {
        double zt = g.cell(r, c);
        if (g.ok(zt)) {
          double x = g.cx(c), y = g.cy(r);
          double d = std::sqrt((x - ox) * (x - ox) + (y - oy) * (y - oy));
          if (d <= md) {
            double pd = std::fabs(ux * (y - oy) - uy * (x - ox));
            size_t bi = (size_t)(r - w.r0) * wc + (c - w.c0);
            if (pd < best[bi]) {
              best[bi] = pd;
              size_t k = (size_t)r * g.nc + c;
              double gt = (zt - g.drop(d) + tgt_h - eye) / d;
              Target tt = evaluate(gt, maxg_before, d);
              vis[k] = tt.vis;
              if (ang) ang[k] = tt.angle;
              if (off) off[k] = tt.offset;
              if (dist) dist[k] = d;
            }
          }
        }
      }
      double zs = g.interp(sx, sy);
      if (g.ok(zs)) {
        double gs = (zs - g.drop(t) - eye) / t;
        if (gs > maxg) maxg = gs;
      }
    }
  }
  // observer cell, and any cell missed by the rays (evaluated exactly)
  for (int r = w.r0; r <= w.r1; ++r) {
    for (int c = w.c0; c <= w.c1; ++c) {
      size_t k = (size_t)r * g.nc + c;
      double zt = g.cell(r, c);
      if (!g.ok(zt)) continue;
      double x = g.cx(c), y = g.cy(r);
      double d = std::sqrt((x - ox) * (x - ox) + (y - oy) * (y - oy));
      if (d > md) continue;
      if (r == orow && c == ocol) {
        vis[k] = 1.0; if (ang) ang[k] = NA_REAL; if (off) off[k] = 0.0;
        if (dist) dist[k] = d;
        continue;
      }
      if (std::isinf(best[(size_t)(r - w.r0) * wc + (c - w.c0)])) {
        double gt = (zt - g.drop(d) + tgt_h - eye) / d;
        Target tt = evaluate(gt, g.horizon(ox, oy, eye, x, y), d);
        vis[k] = tt.vis;
        if (ang) ang[k] = tt.angle;
        if (off) off[k] = tt.offset;
        if (dist) dist[k] = d;
      }
    }
  }
  return true;
}

// Distance-decay weight ("clarity"). All forms share two parameters: full
// clarity up to a (b1), and clarity 0.5 at a + b (b1 + b2).
//   3 Fisher (1994): 1 / (1 + ((d - a) / b)^2) beyond a
//   1 linear:        1 - 0.5 (d - a) / b beyond a (0 from a + 2b)
//   2 exponential:   2^(-(d - a) / b) beyond a
//   4 Ogburn (2006): 1 / (1 + 2 ((d - a) / b)^2) beyond a (clarity 1/3 at a + b)
inline double decay_w(double d, int type, double a, double b, double md) {
  (void)md;
  if (type == 0 || d <= a) return 1.0;
  double u = (d - a) / b;
  switch (type) {
  case 1: return std::max(0.0, 1.0 - 0.5 * u);
  case 2: return std::pow(2.0, -u);
  case 3: return 1.0 / (1.0 + u * u);
  case 4: return 1.0 / (1.0 + 2.0 * u * u);
  default: return 1.0;
  }
}

} // namespace

// ==========================================================================
// Exported functions
// ==========================================================================

// Single observer: binary, angle, offset and distance layers.
// [[Rcpp::export(name = ".sl_viewshed_cpp")]]
List sl_viewshed_cpp(NumericVector z, int nr, int nc, double xmin, double ymax,
                     double xres, double yres, double ox, double oy,
                     double obs_h, double tgt_h, double max_dist,
                     double refraction, bool curvature, int algo,
                     double step_frac) {
  Grid g = make_grid(z, nr, nc, xmin, ymax, xres, yres, refraction, curvature, step_frac);
  size_t n = (size_t)nr * nc;
  NumericVector vis(n, NA_REAL), ang(n, NA_REAL), off(n, NA_REAL), dist(n, NA_REAL);
  bool okk = viewshed_one(g, ox, oy, obs_h, tgt_h, max_dist, algo,
                          vis.begin(), ang.begin(), off.begin(), dist.begin());
  return List::create(_["visible"] = vis, _["angle"] = ang, _["offset"] = off,
                      _["distance"] = dist, _["ok"] = okk);
}

// Several observers: count of observers that see each cell, and the sum and
// maximum of the distance-decay weights (clarity) of the observers that see
// it. Cells not evaluated by any observer are NA.
// [[Rcpp::export(name = ".sl_cumulative_cpp")]]
List sl_cumulative_cpp(NumericVector z, int nr, int nc, double xmin, double ymax,
                       double xres, double yres, NumericVector ox, NumericVector oy,
                       NumericVector obs_h, double tgt_h, double max_dist,
                       double refraction, bool curvature, int algo, double step_frac,
                       int decay, double da, double db) {
  Grid g = make_grid(z, nr, nc, xmin, ymax, xres, yres, refraction, curvature, step_frac);
  size_t n = (size_t)nr * nc;
  NumericVector cnt(n, NA_REAL), wsum(n, NA_REAL), wmax(n, NA_REAL);
  std::vector<double> vis(n), dist(n);
  LogicalVector okv(ox.size());
  for (R_xlen_t i = 0; i < ox.size(); ++i) {
    if (i % 4 == 0) Rcpp::checkUserInterrupt();
    std::fill(vis.begin(), vis.end(), NA_REAL);
    std::fill(dist.begin(), dist.end(), NA_REAL);
    bool okk = viewshed_one(g, ox[i], oy[i], obs_h[i], tgt_h, max_dist, algo,
                            vis.data(), nullptr, nullptr, dist.data());
    okv[i] = okk;
    if (!okk) continue;
    for (size_t k = 0; k < n; ++k) {
      if (std::isnan(vis[k])) continue;
      if (std::isnan(cnt[k])) { cnt[k] = 0.0; wsum[k] = 0.0; wmax[k] = 0.0; }
      if (vis[k] > 0) {
        double w = decay_w(dist[k], decay, da, db, max_dist);
        cnt[k] += 1.0;
        wsum[k] += w;
        if (w > wmax[k]) wmax[k] = w;
      }
    }
  }
  return List::create(_["count"] = cnt, _["weighted"] = wsum, _["wmax"] = wmax,
                      _["ok"] = okv);
}

// Point-to-point sightlines for pairs (ox[i], oy[i]) -> (tx[i], ty[i]).
// [[Rcpp::export(name = ".sl_los_cpp")]]
List sl_los_cpp(NumericVector z, int nr, int nc, double xmin, double ymax,
                double xres, double yres, NumericVector ox, NumericVector oy,
                NumericVector tx, NumericVector ty, NumericVector obs_h,
                NumericVector tgt_h, double refraction, bool curvature,
                double step_frac) {
  Grid g = make_grid(z, nr, nc, xmin, ymax, xres, yres, refraction, curvature, step_frac);
  R_xlen_t m = ox.size();
  NumericVector vis(m, NA_REAL), ang(m, NA_REAL), off(m, NA_REAL), dist(m, NA_REAL);
  for (R_xlen_t i = 0; i < m; ++i) {
    int orr = g.prow(oy[i]), occ = g.pcol(ox[i]);
    int trr = g.prow(ty[i]), tcc = g.pcol(tx[i]);
    if (!g.inside(orr, occ) || !g.inside(trr, tcc)) continue;
    double oc = g.cell(orr, occ), tc = g.cell(trr, tcc);
    if (!g.ok(oc) || !g.ok(tc)) continue;
    double oz = g.ground(ox[i], oy[i], oc), tz = g.ground(tx[i], ty[i], tc);
    double d = std::sqrt((tx[i] - ox[i]) * (tx[i] - ox[i]) + (ty[i] - oy[i]) * (ty[i] - oy[i]));
    dist[i] = d;
    if (d <= 0) { vis[i] = 1; off[i] = 0; continue; }
    double eye = oz + obs_h[i];
    double gt = (tz - g.drop(d) + tgt_h[i] - eye) / d;
    Target t = evaluate(gt, g.horizon(ox[i], oy[i], eye, tx[i], ty[i]), d);
    vis[i] = t.vis; ang[i] = t.angle; off[i] = t.offset;
  }
  return List::create(_["visible"] = vis, _["angle"] = ang, _["offset"] = off,
                      _["distance"] = dist);
}

// Separable moving-average filter (radius in cells), ignoring missing cells.
// Used to give simulated DEM error a spatial correlation structure.
// [[Rcpp::export(name = ".sl_box_blur_cpp")]]
NumericVector sl_box_blur_cpp(NumericVector x, int nr, int nc, int radius) {
  size_t n = (size_t)nr * nc;
  NumericVector tmp(n, NA_REAL), out(n, NA_REAL);
  // horizontal pass
  for (int r = 0; r < nr; ++r) {
    for (int c = 0; c < nc; ++c) {
      double s = 0; int k = 0;
      for (int j = std::max(0, c - radius); j <= std::min(nc - 1, c + radius); ++j) {
        double v = x[(size_t)r * nc + j];
        if (!std::isnan(v)) { s += v; ++k; }
      }
      if (k > 0) tmp[(size_t)r * nc + c] = s / k;
    }
  }
  // vertical pass
  for (int c = 0; c < nc; ++c) {
    for (int r = 0; r < nr; ++r) {
      double s = 0; int k = 0;
      for (int i = std::max(0, r - radius); i <= std::min(nr - 1, r + radius); ++i) {
        double v = tmp[(size_t)i * nc + c];
        if (!std::isnan(v)) { s += v; ++k; }
      }
      if (k > 0 && !std::isnan(x[(size_t)r * nc + c])) out[(size_t)r * nc + c] = s / k;
    }
  }
  return out;
}

// Bilinear elevation at arbitrary points, exactly as used along sightlines
// (missing neighbours dropped and weights renormalised). Used by sl_profile().
// [[Rcpp::export(name = ".sl_interp_cpp")]]
NumericVector sl_interp_cpp(NumericVector z, int nr, int nc, double xmin, double ymax,
                            double xres, double yres, NumericVector x, NumericVector y) {
  Grid g = make_grid(z, nr, nc, xmin, ymax, xres, yres, 0.0, false, 0.5);
  R_xlen_t n = x.size();
  NumericVector out(n, NA_REAL);
  for (R_xlen_t i = 0; i < n; ++i) out[i] = g.interp(x[i], y[i]);
  return out;
}
