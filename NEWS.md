# sightlines 0.1.0

First release.

## Core

* `sl_surface()` builds a visibility surface once from a DTM (any raster file
  or object, or any movecost >= 3.0 result) and stores the default settings:
  observer and target heights, maximum distance, Earth curvature and
  refraction, and line-of-sight engine.
* Native C++ engines: exact `"r3"` and fast `"r2"` (Franklin and Ray 1994);
  `"terra"` (binary only) as an independent cross-check. The terrain is
  treated as a continuous (bilinearly interpolated) surface, for observers,
  targets and the terrain along sightlines alike.

## Analyses

* `sl_profile()`: terrain profile along one sightline, with the line of sight,
  the horizon ray and the offset.
* `sl_viewshed()`: viewsheds from one or more observers, with binary, angle
  (relative to the local horizon ray) and offset (height needed to be
  visible) outputs.
* `sl_cumulative()`: cumulative viewsheds (Wheatley 1995).
* `sl_test()`: Monte Carlo test of cumulative and fuzzy viewsheds, with
  self-visibility removed and user-defined backgrounds (raster masks,
  polygons, movecost cost boundaries).
* `sl_fuzzy()`: fuzzy viewsheds, with visual clarity decaying with distance
  (Fisher 1994), including Ogburn's (2006) target size-sensitive rule
  (`size`, `acuity`); exponential and linear decay forms for sensitivity
  analysis; several observers combined by fuzzy union (`"max"`) or summed
  clarity (`"sum"`).
* `sl_probable()`: probable viewsheds under DTM error (Fisher 1992, 1994),
  with optionally spatially correlated errors; the Moran's I of the simulated
  errors is reported.
* `sl_path()`: visibility from and of routes, including movecost least-cost
  paths, ranked paths and networks; the route map can show, for each stretch,
  how many locations see the walker (`plot(x, exposure = "count")`).
* `sl_network()`: directed intervisibility networks (igraph), with a
  permutation comparison of movement cost when a cost matrix (for instance
  from a movecost network) is available.
* `sl_points_in()`: observer or random locations within an area, including
  movecost accumulated cost surfaces with a cost limit.

## Input, output and visualisation

* Inputs in all common formats (`?sightlines-inputs`): raster files; vector
  files (Shapefile, GeoPackage, GeoJSON, KML, GPX, ...); CSV files of
  coordinates (x/y, easting/northing or lon/lat); `sf`, `terra`, `sp` and
  `raster` objects; automatic reprojection to the DTM's CRS.
* ggplot2 `plot()` methods for every result, on a slopeshade base map.
* `sl_export()` (GeoTIFF and GeoPackage), `sl_save()` and `sl_load()`.
* Sample data shared with movecost: `sl_malta_dtm()`, `sl_springs()`,
  `sl_volc()`.
* Vignette explaining the rationale, mechanics and pitfalls of each analysis,
  with a table of modelling choices and departures from the literature.
