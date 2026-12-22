# sightlines

**Visibility analysis on terrain rasters in R.**

sightlines computes viewsheds from Digital Terrain Models with a native C++
line-of-sight engine, and provides the visibility analyses used in landscape
archaeology and landscape studies that are not otherwise available in R. It
works seamlessly with the
[movecost](https://CRAN.R-project.org/package=movecost) package (version 3.0
or later): least-cost paths, networks and walking catchments can be passed
directly to its functions.

## What it does

| Question | Function |
|---|---|
| Is this target visible from this observer, and why? | `sl_profile()` |
| What can be seen from here, and how clearly? | `sl_viewshed()` (binary, angle relative to the horizon, offset needed to be visible) |
| Which places are seen from many observers? | `sl_cumulative()` (Wheatley 1995) |
| Are these places more visible than chance would predict? | `sl_test()` (Monte Carlo test) |
| How clearly is each place seen, given distance? | `sl_fuzzy()` (Fisher 1994; target size-sensitive rule of Ogburn 2006) |
| How robust is a viewshed to DTM error? | `sl_probable()` (Fisher 1992) |
| What does a traveller see, and where is the traveller seen from? | `sl_path()` |
| Which sites can see one another? | `sl_network()` (directed, igraph) |
| Observer or random locations inside an area | `sl_points_in()` |

Every analysis starts from a visibility surface built once with
`sl_surface()`, which stores the terrain and the default settings (observer
and target heights, maximum distance, Earth curvature and refraction, engine:
exact `"r3"`, fast `"r2"`, or `"terra"` as a cross-check). Results are plotted
with `plot()` (ggplot2, on a slopeshade base map), exported to GIS formats with
`sl_export()`, and saved with `sl_save()`.

Inputs can be given in all common formats: any raster file for the DTM, and
vector files (Shapefile, GeoPackage, GeoJSON, KML, GPX, ...), CSV files of
coordinates, or `sf`, `terra`, `sp` and `raster` objects for locations, routes
and areas, reprojected automatically (see `?sightlines-inputs`).

## Installation

From CRAN:

```r
install.packages("sightlines")
```

To install from a source tarball instead, a C++ compiler is needed (on macOS,
the Xcode command line tools):

```r
install.packages("sightlines_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Quick start

```r
library(sightlines)

# compute once: Malta DTM (40 m), 5 km maximum distance
surf <- sl_surface(sl_malta_dtm(), max_dist = 5000, algorithm = "r2")

# analyse many times
locs <- sl_springs()                       # 49 sample locations
cv   <- sl_cumulative(surf, locs)          # cumulative viewshed
plot(cv)
sl_test(cv, nsim = 999)                    # are they more intervisible than chance?

net <- sl_network(surf, locs, tgt_h = 1.6) # who sees whom
plot(net)

# fuzzy viewshed of a 3 m wide monument (Ogburn 2006) from the highest point
dtm <- sl_dtm(surf)
top <- terra::xyFromCell(dtm, which.max(terra::values(dtm)))
plot(sl_fuzzy(surf, top, size = 3, max_dist = 20000))
```

See `vignette("sightlines")` for a guided tour explaining the rationale,
mechanics and pitfalls of each analysis, and the modelling choices and
departures from the published methods.

## Author

Gianmarco Alberti, Department of Criminology, Faculty for Social Wellbeing,
University of Malta.
