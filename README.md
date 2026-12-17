# SeaDist

Pairwise marine distances between points, avoiding land.

`sea_dist()` returns the straight-line distance when two points can see each
other across open water. When land is in the way, it returns the least-cost
path over a raster in which land is a barrier. Points on land are moved to the
nearest sea cell.

## Installation

```r
# install.packages("remotes")
remotes::install_github("adriantich/SeaDist")
```

## Usage

```r
library(SeaDist)

pts <- data.frame(
  code = c("Barcelona", "Mallorca", "Ibiza", "Menorca"),
  Lat  = c(41.30, 39.45, 38.85, 39.85),
  Long = c(2.25, 2.55, 1.55, 4.35)
)

d <- sea_dist(pts, raster_res = 5000, crs_proj = 32631)
```

The result is a long data frame with columns `from`, `to` and `dist_km`.
See `?sea_dist` for all options.
