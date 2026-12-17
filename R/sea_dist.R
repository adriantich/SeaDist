#' Pairwise marine distances between points avoiding land
#'
#' Computes the distance (in km) between every pair of points in `df`,
#' travelling only through the sea. If the straight line between two points
#' does not cross land, the Euclidean distance in the projected CRS is
#' returned. Otherwise, the distance is the length of the least-cost path over
#' a raster where land cells are barriers (8-direction movement, computed with
#' \pkg{gdistance}).
#'
#' Land polygons are taken from Natural Earth (medium scale, via
#' \pkg{rnaturalearth}) and clipped to the bounding box of the points expanded
#' by 0.1 degrees on each side.
#'
#' Points that fall on land (or on a land raster cell) are snapped to the
#' nearest sea cell(s). If several sea cells are equally close, the least-cost
#' distance is averaged over all of them. A warning lists the codes of the
#' points that fall on land.
#'
#' @param df A data frame with one row per point.
#' @param code_names Name of the column in `df` with the point identifiers.
#' @param Lat_col Name of the column in `df` with latitudes.
#' @param Long_col Name of the column in `df` with longitudes.
#' @param raster_res Resolution of the cost raster, in units of `crs_proj`
#'   (metres for UTM). Smaller values give more precise paths near the coast
#'   but are slower.
#' @param input_crs CRS of the input coordinates (anything accepted by
#'   [sf::st_crs()]). Default `4326` (WGS84 longitude/latitude).
#' @param crs_proj Projected CRS used for the distance calculations. Default
#'   `32630` (UTM zone 30N); choose a projection suited to your study area.
#' @param bidirectional_mean Logical. If `FALSE` (default) only the pairs
#'   `i <= j` (upper triangle plus diagonal) are computed. If `TRUE`, all
#'   ordered pairs are computed, so both `i -> j` and `j -> i` appear.
#' @param ... Currently unused.
#'
#' @return A data frame in long format with columns:
#'   \describe{
#'     \item{from}{Factor, code of the origin point.}
#'     \item{to}{Factor, code of the destination point.}
#'     \item{dist_km}{Numeric, marine distance in kilometres (`NA` if a point
#'       could not be snapped to the sea).}
#'   }
#'
#' @examples
#' \donttest{
#' pts <- data.frame(
#'   code = c("Barcelona", "Mallorca", "Ibiza", "Menorca"),
#'   Lat  = c(41.30, 39.45, 38.85, 39.85),
#'   Long = c(2.25, 2.55, 1.55, 4.35)
#' )
#' d <- sea_dist(pts, raster_res = 5000, crs_proj = 32631)
#' d
#'
#' # Tile plot of the distances
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggplot2::ggplot(d, ggplot2::aes(x = from, y = to, fill = dist_km)) +
#'     ggplot2::geom_tile() +
#'     ggplot2::scale_fill_viridis_c(option = "plasma", na.value = "grey50") +
#'     ggplot2::theme_minimal() +
#'     ggplot2::labs(x = "From", y = "To", fill = "Distance (km)")
#' }
#' }
#'
#' @export
sea_dist <- function(
  df,
  code_names = "code",
  Lat_col = "Lat",
  Long_col = "Long",
  raster_res = 5000,
  input_crs = 4326,
  crs_proj = 32630,
  bidirectional_mean = FALSE,
  ...) {

  if (!all(c(code_names, Lat_col, Long_col) %in% colnames(df))) {
    stop("One or more required columns are missing in the data frame")
  }
  df <- as.data.frame(df)[, c(code_names, Lat_col, Long_col)]

  ##############################################################################
  # Define the land polygons for the region

  # limits: xmin, xmax, ymin, ymax
  lims <- c(min(df[[Long_col]]) - 0.1, max(df[[Long_col]]) + 0.1,
            min(df[[Lat_col]]) - 0.1, max(df[[Lat_col]]) + 0.1)

  # Build bbox polygon in input_crs
  bbox_sfc <- sf::st_as_sfc(
    sf::st_bbox(
      c(xmin = lims[1], xmax = lims[2], ymin = lims[3], ymax = lims[4]),
      crs = sf::st_crs(input_crs)
    )
  )

  # Country polygons as sf
  world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")

  # Keep only countries that intersect bbox, clipped to bbox
  sel <- sf::st_intersection(sf::st_make_valid(world), bbox_sfc)
  land_union <- sf::st_union(sel)

  # Project for metric calculations
  land_p <- sf::st_transform(land_union, crs_proj)
  ext_p  <- sf::st_transform(bbox_sfc, crs_proj)

  r <- raster::raster(
    ext = raster::extent(sf::as_Spatial(ext_p)),
    crs = sf::st_crs(land_p)$wkt,
    resolution = raster_res
  )
  raster::values(r) <- 1

  # Burn land as NA (barrier)
  land_sp <- sf::as_Spatial(land_p)
  r_land <- raster::rasterize(land_sp, r, field = 1, background = NA)
  cost_vals <- raster::getValues(r)
  cost_vals[!is.na(raster::getValues(r_land))] <- NA
  r_cost <- r
  raster::values(r_cost) <- cost_vals

  # 8 directions allows diagonal movement
  tr <- gdistance::transition(r_cost,
                              transitionFunction = function(x) 1 / mean(x),
                              directions = 8)
  tr <- gdistance::geoCorrection(tr, type = "c", multpl = FALSE)

  points_df <- sf::st_transform(
    sf::st_as_sf(df, coords = c(Long_col, Lat_col), crs = input_crs),
    crs_proj
  )

  # Check that points are in the sea
  on_land <- as.vector(sf::st_intersects(points_df, land_p, sparse = FALSE))
  if (any(on_land)) {
    warning(
      paste("Some points are on land.\n",
            "Correct the input data or change the resolution",
            "(current resolution [raster_res]: ", raster_res, " meters)\n",
            "Points have been moved to the nearest sea locations and mean distances are calculated.\n",
            "Codes changed: ", paste(df[[code_names]][which(on_land)], collapse = ", ")
      ))
  }

  # Move all points to water cells
  coords <- sf::st_coordinates(points_df)
  newpoints <- lapply(seq_len(nrow(coords)), function(i) {
    snap_to_water_cell(coords[i, 1:2], r_cost, cost_vals)
  })

  n <- nrow(points_df)
  dist_rows <- list()

  for (i in seq_len(n)) {
    k <- if (bidirectional_mean) 1 else i
    for (j in k:n) {
      if (i == j) {
        dist_km <- 0
      } else {
        seg_line <- sf::st_sfc(
          sf::st_linestring(rbind(coords[i, 1:2], coords[j, 1:2])),
          crs = crs_proj
        )
        if (sf::st_intersects(seg_line, land_p, sparse = FALSE)[1, 1]) {
          origin_cell <- newpoints[[i]]
          goal_cell   <- newpoints[[j]]

          if (any(is.na(origin_cell)) || any(is.na(goal_cell))) {
            dist_km <- NA_real_
          } else {
            xy_start <- raster::xyFromCell(r_cost, origin_cell)
            xy_end   <- raster::xyFromCell(r_cost, goal_cell)
            dist_list <- c()
            for (a in seq_len(nrow(xy_start))) {
              for (b in seq_len(nrow(xy_end))) {
                lcp <- gdistance::shortestPath(
                  tr,
                  origin = xy_start[a, , drop = FALSE],
                  goal = xy_end[b, , drop = FALSE],
                  output = "SpatialLines"
                )
                lcp_sf <- sf::st_as_sf(lcp)
                dist_list <- c(dist_list,
                               as.numeric(sf::st_length(sf::st_geometry(lcp_sf))) / 1000)
              }
            }
            dist_km <- mean(dist_list)
          }
        } else {
          # Straight line does not cross land
          dist_km <- as.numeric(sf::st_length(seg_line)) / 1000
        }
      }

      dist_rows[[length(dist_rows) + 1]] <- data.frame(
        from = df[[code_names]][i],
        to = df[[code_names]][j],
        dist_km = dist_km
      )
    }
  }

  dist_matrix <- do.call(rbind, dist_rows)
  dist_matrix$from <- factor(dist_matrix$from, levels = unique(dist_matrix$from))
  dist_matrix$to <- factor(dist_matrix$to, levels = unique(dist_matrix$to))

  dist_matrix
}

#' Snap a point to the nearest sea cell(s) of the cost raster
#'
#' @param xy Numeric vector of length 2 with projected coordinates.
#' @param r_cost Cost raster (land cells are `NA`).
#' @param cost_vals Values of `r_cost` (`raster::getValues(r_cost)`).
#' @param max_radius Maximum number of rings of neighbouring cells to search.
#'
#' @return Integer vector with the index(es) of the nearest sea cell(s), or
#'   `NA_integer_` if none is found.
#' @noRd
snap_to_water_cell <- function(xy, r_cost, cost_vals, max_radius = 200) {
  c0 <- raster::cellFromXY(r_cost, matrix(xy, ncol = 2))
  if (!is.na(c0) && !is.na(cost_vals[c0])) return(c0)

  for (rad in seq_len(max_radius)) {
    nb <- raster::adjacent(r_cost, cells = c0, directions = 8,
                           pairs = FALSE, include = FALSE)
    nb <- unique(nb)
    nb <- nb[!is.na(nb)]
    if (length(nb) == 0) break
    c1 <- nb
    nb <- nb[!is.na(cost_vals[nb])]
    if (length(nb) == 0) {
      c0 <- c1[!c1 %in% c0]
      next
    } else {
      return(nb)
    }
  }
  NA_integer_
}
