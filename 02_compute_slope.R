#===============================================================================
#' @title
#'   Line-based river metrics from a DEM (length, straight-line distance,
#'   sinuosity, and slope)
#' @author
#'   Juseth E. Chancay
#' @date
#'   2025-10-22
#' @description
#'   1. Read a DEM and a drainage network as vector lines.
#'   2. Harmonize coordinate reference systems (CRS) to the DEM.
#'   3. For each line feature, sample elevations along the line from the DEM
#'      and compute:
#'        - Maximum and minimum elevation along the line,
#'        - Curvilinear length (Lc),
#'        - Euclidean end-to-end distance (Lv),
#'        - Sinuosity index Is = Lc / Lv,
#'        - Segment slope = (z_max - z_min) / Lc.
#'   4. Aggregate results into an sf object and write them to a GPKG.
#' @dependencies
#'   1. R packages: sf, raster, sp
#===============================================================================

# Import libraries and packages
# install.packages("raster") #nolint
# install.packages("sf") #nolint
# install.packages("sp") #nolint
library(sf)
library(raster)
library(sp)


#' Compute longitudinal metrics for a single river line against a DEM
#'
#' @param comid Integer/character reach identifier for the line.
#' @param geom  Single geometry (sfg/sfc) representing the river line.
#' @param dem   RasterLayer DEM used to sample elevations along the line.
#' @param crs   CRS for the geometry (sf::st_crs object or proj4string/WKT).
#' @param uid   Unique string identifier to tag the output row.
#'
#' @return An sf row (single feature) with attributes:
#'   - uid: unique segment id (as provided),
#'   - comid: reach id (as provided),
#'   - elev_max, elev_min: max/min elevation sampled along the line,
#'   - lenght: curvilinear length in meters (NOTE: variable name intentionally
#'             spelled 'lenght' to match existing schema),
#'   - lv: straight-line distance between first and last vertex (meters),
#'   - sinuosity: Is = Lc / Lv,
#'   - slope: (elev_max - elev_min) / Lc (m/m),
#'   and geometry: original line geometry in the provided CRS.
line_stats <- function(comid, geom, dem, crs, uid) {
  # Ensure sfc geometry and attach CRS explicitly
  sfc_line <- sf::st_sfc(geom, crs = crs)

  # Retrieve coordinates of all vertices in the line
  coords <- sf::st_coordinates(sfc_line)

  # Guard clause: if the line has fewer than 2 vertices, return an empty metric
  # record with NA values and the input geometry.
  if (nrow(coords) < 2) {
    out <- data.frame(
      comid = comid,
      elev_max = NA_real_,
      elev_min = NA_real_,
      lenght   = 0,
      lv       = NA_real_,
      sinuosity = NA_real_,
      slope    = NA_real_,
      check.names = FALSE
    )
    return(sf::st_sf(out, geometry = sfc_line))
  }

  # First and last nodes to measure the straight-line (end-to-end) distance Lv
  p_ini <- sf::st_sfc(sf::st_point(coords[1, 1:2]), crs = crs)
  p_fin <- sf::st_sfc(sf::st_point(coords[nrow(coords), 1:2]), crs = crs)

  # Sample elevations along the polyline. The result is a vector of DEM values
  # corresponding to vertices/segments intersected by the line.
  z_line <- raster::extract(dem, as(sfc_line, "Spatial"))[[1]]
  if (is.null(z_line)) z_line <- NA_real_

  # Robust max/min with NA handling; coerce to NA if the result is not finite
  z_max <- suppressWarnings(max(z_line, na.rm = TRUE))
  z_min <- suppressWarnings(min(z_line, na.rm = TRUE))
  if (!is.finite(z_max)) z_max <- NA_real_
  if (!is.finite(z_min)) z_min <- NA_real_

  # Curvilinear length (Lc) and straight-line distance (Lv) in meters
  len_m <- as.numeric(sf::st_length(sfc_line))       # Lc
  lv_m  <- as.numeric(sf::st_distance(p_ini, p_fin)) # Lv

  # Sinuosity index Is = Lc / Lv; undefined (NA) if Lv <= 0
  isinu <- if (!is.na(lv_m) && lv_m > 0) len_m / lv_m else NA_real_

  # Segment slope (m/m) using elevation range normalized by Lc
  slope <- if (!is.na(len_m) && len_m > 0) (z_max - z_min) / len_m else NA_real_

  # Assemble attributes (note: 'lenght' kept as-is to preserve schema)
  out <- data.frame(
    uid = uid,
    comid = comid,
    elev_max = z_max,
    elev_min = z_min,
    lenght   = len_m,
    lv       = lv_m,
    sinuosity = isinu,
    slope    = slope,
    check.names = FALSE
  )
  sf::st_sf(out, geometry = sfc_line)
}


# INPUTS
# DEM: elevation raster used for profiling along river lines.
# Rivers: drainage network as LINESTRING/MULTILINESTRING.
dem <- raster::raster("outputs/dem.tif")  # verify path exists
rivers <- sf::st_read("inputs/geoglows_drainage_network.gpkg", quiet = TRUE)


# If you need to preserve MULTILINESTRING geometry, skip casting below.
# Here, cast to LINESTRING to ensure one record per simple line segment.
rivers <- sf::st_cast(rivers, "LINESTRING", warn = FALSE)


# Align vector CRS to the DEM's CRS to ensure distances/areas are computed in
# consistent metric units.
dem_crs <- sf::st_crs(raster::crs(dem))
if (sf::st_crs(rivers) != dem_crs) {
  rivers <- sf::st_transform(rivers, dem_crs)
}


# Extract geometries to iterate efficiently
geoms <- sf::st_geometry(rivers)


# For each line geometry, compute longitudinal metrics against the DEM.
# The uid is formatted as a zero-padded running segment id for traceability.
res_list <- lapply(seq_along(geoms), function(i) {
  line_stats(comid = rivers$LINKNO[i], geom = geoms[i],
             dem = dem, crs = dem_crs, uid = sprintf("seg_%07d", i))
})

# Bind rows into a single sf object (rbind.sf)
res_sf <- do.call(rbind, res_list)


# Write results to a GeoPackage. Setting delete_dsn = TRUE replaces any
# existing file at the destination path.
sf::st_write(res_sf,
             dsn   = "workspace/slope.gpkg",
             layer = "slope",
             delete_dsn = TRUE)