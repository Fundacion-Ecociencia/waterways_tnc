#===============================================================================
#' @title
#'   Hydraulic metrics from cross-section profiles and Manning-based proxies
#' @author
#'   Juseth E. Chancay
#' @date
#'   2025-10-27
#' @description
#'   1. Load reach geometries and per-reach cross-section TXT profiles.
#'   2. For each profile and a set of candidate water levels (h), compute
#'      wetted cross-sectional area, wetted perimeter, hydraulic radius,
#'      and water-surface width using polygonal integration.
#'   3. Derive velocity and discharge proxies using a Manning-type relation.
#'   4. Interpolate hydraulic metrics at a target streamflow.
#'   5. Export consolidated proxies to CSV.
#' @dependencies
#'   1. R packages: sf, raster
#' @notes
#'   - Profiles must provide columns 'station' (m) and 'elev' (m).
#'   - The canonical Manning formula uses hydraulic radius R = A/P; the
#'     implementation below computes velocity using perimeter^(2/3) as coded.
#'     If hydraulic radius was intended, adapt the expression accordingly.
#===============================================================================

# Import libraries and packages
# install.packages("raster") #nolint
# install.packages("sf") #nolint
suppressPackageStartupMessages({
  library(sf)
  library(raster)
})

# --- Function: hydraulic_metrics ---------------------------------------------
#' Compute wetted metrics for a given water level on a 2D cross-section profile
#'
#' @param profile data.frame with columns:
#'   - station: longitudinal coordinate along the transect (m).
#'   - elev: bed elevation at each station (m).
#' @param h numeric, water level relative to the local zero (m).
#' @param tol numeric, tolerance for comparisons (default 1e-9).
#'
#' @return data.frame (single row) with:
#'   - level: the evaluated water level h (m),
#'   - area: wetted cross-sectional area (m^2),
#'   - perimeter: wetted perimeter length (m),
#'   - radio: hydraulic radius A/P (m),
#'   - width: horizontal water-surface width (m).
#'
#' @details
#'   - The profile is re-based to start at station = 0 and elev ≥ 0.
#'   - Line-level intersections at z = h are inserted to ensure that polygon
#'     integration honors the waterline crossings.
#'   - Area is computed via trapezoids over fully submerged segments only;
#'     wetted perimeter is the Euclidean length of submerged bed segments.
hydraulic_metrics <- function(profile, h, tol = 1e-9) {
  stopifnot(all(c("station", "elev") %in% names(profile)))
  df <- profile[, c("station", "elev")]
  df <- df[order(df$station), , drop = FALSE]
  df$station <- round(df$station - min(df$station, na.rm = TRUE), 3)
  df$elev <- round(df$elev - min(df$elev, na.rm = TRUE), 3)

  # ---- insert intersections of profile with the water level ------------------
  # Insert points where the polyline crosses z = h, so subsequent integration
  # operates on segments that align with the waterline.
  insert_xlevel <- function(x, z, h, tol = 1e-9) {
    n <- length(x)
    xn <- numeric(0)
    zn <- numeric(0)
    for (i in seq_len(n - 1)) {
      x1 <- x[i]
      x2 <- x[i + 1]
      z1 <- z[i]
      z2 <- z[i + 1]
      xn <- c(xn, x1)
      zn <- c(zn, z1)
      d1 <- z1 - h
      d2 <- z2 - h
      if (d1 * d2 < 0) {
        # Linear interpolation to find crossing with z = h
        t  <- (h - z1) / (z2 - z1)
        xi <- x1 + t * (x2 - x1)
        xn <- c(xn, xi)
        zn <- c(zn, h)
      }
    }
    xn <- c(xn, x[n])
    zn <- c(zn, z[n])
    data.frame(station = xn, elev = zn)
  }

  dfi <- insert_xlevel(df$station, df$elev, h, tol = tol)

  # ---- metrics on fully submerged segments -----------------------------------
  # Compute area (trapezoidal), wetted perimeter, and width using only segments
  # that are entirely below (or on) the water level.
  x  <- dfi$station
  z  <- dfi$elev
  n  <- length(x)
  if (n < 2) {
    return(list(area = 0, wetted_perimeter = 0,
                profile_aug = dfi, wet_seg = logical(0)))
  }

  below <- z <= h + tol
  dx    <- diff(x)
  dz    <- diff(z)
  seg_wet <- below[-n] & below[-1]

  # Area = sum of trapezoids of (h - z)+ over wetted segments
  h1 <- pmax(0, h - z[-n])
  h2 <- pmax(0, h - z[-1])
  area <- sum(0.5 * (h1[seg_wet] + h2[seg_wet]) * abs(dx[seg_wet]))

  # Wetted perimeter = bed length in contact with water
  perim <- sum(sqrt(dx[seg_wet]^2 + dz[seg_wet]^2))

  # Water-surface width (horizontal projection)
  width <- sum(abs(dx[seg_wet]))

  data.frame(level = h,
             area = round(area, 3),
             perimeter = round(perim, 3),
             radio = round(area / perim, 3),
             width = round(width, 3))
}

# --- Function: generate_levels ------------------------------------------------
#' Generate a sequence of candidate water levels for a profile
#'
#' @param profile data.frame with 'station' and 'elev' columns (m).
#'
#' @return numeric vector of levels from 0.1 to max(elev), by 0.2 (m),
#'         after re-basing the profile to start at zero.
generate_levels <- function(profile){
  stopifnot(all(c("station", "elev") %in% names(profile)))
  df <- profile[, c("station", "elev")]
  df <- df[order(df$station), , drop = FALSE]
  df$station <- round(df$station - min(df$station, na.rm = TRUE), 3)
  df$elev <- round(df$elev - min(df$elev, na.rm = TRUE), 3)
  seq(0.1, max(df$elev[is.finite(df$elev)], na.rm = TRUE), by = 0.2)
}

# --- Function: hydraulic_from_streamflow -------------------------------------
#' Interpolate hydraulic state at a target discharge using a rating table
#'
#' @param tbl data.frame with columns: 'streamflow', 'level', 'width', 'velocity'.
#' @param q numeric, target discharge for interpolation.
#'
#' @return data.frame (single row) with interpolated 'level', 'width', 'velocity'
#'         at 'streamflow' = q; clamps to table endpoints if q is out of range.
hydraulic_from_streamflow <- function(tbl, q) {
  stopifnot(all(c("streamflow", "level",
                  "width", "velocity") %in% names(tbl)))

  # Remove rows with non-finite discharge and sort by discharge
  df <- tbl[is.finite(tbl$streamflow), , drop = FALSE]
  df <- df[order(df$streamflow), , drop = FALSE]

  qmin <- df$streamflow[1]
  qmax <- df$streamflow[nrow(df)]

  # Case 1: below minimum -> return first row with streamflow = q
  if (q <= qmin) {
    return(data.frame(
      streamflow = q,
      level      = df$level[1],
      width      = df$width[1],
      velocity   = df$velocity[1]
    ))
  }

  # Case 2: above maximum -> return last row with streamflow = q
  if (q >= qmax) {
    i <- nrow(df)
    return(data.frame(
      streamflow = q,
      level      = df$level[i],
      width      = df$width[i],
      velocity   = df$velocity[i]
    ))
  }

  # Case 3: inside range -> linear interpolation
  lvl <- approx(df$streamflow, df$level, xout = q)$y
  wid <- approx(df$streamflow, df$width, xout = q)$y
  vel <- approx(df$streamflow, df$velocity, xout = q)$y

  data.frame(
    streamflow = q,
    level      = lvl,
    width      = wid,
    velocity   = vel
  )
}

# --- Inputs -------------------------------------------------------------------
# Read reaches with attributes (expects a 'uid' to locate profile files).
reaches <- st_read("workspace/slope.gpkg", quiet = TRUE)
n <- nrow(reaches)
data <- data.frame()

# --- Loop: per-reach processing ----------------------------------------------
# For each reach:
#   - Load the TXT profile (lat,lon,station,elev,manning,slope),
#   - Define slope (prefers attribute 'slope'; otherwise mean profile slope),
#   - Define Manning n (mean of profile; fallback to 0.015),
#   - Generate candidate levels, compute hydraulic metrics per level,
#   - Compute velocity and discharge proxies, then interpolate metrics at qmean,
#   - Append to the consolidated output table.
for (i in 1:n) {
  feat <- reaches[i, ]
  att  <- st_drop_geometry(feat)
  file <- paste0("workspace/profiles/", att$uid[1], ".txt")
  tryCatch({
    df <- read.csv(file, sep = ",", header = TRUE)

    # Slope selection: use attribute if present; else fallback to profile mean
    slope <- ifelse(att$slope[1], att$slope[1], mean(df$slope, na.rm = TRUE))

    # Manning n: average along profile; fallback to a nominal 0.015
    manning <- mean(df$manning, na.rm = TRUE)
    manning <- ifelse(manning, manning, 0.015)

    # Water levels to evaluate (m)
    levels <- generate_levels(df)

    # Build rating table across levels
    out <- data.frame()
    for (level in levels) {
      m <- hydraulic_metrics(profile = df, h = level)
      out <- rbind(out, m)
    }

    # Velocity proxy via Manning-type expression (as coded)
    out$velocity <- (1 / manning) * out$perimeter^(2 / 3) * slope^(1 / 2)

    # Discharge proxy (Q = v * A)
    out$streamflow <- round(out$velocity * out$area, 1)
    out$velocity <- round(out$velocity, 3)

    # Interpolate hydraulic state at target discharge qmean
    tbl <- hydraulic_from_streamflow(out, att$qmean[1])

    # Attach auxiliary attributes for output
    tbl$slope <- slope
    tbl$sinuosity <- att$sinuosity[1]
    tbl$uid <- att$uid[1]

    # Accumulate results
    data <- rbind(data, tbl)
  }, error = function(e) {
    # Continue on error, reporting the failing reach id
    message("Error en ", att$uid[1], ": ", conditionMessage(e))
  })
}

# --- Post-processing ----------------------------------------------------------
# Format numeric fields for compactness/consistency
data$slope <- round(data$slope, 4)
data$sinuosity <- round(data$sinuosity, 3)

# --- Output -------------------------------------------------------------------
# Write consolidated proxies to CSV (comma-separated, with header).
write.table(data,
            "workspace/proxies.csv",
            sep = ",",
            dec = ".",
            row.names = FALSE,
            col.names = TRUE)
