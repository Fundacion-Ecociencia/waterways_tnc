#===============================================================================
#' @title
#'   Cross-section extraction and central-slope estimation from a DEM, with
#'   transect profiles exported to TXT and transects saved to GeoPackage
#' @author
#'   Juseth E. Chancay
#' @date
#'   2025-10-24
#' @description
#'   1. Define utility functions to (a) estimate river width from discharge,
#'      (b) build a perpendicular transect at a center node, (c) densify lines,
#'      (d) extract DEM elevations, (e) compute path length, and (f) sample
#'      points along a transect with stationing.
#'   2. Read inputs: a DEM, a vector drainage network (in EPSG:32718), and a
#'      Manning-n raster for floodplains.
#'   3. For each river feature:
#'      - Estimate width from discharge (bounded power law, scaled),
#'      - Densify the line and derive a central window,
#'      - Compute central slope (m/m) from upstream/downstream DEM samples,
#'      - Build a perpendicular transect at the center,
#'      - Sample N points along the transect and extract DEM and Manning-n,
#'      - Export a TXT profile (lat, lon, station, elev, manning, slope),
#'      - Store the transect geometry and attributes to a GeoPackage layer.
#'   4. Return a data.frame with summary metrics per feature.
#' @dependencies
#'   1. R packages: sf, raster, sp
#' @notes
#'   - Assumes projected coordinates in meters (EPSG:32718; UTM 18S).
#'   - DEM and Manning rasters should be co-registered or close enough for
#'     bilinear sampling to be meaningful.
#'   - The drainage network must include a numeric 'discharge' column; here it
#'     is temporarily mapped from 'qmax'.
#===============================================================================

# Import libraries and packages
# install.packages("raster") #nolint
# install.packages("sf") #nolint
suppressPackageStartupMessages({
  library(sf)
  library(raster)
})

# ------------------------------ Utilities -------------------------------------
# Helper functions used by the main workflow. These do not alter I/O and are
# written to be composable and side-effect free.

# Estimate river width from discharge using a bounded power law and a scaling
# factor. Output is in meters, capped in [min_w, max_w], then multiplied by 6.
river_width_from_Q <- function(Q, a = 7.5, b = 0.5,
                               min_w = 10, max_w = 3000) {
  w <- a * (Q ^ b)
  w <- pmax(min_w, pmin(w, max_w))
  w <- 6 * w
}

# Build a perpendicular transect (LINESTRING) centered at 'center_xy'. The
# perpendicular is computed from the local tangent vector defined by the
# previous and next vertices. CRS is set to EPSG:32718 (meters).
make_perp_transect <- function(center_xy, prev_xy, next_xy, width_m) {
  vx <- next_xy[1] - prev_xy[1]
  vy <- next_xy[2] - prev_xy[2]
  vlen <- sqrt(vx * vx + vy * vy)
  if (vlen == 0) stop("Degenerate tangent at the center node.")
  ux <- -vy / vlen
  uy <-  vx / vlen
  half <- width_m / 2
  p1 <- c(center_xy[1] - half * ux, center_xy[2] - half * uy)
  p2 <- c(center_xy[1] + half * ux, center_xy[2] + half * uy)
  st_sfc(st_linestring(rbind(p1, p2)), crs = 32718)
}

# Densify a LINESTRING by segmentization with maximum segment length
# 'dfMaxLength' (meters in projected CRS).
densify_linestring <- function(geom, dfMaxLength = 10) {
  st_segmentize(geom, dfMaxLength = dfMaxLength)
}

# Bilinear elevation/sample extraction from a raster at XY coordinates.
extract_z <- function(rst, xy) {
  raster::extract(rst, xy, method = "bilinear")
}

# Compute polyline path length (meters) from an (x, y) matrix in order.
path_length <- function(xy_mat) {
  if (nrow(xy_mat) < 2) return(0)
  dx <- diff(xy_mat[, 1])
  dy <- diff(xy_mat[, 2])
  sum(sqrt(dx * dx + dy * dy))
}

# Evenly sample 'n_pts' points along a LINESTRING transect, returning a data
# frame with x, y, and station (centered, meters; 0 at center).
sample_transect_points <- function(line, n_pts = 201) {
  n_pts <- max(2, as.integer(n_pts))
  s <- seq(0, 1, length.out = n_pts)
  mp <- st_line_sample(line, sample = s)
  pts <- st_cast(mp, "POINT")
  xy <- do.call(rbind, lapply(pts, st_coordinates))
  L <- as.numeric(st_length(line))
  station <- (s - 0.5) * L
  data.frame(x = xy[, 1], y = xy[, 2], station = station)
}

# ------------------------------- Main -----------------------------------------
# High-level routine:
# - Computes transects, central slope (m/m), writes TXT profiles per segment,
#   and exports transects to a GPKG layer.
# - Returns a summary table for downstream analyses.
# The Manning raster path is provided via 'manning_path' (EPSG:32718 expected).

# Compute sections, central slope (m/m), and write transects to a GPKG.
# Also write per-reach TXT with: lat, lon, station, elev, manning, slope.
compute_sections_and_slope <- function(
  dem_path,
  gpkg_path,
  gpkg_layer = NULL,
  id_col = "id",
  out_dir = "profiles",
  a = 7.5, b = 0.5, min_w = 10, max_w = 3000,
  densify_m = 10,
  n_samples = 201,
  gpkg_xs_out = file.path(out_dir, "transects.gpkg"),
  gpkg_xs_layer = "transects",
  overwrite_gpkg = TRUE,
  manning_path = "workspace/manning.tif"   # <--- NEW
) {
  # Ensure output directories exist (idempotent).
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  dir.create(dirname(gpkg_xs_out), showWarnings = FALSE, recursive = TRUE)

  # Load rasters: DEM and Manning-n (assumed EPSG:32718).
  dem <- raster(dem_path)
  man <- raster(manning_path)  # <--- NEW (EPSG:32718)

  # Read the drainage network (optionally selecting a layer).
  net <- if (is.null(gpkg_layer)) {
    st_read(gpkg_path, quiet = TRUE)
  } else {
    st_read(gpkg_path, layer = gpkg_layer, quiet = TRUE)
  }
  # Temporary mapping: set 'discharge' from existing 'qmax'.
  net$discharge <- net$qmax  # NOTE: replace with your actual field

  # Validate presence of 'discharge' as numeric input.
  if (!("discharge" %in% names(net))) {
    stop("Network must include a numeric 'discharge' column.")
  }

  # Enforce projected CRS in EPSG:32718 (meters).
  if (is.na(st_crs(net)$epsg) || st_crs(net)$epsg != 32718) {
    stop("Network must be in EPSG:32718 (UTM 18S).")
  }

  # Preallocate lists for per-feature outputs.
  res_rows <- vector("list", nrow(net))
  xs_list  <- vector("list", nrow(net))

  for (i in seq_len(nrow(net))) {
    # One feature at a time (keeps memory footprint reasonable).
    feat <- net[i, , drop = FALSE]

    # Estimate transect width from discharge with bounds and scaling.
    Q <- as.numeric(feat$discharge)
    width_m <- if (!is.finite(Q)) {
      warning(sprintf("Row %d has NA discharge; using min_w.", i))
      min_w
    } else {
      river_width_from_Q(Q, a, b, min_w, max_w)
    }

    # Geometry preparation: merge multi-parts, then densify to target spacing.
    geom <- st_geometry(feat)[[1]]
    if (inherits(geom, "MULTILINESTRING")) geom <- st_line_merge(geom)
    geom <- densify_linestring(geom, dfMaxLength = densify_m)

    # Ensure sufficient vertices around the center; if not, densify or pad.
    coords <- st_coordinates(geom)[, 1:2, drop = FALSE]
    n_vert <- nrow(coords)
    if (n_vert < 7) {
      geom <- densify_linestring(geom, dfMaxLength = max(1, densify_m / 2))
      coords <- st_coordinates(geom)[, 1:2, drop = FALSE]
      n_vert <- nrow(coords)
      if (n_vert < 7) {
        # Pad endpoints until we have at least 7 vertices.
        while (n_vert < 7) {
          coords <- rbind(coords[1, , drop = FALSE],
                          coords,
                          coords[nrow(coords), , drop = FALSE])
          n_vert <- nrow(coords)
        }
        geom <- st_sfc(st_linestring(coords), crs = 32718)
      }
    }

    # Indexing around the center node (window = ±3 vertices).
    n_idx <- floor((n_vert + 1) / 2)
    i1 <- max(1, n_idx - 3); i2 <- min(n_vert, n_idx + 3)
    prev_i <- max(1, n_idx - 1); next_i <- min(n_vert, n_idx + 1)

    center_xy <- coords[n_idx, ]
    prev_xy   <- coords[prev_i, ]
    next_xy   <- coords[next_i, ]

    # ------------------ Central slope (m/m) first ------------------------
    # Derive local window length and end elevations, then compute dz/length.
    win_xy   <- coords[i1:i2, , drop = FALSE]
    win_len  <- path_length(win_xy)
    up_xy    <- coords[i1, ]; dn_xy <- coords[i2, ]
    up_z     <- extract_z(dem, matrix(up_xy, nrow = 1))
    dn_z     <- extract_z(dem, matrix(dn_xy, nrow = 1))
    dz       <- as.numeric(up_z - dn_z)
    slope_mm <- if (win_len > 0) dz / win_len else NA_real_

    # --------------------- Transect and sampling -------------------------
    # Build perpendicular transect at center; sample N stations along it.
    transect <- make_perp_transect(center_xy, prev_xy, next_xy, width_m)
    samp_df  <- sample_transect_points(transect, n_pts = n_samples)

    # Prepare sampling points in UTM and WGS84 for output coordinates.
    pts_utm <- st_as_sf(samp_df, coords = c("x", "y"), crs = 32718)
    pts_wgs <- st_transform(pts_utm, 4326)
    xy_wgs  <- st_coordinates(pts_wgs)

    # Extract DEM profile and Manning-n along the transect (bilinear).
    z_prof      <- extract_z(dem, st_coordinates(pts_utm))
    manning_prof <- raster::extract(man, st_coordinates(pts_utm),
                                    method = "bilinear")  # <--- NEW

    # ----------------------- Profile to TXT (NEW format) -----------------
    # Build a stable base id: if the feature id already looks like 'seg_####',
    # keep it; otherwise, zero-pad an integer id.
    seg_val <- feat[[id_col]][1]
    base_uid <- if (is.character(seg_val)) {
      maybe_num <- suppressWarnings(as.integer(gsub("\\D", "", seg_val)))
      if (is.na(maybe_num)) seg_val else sprintf("seg_%07d", maybe_num)
    } else if (is.numeric(seg_val)) {
      sprintf("seg_%07d", as.integer(seg_val))
    } else {
      sprintf("seg_%07d", i)
    }

    # Assemble profile table (lat, lon, station, elev, manning, slope).
    prof_out <- data.frame(
      lat     = xy_wgs[, 2],
      lon     = xy_wgs[, 1],
      station = samp_df$station,
      elev    = as.numeric(z_prof),
      manning = as.numeric(manning_prof),     # <--- NEW
      slope   = rep(abs(slope_mm), length(z_prof)) # <--- NEW (constant)
    )

    uid_txt  <- paste0(base_uid, ".txt")
    out_path <- file.path(out_dir, uid_txt)

    # Write CSV-like TXT (comma-separated, with header).
    utils::write.table(
      prof_out, file = out_path, sep = ",",
      row.names = FALSE, col.names = TRUE, quote = FALSE
    )

    # -------------------- Save transect to GPKG --------------------------
    # Store transect geometry and attributes; CRS is EPSG:32718.
    xs_sf <- st_sf(
      id = base_uid,
      uid = base_uid,
      discharge = Q,
      width_m = width_m,
      slope_m_m = slope_mm,
      profile_path = out_path,
      geometry = transect,
      crs = 32718
    )
    xs_list[[i]] <- xs_sf

    # Tabular summary for function return value.
    res_rows[[i]] <- data.frame(
      id = base_uid,
      uid = uid_txt,
      width_m = width_m,
      win_len_m = win_len,
      z_up = up_z,
      z_dn = dn_z,
      dz = dz,
      slope_m_m = slope_mm,
      profile_path = out_path,
      stringsAsFactors = FALSE
    )
  }

  # Bind per-feature summaries and write all transects to GeoPackage.
  out <- do.call(rbind, res_rows)
  rownames(out) <- NULL

  xs_all <- do.call(rbind, xs_list)
  st_write(xs_all, dsn = gpkg_xs_out, layer = gpkg_xs_layer,
           delete_dsn = overwrite_gpkg, quiet = TRUE)

  invisible(out)
}

# --- Execution ----------------------------------------------------------------
# Run the pipeline with explicit inputs/outputs and parameters:
# - DEM path, network GPKG (layer optional), identifier column, output folder,
#   width-discharge parameters (a, b, bounds), densification step, number of
#   transect samples, and output GeoPackage/layer for transects.
out_df <- compute_sections_and_slope(
  dem_path   = "inputs/dem_alos_palsar_12m.tif",
  gpkg_path  = "workspace/slope.gpkg",
  gpkg_layer = NULL,
  id_col     = "uid",
  out_dir    = "workspace/profiles",
  a = 7.5,
  b = 0.5,
  min_w = 10,
  max_w = 3000,
  densify_m = 10,
  n_samples = 201,
  gpkg_xs_out = "workspace/transects.gpkg",
  gpkg_xs_layer = "transects",
  overwrite_gpkg = TRUE,
  manning_path = "workspace/manning.tif"
)
