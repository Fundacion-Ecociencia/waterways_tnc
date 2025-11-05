#===============================================================================
#' @title
#'    DEM fusion with linear-bias correction and cosine feathering
#' @author
#'    Juseth E. Chancay
#' @date
#'    2025-10-21
#' @description
#'    1. Corrects ALOS PALSAR DEM (12m → 5m) by linear difference vs a 5 m DEM.
#'    2. Builds a "gaps" raster (NA locations), computes distance to gaps using
#'        gdal_proximity, and creates a weight mask with a cosine taper.
#'    3. Blends both DEMs with the weights to obtain a smooth final DEM.
#' @dependencies
#'    1. R packages: raster, sf, sp
#'    2. External tool: gdal_proximity (installed with QGIS/GDAL)
#===============================================================================

# Import libraries and packages
# install.packages("raster") #nolint
# install.packages("sf") #nolint
library(raster)
library(sf)
library(sp)


# Environmental variable
# - Add to PATH the folder containing gdal_proximity.exe (from QGIS).
# - Typical Windows path for QGIS 3.34; adjust to your installation.
Sys.setenv(PATH = paste("C:/Program Files/QGIS 3.34.11/apps/Python312/Scripts",
                        Sys.getenv("PATH"), sep = ";"))


# Read and prepare study area (vector)
# - st_make_valid: fixes invalid geometries.
# - st_union: dissolves features into a single polygon.
# - Convert to 'sp' for raster package compatibility.
area <- st_read("inputs/study_area.gpkg", quiet = TRUE)
area <- st_make_valid(area)
area <- st_union(area)
area_sp <- as_Spatial(area)


# Resample ALOS PALSAR DEM (12m) to 5m
# - resample(..., method="ngb"): nearest neighbor (for categorical/index).
dem5  <- raster("inputs/dem_sig_tierras_5m.tif")
dem12 <- raster("inputs/dem_alos_palsar_12m.tif")
dem12 <- resample(dem12, dem5, method = "ngb", progress = "text")


# Correct ALOS PALSAR DEM by linear difference
# - diff = dem12 - dem5: difference vs reference DEM.
# - md: mean difference; subtract to remove average bias.
# - Set CRS explicitly (UTM 18S WGS84) for the corrected dem12.
diff <- dem12 - dem5
writeRaster(diff, "workspace/dem_difference.tif", overwrite = TRUE)
md <- cellStats(diff, stat = "mean", na.rm = TRUE) # 22.158
dem12 <- dem12 - md
crs(dem12) <- "+proj=utm +zone=18 +south +datum=WGS84 +units=m +no_defs"


# Build the gaps raster (cells where dem5 is NA)
# - Assign 1 where dem5 is NA (gap) and NA elsewhere.
# - Mask to study area and set CRS.
gaps <- calc(dem5, function(x) ifelse(is.na(x), 1, NA))
gaps <- mask(gaps, area_sp)
crs(gaps) <- "+proj=utm +zone=18 +south +datum=WGS84 +units=m +no_defs"
writeRaster(gaps, "workspace/dem_gaps.tif", overwrite = TRUE)


# Compute distance-to-gaps raster using GDAL Proximity
# - buffer: max distance (m) for weighting/normalization.
# - -distunits GEO: uses raster CRS units (meters in projected CRS).
# - -values 1: distances to pixels with value 1 (the gaps).
# - -nodata -32767: NoData value in the output.
buffer <- 500
src <- "workspace/dem_gaps.tif"
dst <- "workspace/dem_distance.tif"
cmd <- "gdal_proximity.exe"
args <- c(
  "-srcband", "1",
  "-distunits", "GEO",
  "-values", "1",
  "-maxdist", format(buffer, nsmall = 1, trim = TRUE),
  "-nodata", "-32767.0",
  "-ot", "Float32",
  "-of", "GTiff",
  src,
  dst
)
# Capture stdout/stderr for logging and troubleshooting.
out <- system2(cmd, args = args, stdout = TRUE, stderr = TRUE)
cat(paste(out, collapse = "\n"))


# Build the weight raster (cosine taper)
# - Replace -32767 (NoData) with 500 (max distance).
# - clamp: limit distances to [0, buffer].
# - Weight w = 0.5*(1 + cos(pi*(buffer - x)/buffer)), x in [0, buffer].
#   * Near gaps (x≈0): w≈0 (gives more weight to dem12).
#   * Far from gaps (x≈buffer): w≈1 (gives more weight to dem5).
din <- calc(
  raster("workspace/dem_distance.tif"),
  fun = function(x) ifelse(x == -32767, 500, x),
  progress = "text"
)
dclamp <- clamp(
  din,
  lower = 0,
  upper = buffer,
  useValues = TRUE,
  progress = "text"
)
weight <- calc(
  dclamp,
  fun = function(x) 0.5 * (1 + cos(pi * (buffer - x) / buffer)),
  progress = "text"
)
crs(weight) <- "+proj=utm +zone=18 +south +datum=WGS84 +units=m +no_defs"


# Compute the final DEM by weighted blending
# - Mask the weight raster to the study area.
# - blend_fun: convex combination (w * dem5 + (1 - w) * dem12).
area_sp <- spTransform(area_sp, crs(weight))
weight <- mask(weight, area_sp, progress = "text")

blend_fun <- function(w, dem5, dem12) {
  ifelse(!is.na(dem5), w * dem5 + (1 - w) * dem12, dem12)
}

dem_blend <- overlay(
  weight,
  dem5,
  dem12,
  fun = blend_fun,
  forcefun = TRUE,
  progress = "text"
)
writeRaster(dem_blend, "outputs/dem.tif", overwrite = TRUE, progress = "text")