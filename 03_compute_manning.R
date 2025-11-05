#===============================================================================
#' @title
#'   Reclassify land-cover codes to Manning n (floodplain) and export GeoTIFF
#' @author
#'   Juseth E. Chancay
#' @date
#'   2025-10-22
#' @description
#'   1. Load a discrete/integer land-cover raster (MapBiomas 2023).
#'   2. Read a lookup table mapping class codes -> floodplain Manning's n.
#'   3. Build a reclassification matrix using half-open bins [v-0.5, v+0.5)
#'      so only the exact integer v is captured.
#'   4. Reclassify to a floating-point raster of Manning's n
#'      (non-listed values become NA).
#'   5. Write the result as a tiled, compressed 32-bit float GeoTIFF.
#' @dependencies
#'   1. R packages: raster, sf, sp
#===============================================================================

# Import libraries and packages
# install.packages("raster") #nolint
# install.packages("sf") #nolint
# install.packages("sp") #nolint
library(raster)
library(sf)
library(sp)


# 1) Load the integer-coded land-cover raster (ensure the path exists).
mb <- raster("inputs/map_biomas_2023.tif")


# 2) Read the lookup table: 'value' (class code) -> 'n_floodplain' (Manning n).
#    Expecting a tab-separated file with headers. Keep only the required columns
lut <- read.table("inputs/manning_reclass.txt", sep = "\t", header = TRUE)
lut <- lut[c("value", "n_floodplain")]


# 3) Build the reclassification matrix using half-open windows [v-0.5, v+0.5).
#    This ensures only the integer value 'v' falls inside its bin. Everything
#    else remains NA unless covered by another bin.
rcl <- do.call(rbind, lapply(seq_len(nrow(lut)), function(i) {
  c(lut$value[i] - 0.5, lut$value[i] + 0.5, lut$n_floodplain[i])
}))
colnames(rcl) <- c("from", "to", "becomes")

# 4) Reclassify to Manning's n.
#    - right = FALSE: intervals are left-closed, right-open [from, to)
#    - include.lowest = TRUE: include the lowest 'from' bound
#    - Values not present in 'lut' are left as NA by default.
manning <- reclassify(mb, rcl, right = FALSE, include.lowest = TRUE)
names(manning) <- "manning"

# 5) Write the raster to GeoTIFF (32-bit float), tiled and compressed.
#    - COMPRESS=LZW: lossless compression
#    - TILED=YES: internal tiling for faster reads on subsets
#    - BIGTIFF=IF_SAFER: use BigTIFF when file > 4 GB
#    - NAflag: explicit NoData value
writeRaster(
  manning,
  filename = "workspace/manning.tif",
  format = "GTiff",
  datatype = "FLT4S",
  options = c("COMPRESS=LZW", "TILED=YES", "BIGTIFF=IF_SAFER"),
  NAflag = -9999,
  overwrite = TRUE,
  progress = "text"
)
