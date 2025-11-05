#===============================================================================
#' @title
#'   Composite river index from level, sinuosity, and slope proxies
#' @author
#'   Juseth E. Chancay
#' @date
#'   2025-10-28
#' @description
#'   1. Define three categorical indices:
#'      - Level index from (level - taut),
#'      - Sinuosity index adjusted by phi = slora / width,
#'      - Slope index from bed slope thresholds.
#'   2. Read per-reach hydraulic proxies from CSV and compute
#'      nli (level), nsi (sinuosity), nsp (slope).
#'   3. Aggregate a composite 'index' as the rounded mean of
#'      the three indices, with a safety rule if slope index == 1.
#'   4. Join indices to reaches and export to a GeoPackage layer.
#' @dependencies
#'   1. R packages: sf, raster, dplyr
#===============================================================================

# Import libraries and packages
# install.packages("raster") #nolint
# install.packages("sf") #nolint
# install.packages("dplyr") #nolint
suppressPackageStartupMessages({
  library(sf)
  library(raster)
  library(dplyr)
})


#' Map stage relative to a taut level into a categorical "level index"
#'
#' @param level Numeric stage (m).
#' @param taut  Numeric reference level (m).
#' @return Integer class in {1, 3, 6, 9} via interval thresholds.
level_index <- function(level, taut){
  t <- level - taut
  breaks <- c(-Inf, 0.8, 1.5, 3.0, Inf)
  classes <- c(1, 3, 6, 9)
  idx <- findInterval(t,
                      vec = breaks,
                      rightmost.closed = TRUE,
                      all.inside = TRUE)
  classes[idx]
}


#' Map sinuosity into a categorical "sinuosity index" with width correction
#'
#' @param width      Numeric water-surface width (m).
#' @param sinuosity  Numeric sinuosity (Lc/Lv).
#' @param slora      Numeric characteristic length scale (m).
#' @return Integer class in {9, 4, 1} after phi-based adjustments.
sinuosity_index <- function(width, sinuosity, slora){
  # Adjust sinuosity based on phi = slora / width
  phi <- slora / width
  sinuosity <- ifelse(phi < 0.25, sinuosity - 0.05, sinuosity)
  sinuosity <- ifelse(phi > 0.40, sinuosity - 0.10, sinuosity)

  # Classify adjusted sinuosity by thresholds
  breaks <- c(-Inf, 1.2, 1.5, Inf)
  classes <- c(9, 4, 1)
  idx <- findInterval(sinuosity,
                      vec = breaks,
                      rightmost.closed = TRUE,
                      all.inside = TRUE)
  classes[idx]
}

#' Map bed slope into a categorical "slope index"
#'
#' @param slope Numeric bed slope (m/m).
#' @return Integer class in {9, 4, 1} via fixed thresholds.
slope_index <- function(slope){
  breaks <- c(-Inf, 1 / 1500, 1 / 750, Inf)
  classes <- c(9, 4, 1)
  idx <- findInterval(slope,
                      vec = breaks,
                      rightmost.closed = TRUE,
                      all.inside = TRUE)
  classes[idx]
}


# Read hydraulic proxies table produced upstream (level, width, sinuosity, slope)
data <- read.table("workspace/proxies.csv", sep = ",", header = TRUE)


# Compute individual indices:
# - nli: level index (using a shifted level by +0.5 vs taut = 0.3)
# - nsi: sinuosity index (with phi-based correction using slora = 5 m)
# - nsp: slope index
data$nli <- level_index(data$level + 0.5, 0.3)
data$nsi <- sinuosity_index(data$width, data$sinuosity, slora = 5)
data$nsp <- slope_index(data$slope)


# Composite index = rounded mean; enforce minimum by slope index if needed
data$index <- round((data$nli + data$nsi + data$nsp) / 3, 0)
data$index <- ifelse(data$nsp == 1, 1, data$index)
# Optionally enforce by level index as well:
# data$index <- ifelse(data$nli == 1, 1, data$index)


# Load reaches and left-join computed indices by unique id 'uid'
reaches <- st_read("workspace/slope.gpkg", quiet = TRUE)
reaches <- reaches %>%
  select(uid, comid) %>%
  left_join(data, by = "uid")


# Write to GeoPackage (layer 'index'); create or overwrite as per GDAL defaults
st_write(reaches, dsn = "outputs/index.gpkg", layer = "index")
