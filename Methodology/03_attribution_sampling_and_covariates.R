# 02_landtrendr_disturbance_products.R
# Objective 2 (Attribution analysis):
# LandTrendr disturbance products within mangroves
#  - align mangrove mask and LandTrendr grid
#  - annual patch metrics (unfiltered / filtered)
#  - per-year binary / clump rasters
#  - cumulative disturbance masks + earliest filtered YOD
#  - continuous time-since-disturbance (TSD, years)

rm(list = ls(all = TRUE)); gc()
options(scipen = 999)

library(terra)
library(dplyr)

terraOptions(memfrac = 0.8)

# -------------------------------------------------
# 1. Paths (edit for your repo/layout)
# -------------------------------------------------
paths <- list(
  shp_mangrove   = "Shp/Final/ManGSaFExt.shp",
  ras_mangrove   = "Data/MangroveExtent.tif",            # 0/1 mask
  ras_landtrendr = "Data/Degrdation/Degrdn_Mala-90-23.tif", # yod, mag, dur, preval, rate, dsnr
  out_dir        = "Outputs"
)

dir.create(paths$out_dir, showWarnings = FALSE)
dir.create(file.path(paths$out_dir, "rasters_unfiltered"),
           showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(paths$out_dir, "rasters_filtered"),
           showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------
# 2. Inputs and alignment to LandTrendr grid
# -------------------------------------------------
shape       <- vect(paths$shp_mangrove)
mangroveExt <- rast(paths$ras_mangrove)
landtendr   <- rast(paths$ras_landtrendr)

if (!all(c("yod","mag","dur","preval","rate","dsnr") %in% names(landtendr))) {
  names(landtendr) <- c("yod","mag","dur","preval","rate","dsnr")[seq_len(nlyr(landtendr))]
}

mangroveExt <- crop(mangroveExt, shape, mask = TRUE)
landtendr   <- crop(landtendr,   shape, mask = TRUE)

yod <- landtendr[["yod"]]
mag <- landtendr[["mag"]]
dur <- landtendr[["dur"]]

m01_native <- ifel(is.na(mangroveExt), 0, mangroveExt)

m01_yod <- if (compareGeom(m01_native, yod, stopOnError = FALSE)) {
  m01_native
} else {
  resample(m01_native, yod, method = "near")
}

mang_mask <- ifel(m01_yod == 1, 1, NA)

landtendr_mang <- mask(landtendr, mang_mask)
yod_mang <- landtendr_mang[["yod"]]
mag_mang <- landtendr_mang[["mag"]]
dur_mang <- landtendr_mang[["dur"]]

base_area_km2 <- expanse(ifel(mangroveExt == 1, 1, NA), unit = "km")[1, "area"]
alig_area_km2 <- expanse(mang_mask, unit = "km")[1, "area"]

drift_pct <- abs(alig_area_km2 - base_area_km2) / base_area_km2 * 100
if (!is.finite(drift_pct) || drift_pct > 10) {
  stop(sprintf("Area drift is %.1f%% (>10%%) — check mask alignment / MangroveExtent 0/1.", drift_pct))
}

yrs <- sort(freq(yod_mang)[, "value"])
yrs <- yrs[yrs >= 1990 & yrs <= 2024]

# -------------------------------------------------
# 3. Helper: patch-level metrics from a 1/NA mask
# -------------------------------------------------
patch_stats <- function(mask_1_na, total_area_km2, year,
                        min_patch_npix = 1L, conn = 8L) {
  empty_row <- tibble(
    year = year,
    n_patches = 0L,
    density_patches_per_km2 = 0,
    disturbed_area_km2 = 0,
    mean_patch_km2 = NA_real_,
    mean_patch_ha  = NA_real_
  )
  
  n_true <- try(global(mask_1_na, "sum", na.rm = TRUE)[1, 1], silent = TRUE)
  if (inherits(n_true, "try-error") || is.na(n_true) || n_true == 0) return(empty_row)
  
  tf <- tempfile(pattern = sprintf("clumps_%d_", year), fileext = ".tif")
  cl <- patches(mask_1_na, directions = conn, zeroAsNA = TRUE,
                filename = tf, overwrite = TRUE)
  fcl <- freq(cl)
  if (is.null(fcl) || nrow(fcl) == 0) {
    unlink(tf); return(empty_row)
  }
  
  keep_ids <- fcl$value[fcl$count >= min_patch_npix]
  if (!length(keep_ids)) {
    unlink(tf); return(empty_row)
  }
  
  kept <- subst(cl, from = keep_ids, to = rep(1, length(keep_ids)))
  kept <- ifel(kept == 1, 1, NA)
  
  area_km2 <- expanse(kept, unit = "km")[1, "area"]
  if (is.na(area_km2)) area_km2 <- 0
  
  n_patches <- length(keep_ids)
  dens      <- n_patches / total_area_km2
  mean_km2  <- if (n_patches > 0) area_km2 / n_patches else NA_real_
  
  unlink(tf)
  
  tibble(
    year = year,
    n_patches = n_patches,
    density_patches_per_km2 = dens,
    disturbed_area_km2 = area_km2,
    mean_patch_km2 = mean_km2,
    mean_patch_ha  = 100 * mean_km2
  )
}

# -------------------------------------------------
# 4. Unfiltered patch metrics (all YOD events)
# -------------------------------------------------
unf_list <- lapply(yrs, function(y) {
  mask_y <- ifel(yod_mang == y, 1, NA)
  patch_stats(mask_y, alig_area_km2, year = y, min_patch_npix = 1L)
})

patch_unf <- bind_rows(unf_list) |>
  mutate(
    area_share_pct     = 100 * disturbed_area_km2 / alig_area_km2,
    density_per_100km2 = 100 * density_patches_per_km2
  )

write.csv(
  patch_unf,
  file.path(paths$out_dir, "landtendr_patch_density_unfiltered.csv"),
  row.names = FALSE
)

# -------------------------------------------------
# 5. Filtered patch metrics
#    mag ≥ Q75 (within mangroves, valid YOD), dur ≤ 2, min patch size ≥ 3 px
# -------------------------------------------------
mag_q75 <- global(
  ifel(yod_mang >= 1990 & yod_mang <= 2024, mag_mang, NA),
  fun   = quantile,
  probs = 0.75,
  na.rm = TRUE
)[1, 1]

min_patch_npix <- 3L
conn           <- 8L

fil_list <- lapply(yrs, function(y) {
  mask_log <- (yod_mang == y) & (dur_mang <= 2) & (mag_mang >= mag_q75)
  mask_y   <- ifel(mask_log, 1, NA)
  patch_stats(mask_y, alig_area_km2, year = y,
              min_patch_npix = min_patch_npix, conn = conn)
})

patch_fil <- bind_rows(fil_list) |>
  mutate(
    area_share_pct     = 100 * disturbed_area_km2 / alig_area_km2,
    density_per_100km2 = 100 * density_patches_per_km2
  )

write.csv(
  patch_fil,
  file.path(paths$out_dir, "landtendr_patch_density_filtered.csv"),
  row.names = FALSE
)

# -------------------------------------------------
# 6. Annual rasters (unfiltered / filtered + clumps)
# -------------------------------------------------
# A) Unfiltered binary YOD == year (1/NA)
for (y in yrs) {
  r <- ifel(yod_mang == y, 1, NA)
  writeRaster(
    r,
    filename = file.path(paths$out_dir, "rasters_unfiltered",
                         sprintf("unf_bin_%d.tif", y)),
    overwrite = TRUE,
    gdal      = c("COMPRESS=LZW", "TILED=YES"),
    datatype  = "INT1U"
  )
}

# B) Filtered binary + clumps (mag ≥ Q75, dur ≤ 2, ≥3 px)
for (y in yrs) {
  mask_log <- (yod_mang == y) & (dur_mang <= 2) & (mag_mang >= mag_q75)
  n_true   <- try(global(mask_log, "sum", na.rm = TRUE)[1, 1], silent = TRUE)
  if (inherits(n_true, "try-error") || is.na(n_true) || n_true == 0) next
  
  bin <- ifel(mask_log, 1, NA)
  
  writeRaster(
    bin,
    filename = file.path(paths$out_dir, "rasters_filtered",
                         sprintf("fil_bin_%d.tif", y)),
    overwrite = TRUE,
    gdal      = c("COMPRESS=LZW", "TILED=YES"),
    datatype  = "INT1U"
  )
  
  cl  <- patches(bin, directions = conn, zeroAsNA = TRUE)
  fcl <- freq(cl)
  
  if (!is.null(fcl) && nrow(fcl) > 0) {
    keep_ids <- fcl$value[fcl$count >= min_patch_npix]
    if (length(keep_ids) > 0) {
      writeRaster(
        cl,
        filename = file.path(paths$out_dir, "rasters_filtered",
                             sprintf("fil_clumps_%d_all.tif", y)),
        overwrite = TRUE,
        gdal      = c("COMPRESS=LZW", "TILED=YES"),
        datatype  = "INT4S"
      )
      
      kept <- subst(cl, from = keep_ids, to = rep(1, length(keep_ids)))
      kept <- ifel(kept == 1, 1, NA)
      
      writeRaster(
        kept,
        filename = file.path(paths$out_dir, "rasters_filtered",
                             sprintf("fil_bin_%d_kept.tif", y)),
        overwrite = TRUE,
        gdal      = c("COMPRESS=LZW", "TILED=YES"),
        datatype  = "INT1U"
      )
    }
  }
}

# -------------------------------------------------
# 7. Cumulative masks and earliest FILTERED YOD
# -------------------------------------------------
# Ever disturbed (unfiltered; any YOD in yrs)
ever_unf <- ifel(!is.na(yod_mang) & (yod_mang %in% yrs), 1, NA)
writeRaster(
  ever_unf,
  filename = file.path(paths$out_dir, "rasters_unfiltered",
                       "ever_disturbed_unfiltered.tif"),
  overwrite = TRUE,
  gdal      = c("COMPRESS=LZW", "TILED=YES"),
  datatype  = "INT1U"
)

# Ever disturbed (filtered) + earliest filtered YOD
ever_fil <- yod_mang * NA
yod_fil  <- yod_mang * NA

for (y in yrs) {
  mask_log <- (yod_mang == y) & (dur_mang <= 2) & (mag_mang >= mag_q75)
  bin      <- ifel(mask_log, 1, NA)
  n_true   <- try(global(bin, "sum", na.rm = TRUE)[1, 1], silent = TRUE)
  if (inherits(n_true, "try-error") || is.na(n_true) || n_true == 0) {
    rm(bin); next
  }
  
  cl  <- patches(bin, directions = conn, zeroAsNA = TRUE)
  fcl <- freq(cl)
  keep_ids <- if (!is.null(fcl) && nrow(fcl) > 0) {
    fcl$value[fcl$count >= min_patch_npix]
  } else integer(0)
  
  if (length(keep_ids) > 0) {
    kept <- subst(cl, from = keep_ids, to = rep(1, length(keep_ids)))
    kept <- ifel(kept == 1, 1, NA)
    
    ever_fil <- cover(ever_fil, kept)
    
    yod_layer <- classify(
      kept,
      rcl = matrix(c(1, 1, y,
                     NA, NA, NA),
                   ncol = 3, byrow = TRUE)
    )
    yod_fil <- cover(yod_fil, yod_layer)
    
    rm(kept, yod_layer)
  }
  
  rm(bin, cl, fcl, keep_ids)
}

writeRaster(
  ever_fil,
  filename = file.path(paths$out_dir, "rasters_filtered",
                       "ever_disturbed_filtered.tif"),
  overwrite = TRUE,
  gdal      = c("COMPRESS=LZW", "TILED=YES"),
  datatype  = "INT1U"
)

writeRaster(
  yod_fil,
  filename = file.path(paths$out_dir, "rasters_filtered",
                       "yod_filtered_earliest.tif"),
  overwrite = TRUE,
  gdal      = c("COMPRESS=LZW", "TILED=YES"),
  datatype  = "INT2S"
)

# -------------------------------------------------
# 8. Continuous time-since-disturbance (TSD, years)
# -------------------------------------------------
last_year <- global(yod_mang, "max", na.rm = TRUE)[1, 1]
tsd_years <- last_year - yod_mang

writeRaster(
  tsd_years,
  filename = file.path(paths$out_dir, "tsd_years.tif"),
  overwrite = TRUE,
  gdal      = c("COMPRESS=LZW", "TILED=YES"),
  datatype  = "FLT4S"
)
