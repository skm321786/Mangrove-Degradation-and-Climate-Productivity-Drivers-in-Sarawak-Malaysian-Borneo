# landtrendr_patch_metrics.R
# Annual LandTrendr disturbance patch metrics and time-since-disturbance classes
# within mangroves

rm(list = ls(all = TRUE)); gc()
options(scipen = 999)

library(terra)
library(dplyr)

terraOptions(memfrac = 0.8)

# -------------------------------------------------
# 1. Paths (edit for your repo/layout)
# -------------------------------------------------
paths <- list(
  shp_mangrove   = "Shp/Final/ManGSaFExt.shp",          # study-area mangrove polygon
  ras_mangrove   = "Data/MangroveExtent.tif",           # 0 = non-mangrove, 1 = mangrove
  ras_landtrendr = "Data/Degrdation/Degrdn_Mala-90-23.tif", # LandTrendr stack
  out_dir        = "Outputs"
)

dir.create(paths$out_dir, showWarnings = FALSE)

# -------------------------------------------------
# 2. Inputs and alignment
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
  stop(sprintf("Area drift is %.1f%% (>10%%) — check mask alignment.", drift_pct))
}

years <- sort(freq(yod_mang)[, "value"])
years <- years[years >= 1990 & years <= 2024]

# -------------------------------------------------
# 3. Helper: patch metrics for a given 1/NA mask
# -------------------------------------------------
patch_stats <- function(mask_1_na, total_area_km2, year, min_patch_npix = 1L, conn = 8L) {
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
# 4. Unfiltered patch metrics (all events)
# -------------------------------------------------
unf_list <- lapply(years, function(y) {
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
# 5. Filtered patch metrics (high-magnitude, short-duration)
#     mag ≥ Q75 within mangroves; dur ≤ 2; min patch size ≥ 3 pixels
# -------------------------------------------------
mag_q75 <- global(
  ifel(yod_mang >= 1990 & yod_mang <= 2024, mag_mang, NA),
  fun   = quantile,
  probs = 0.75,
  na.rm = TRUE
)[1, 1]

fil_list <- lapply(years, function(y) {
  mask_log <- (yod_mang == y) & (dur_mang <= 2) & (mag_mang >= mag_q75)
  mask_y   <- ifel(mask_log, 1, NA)
  patch_stats(mask_y, alig_area_km2, year = y, min_patch_npix = 3L)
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
# 6. Time-since-disturbance (TSD) classes
#    1: ≤3 yr, 2: 4–7 yr, 3: ≥8 yr
# -------------------------------------------------
last_year <- global(yod_mang, "max", na.rm = TRUE)[1, 1]
tsd_years <- last_year - yod_mang

rcl <- matrix(c(
  -Inf, 3, 1,
   3,   7, 2,
   7, Inf, 3
), ncol = 3, byrow = TRUE)

tsd_classes <- classify(tsd_years, rcl = rcl) |>
  mask(!is.na(yod_mang))

tsd_area <- expanse(tsd_classes, unit = "km", byValue = TRUE)
lab_map  <- c("1" = "≤3 yr", "2" = "4–7 yr", "3" = "≥8 yr")

tsd_df <- as_tibble(tsd_area) |>
  transmute(class = lab_map[as.character(value)],
            area_km2 = area) |>
  filter(!is.na(class)) |>
  mutate(area_pct = 100 * area_km2 / alig_area_km2) |>
  arrange(factor(class, levels = c("≤3 yr","4–7 yr","≥8 yr")))

write.csv(
  tsd_df,
  file.path(paths$out_dir, "tsd_class_areas.csv"),
  row.names = FALSE
)

writeRaster(
  tsd_classes,
  filename = file.path(paths$out_dir, "tsd_classes.tif"),
  overwrite = TRUE
)
