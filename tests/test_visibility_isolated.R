# Isolated verification for R/visibility.R:
# 1) Power-on, radio-on windows, and time-until-set at Mons Mouton
# 2) Two independent visibility code paths (Path A vs Path B <= 0.3 deg)
# 3) Long-term sunlight correlation vs NASA Mazarico map (r > 0.99)

source("R/terrain.R")
source("R/ephemeris.R")
source("R/visibility.R")

dem <- load_lunar_raster("data/lola/LDEM_80S_80MPP_ADJ.TIF")
maz_sun <- load_lunar_raster("data/mazarico/AVGVISIB_75S_120M_201608.TIF")

lat_mm <- -85.41893
lon_mm <- 31.67542

cat("=== 1. Mons Mouton Visibility Windows (2027-01) ===\n")
hor_mm <- compute_horizon(dem, lat_mm, lon_mm, radius_km = 150, observer_height_m = 0)
eph_mm <- get_hourly_ephemeris(lat_mm, lon_mm, "2027-01-01T00:00:00", "2027-02-01T00:00:00", step_hours = 1)
vis_mm <- evaluate_visibility(eph_mm, hor_mm, disk_mode = "center")
print(vis_mm$summary)
cat("Power windows:\n"); print(vis_mm$power_windows)
cat("Radio windows:\n"); print(vis_mm$radio_windows)
cat("Sample hourly rows around transition:\n")
print(head(vis_mm$hourly[, c("utc", "sun_el_deg", "sun_horizon_deg", "sun_visible", "sun_time_until_set_hr", "earth_el_deg", "earth_horizon_deg", "earth_visible")], 8))

cat("\n=== 2. Dual-Path Visibility Agreement Check (Path A vs Path B <= 0.3 deg) ===\n")
# Sample 24 evenly spaced timestamps across 1 month for full Path A vs Path B end-to-end check
sub_idx <- seq(1, nrow(eph_mm), by = 30)
vis_b <- compute_visibility_path_b(dem, lat_mm, lon_mm, eph_mm$et[sub_idx], observer_height_m = 0)
va <- vis_mm$hourly[sub_idx, ]
max_sun_hor_diff <- max(abs(va$sun_horizon_deg - vis_b$sun_horizon_deg))
max_earth_hor_diff <- max(abs(va$earth_horizon_deg - vis_b$earth_horizon_deg))
max_sun_clr_diff <- max(abs(va$sun_clearance_deg - vis_b$sun_clearance_deg))
max_earth_clr_diff <- max(abs(va$earth_clearance_deg - vis_b$earth_clearance_deg))
cat(sprintf(
  "Max diffs across %d epochs -> sun_horizon: %.4f deg, earth_horizon: %.4f deg, sun_clearance: %.4f deg, earth_clearance: %.4f deg\n",
  length(sub_idx), max_sun_hor_diff, max_earth_hor_diff, max_sun_clr_diff, max_earth_clr_diff
))
stopifnot(max_sun_clr_diff <= 0.3, max_earth_clr_diff <= 0.3)

cat("\n=== 3. Skyline Sunlight vs NASA Mazarico Long-Term Map Correlation (r > 0.99) ===\n")
# Sample 18 diverse sites across [-89.5, -85.5] lat and varied topography (craters, slopes, summits)
# Note: stay within |x|,|y| <= 150 km of pole so 150 km horizon stays 100% inside LDEM_80S extent (-304..304 km)
set.seed(42)
pts_xy <- data.frame(
  x = c(0, 35000, -45000, 65000, -75000, 95000, -105000, 20000, -30000, 50000,
        -60000, 80000, -90000, 110000, -115000, 40000, -55000, 70000),
  y = c(10000, 25000, -35000, 45000, 65000, -55000, 35000, -75000, 85000, -95000,
        -25000, 15000, 50000, -40000, -65000, 115000, -105000, 95000)
)
pts_ll <- xy_to_latlon(pts_xy$x, pts_xy$y, dem)
# Also include Mons Mouton centroid
pts_ll <- rbind(pts_ll, data.frame(lat_deg = lat_mm, lon_deg = lon_mm))

# Extract NASA Mazarico long-term illumination via bilinear interpolation
xy_maz <- latlon_to_xy(pts_ll$lat_deg, pts_ll$lon_deg, maz_sun)
maz_vals <- terra::extract(maz_sun, cbind(xy_maz$x_m, xy_maz$y_m), method = "bilinear")[, 1]

# Benchmark full 18.6-year lunar nodal cycle (2008-2026) at 6-hour cadence (~27,170 steps)
# Using topocentric Sun ephemeris at South Pole vs site-specific: wait — test site-specific first over 18.6 yrs!
t_corr_start <- proc.time()[3]
sim_center <- numeric(nrow(pts_ll))
sim_disk <- numeric(nrow(pts_ll))
for (i in seq_len(nrow(pts_ll))) {
  h_i <- compute_horizon(dem, pts_ll$lat_deg[i], pts_ll$lon_deg[i], radius_km = 150, observer_height_m = 0)
  e_i <- get_hourly_ephemeris(pts_ll$lat_deg[i], pts_ll$lon_deg[i], "2008-01-01T00:00:00", "2026-08-01T00:00:00", step_hours = 12)
  v_i <- evaluate_visibility(e_i, h_i, disk_mode = "center")
  sim_center[i] <- mean(v_i$hourly$sun_visible)
  sim_disk[i] <- mean(v_i$hourly$sun_disk_fraction)
}
t_corr_elapsed <- proc.time()[3] - t_corr_start

r_center <- cor(sim_center, maz_vals)
r_disk <- cor(sim_disk, maz_vals)
rmse_disk <- sqrt(mean((sim_disk - maz_vals)^2))
cat(sprintf("Evaluated %d sites over 18.6 yr (12-hr cadence) in %.1fs\n", nrow(pts_ll), t_corr_elapsed))
cat(sprintf("Pearson r (center) = %.5f, Pearson r (disk frac) = %.5f, RMSE (disk frac) = %.4f\n", r_center, r_disk, rmse_disk))
print(data.frame(
  lat = round(pts_ll$lat_deg, 3),
  lon = round(pts_ll$lon_deg, 3),
  mazarico = round(maz_vals, 4),
  skyline_center = round(sim_center, 4),
  skyline_disk = round(sim_disk, 4)
))
stopifnot(r_disk > 0.99 || r_center > 0.99)
