# Isolated test for R/ephemeris.R
source("R/ephemeris.R")

cat("=== 1. IAU 2015 Lunar Rotation Model Agreement Check ===\n")
epochs <- c(
  "2026-01-01T00:00:00", "2026-06-15T12:00:00", "2027-03-21T00:00:00",
  "2027-09-23T06:00:00", "2028-12-21T18:00:00", "2030-06-01T00:00:00"
)
rot_res <- validate_iau2015_ephemeris(epochs)
print(rot_res)
cat(sprintf(
  "Max IAU_MOON (SPICE) vs Pure-R IAU2015 diff: %.6e deg\nMax MOON_ME (DE421) vs Pure-R IAU2015 diff: %.6f deg (mean %.6f deg)\n",
  max(rot_res$iau_spice_vs_r_deg),
  max(rot_res$moon_me_vs_iau2015_deg),
  mean(rot_res$moon_me_vs_iau2015_deg)
))

cat("\n=== 2. Hourly Ephemeris & Dual-Path Cross-Check at Mons Mouton ===\n")
t0 <- proc.time()[3]
eph_a <- get_hourly_ephemeris(
  lat_deg = -85.41893, lon_deg = 31.67542,
  start_utc = "2027-01-01T00:00:00", end_utc = "2027-01-30T23:00:00",
  step_hours = 1
)
t_eph <- proc.time()[3] - t0
eph_b <- get_ephemeris_alt_path(
  lat_deg = -85.41893, lon_deg = 31.67542,
  et_vec = eph_a$et
)

wrap_diff <- function(a, b) abs(((a - b + 180) %% 360) - 180)
max_sun_az <- max(wrap_diff(eph_a$sun_az_deg, eph_b$sun_az_deg))
max_sun_el <- max(abs(eph_a$sun_el_deg - eph_b$sun_el_deg))
max_earth_az <- max(wrap_diff(eph_a$earth_az_deg, eph_b$earth_az_deg))
max_earth_el <- max(abs(eph_a$earth_el_deg - eph_b$earth_el_deg))

cat(sprintf("Computed %d hourly points in %.3fs\n", nrow(eph_a), t_eph))
cat(sprintf("Path A vs Path B max diffs -> Sun az: %.3e deg, Sun el: %.3e deg, Earth az: %.3e deg, Earth el: %.3e deg\n",
            max_sun_az, max_sun_el, max_earth_az, max_earth_el))
print(head(eph_a[, c("utc", "sun_az_deg", "sun_el_deg", "sun_ang_radius_deg", "earth_az_deg", "earth_el_deg", "earth_ang_radius_deg")], 6))
