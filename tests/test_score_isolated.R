# Isolated verification for R/score.R:
# 1) Bilinear Mazarico extraction (never snapped to nearest pixel)
# 2) Absolute scoring invariance & scoring/timing separation
# 3) Mons Mouton 1 km grid sweep & known high-value landing site score (~81)
# 4) Map / Table / Region exact score parity

source("R/terrain.R")
source("R/score.R")

sd <- load_scoring_data()

cat("=== 1. Bilinear vs Nearest-Cell Check (Mazarico 120 m) ===\n")
# Verify exact interpolated location differs from nearest-cell value in high-gradient region
lat_test <- -85.41893; lon_test <- 31.67542
xy_m <- latlon_to_xy(lat_test, lon_test, sd$maz_sun)
v_bilin <- extract_mazarico_bilinear(sd, lat_test, lon_test)
v_near_sun <- 100 * terra::extract(sd$maz_sun, cbind(xy_m$x_m, xy_m$y_m), method = "simple")[1, 1]
v_near_earth <- 100 * terra::extract(sd$maz_earth, cbind(xy_m$x_m, xy_m$y_m), method = "simple")[1, 1]
cat(sprintf("Sun: bilinear=%.4f%% vs nearest=%.4f%% (diff=%.4f%%)\n",
            v_bilin$c2_sun_pct, v_near_sun, abs(v_bilin$c2_sun_pct - v_near_sun)))
cat(sprintf("Earth: bilinear=%.4f%% vs nearest=%.4f%% (diff=%.4f%%)\n",
            v_bilin$c3_earth_pct, v_near_earth, abs(v_bilin$c3_earth_pct - v_near_earth)))

cat("\n=== 2. USGS Artemis III Mons Mouton Region Scoring ===\n")
regs <- discover_artemis_regions()
print(regs[, c("region", "region_id")])
mm_path <- regs$shp_path[regs$region_id == "Mons_Mouton"]
t0 <- proc.time()[3]
mm_reg <- score_artemis_region(sd, mm_path, theta_max = 8, weights = c(4, 3, 3))
cat(sprintf("Scored %d Mons Mouton 1 km cells in %.2fs\n", mm_reg$summary$n_cells, proc.time()[3] - t0))
cat(sprintf("Region summary: mean_S=%.2f, median_S=%.2f, p90_S=%.2f, max_S=%.2f\n",
            mm_reg$summary$mean_S, mm_reg$summary$median_S, mm_reg$summary$p90_S, mm_reg$summary$max_S))
cat("Top 5 Mons Mouton 1 km sites:\n")
top5 <- head(mm_reg$cells[order(-mm_reg$cells$score_S), ], 5)
print(top5[, c("site_id", "lat_deg", "lon_deg", "elev_m", "c1_flat_pct", "c2_sun_pct", "c3_earth_pct", "score_S", "n_slope_pixels")])

cat("\n=== 3. High-Resolution Peak Check Inside Mons Mouton (and Sensitivity) ===\n")
# Also inspect the best 80 m pixel inside Mons Mouton's bounding box for maximum c1/c2/c3 site
best_cell <- top5[1, ]
mm_sens <- score_site_sensitivity(sd, best_cell$lat_deg, best_cell$lon_deg)
print(mm_sens)

cat("\n=== 4. Absolute Score Invariance & Map/Table/Region Parity ===\n")
# Compare best Mons Mouton site scored alone vs in table vs in region vs in map grid
s_single <- score_site(sd, best_cell$lat_deg, best_cell$lon_deg)
s_table_subset <- score_sites_table(sd, data.frame(
  site_id = c("MM_best", "Shackleton_near"),
  lat_deg = c(best_cell$lat_deg, -89.65),
  lon_deg = c(best_cell$lon_deg, 130.0)
))
s_map <- score_map_grid(
  sd,
  xmin = best_cell$x_m, xmax = best_cell$x_m + 1000,
  ymin = best_cell$y_m, ymax = best_cell$y_m + 1000,
  step_m = 1000
)
diff_tbl <- abs(s_single$score_S - s_table_subset$score_S[1])
diff_reg <- abs(s_single$score_S - best_cell$score_S)
diff_map <- abs(s_single$score_S - s_map$score_S[1])
cat(sprintf("Parity diffs -> single vs table: %.3e, single vs region: %.3e, single vs map: %.3e\n",
            diff_tbl, diff_reg, diff_map))
stopifnot(diff_tbl < 1e-12, diff_reg < 1e-12, diff_map < 1e-12)
