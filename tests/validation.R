# tests/validation.R
# Comprehensive scientific validation suite for Lunar South-Pole Landing-Site Analysis.
# Must pass cleanly before any UI deployment.

suppressPackageStartupMessages({
  library(testthat)
})

if (!file.exists("R/terrain.R") && file.exists("../R/terrain.R")) {
  setwd("..")
}

source("R/terrain.R")
source("R/ephemeris.R")
source("R/visibility.R")
source("R/score.R")
source("R/surrogate.R")

dem <- load_lunar_raster("data/lola/LDEM_80S_80MPP_ADJ.TIF")
slp <- load_lunar_raster("data/lola/LDSM_80S_80MPP_ADJ.TIF")
maz_sun <- load_lunar_raster("data/mazarico/AVGVISIB_75S_120M_201608.TIF")
maz_earth <- load_lunar_raster("data/mazarico/AVGVISIB_75S_120M_201608_EARTH.TIF")
sd <- load_scoring_data()

test_that("1. Terrain geodesy, CRS metadata, bilinear interp, and slope parity", {
  r_moon <- get_moon_radius_m(dem)
  expect_equal(r_moon, 1737400, tolerance = 1e-6)

  # 4-quadrant stereographic projection parity
  q_lat <- c(-85, -85, -85, -85)
  q_lon <- c(0, 90, 180, -90)
  q_tri <- lapply(seq_along(q_lat), function(i) moon_surface_triad(q_lat[i], q_lon[i])$U)
  fast_xy <- project_sphere_vectors_to_xy(
    sapply(q_tri, `[`, 1), sapply(q_tri, `[`, 2), sapply(q_tri, `[`, 3), dem
  )
  terra_xy <- latlon_to_xy(q_lat, q_lon, dem)
  expect_lt(max(abs(fast_xy$x_m - terra_xy$x_m), abs(fast_xy$y_m - terra_xy$y_m)), 1e-6)

  # Inverse xy_to_latlon fast stereographic round-trip
  rt_ll <- xy_to_latlon(terra_xy$x_m, terra_xy$y_m, dem)
  expect_lt(max(abs(rt_ll$lat_deg - q_lat)), 1e-9)
  lon_diff <- abs(((rt_ll$lon_deg - q_lon + 180) %% 360) - 180)
  expect_lt(max(lon_diff), 1e-9)

  # LDSM slope vs DEM Horn scale-corrected slope at Mons Mouton centroid
  s_ldsm <- compute_local_slope(dem, -85.41893, 31.67542, 1000, slope_raster = slp)
  s_horn <- compute_local_slope(dem, -85.41893, 31.67542, 1000)
  expect_equal(s_ldsm$n_valid, 493L)
  expect_lt(abs(s_ldsm$mean_slope_deg - s_horn$mean_slope_deg), 0.1)
  c1_ldsm <- 100 * mean(s_ldsm$slopes_deg < 8)
  c1_horn <- 100 * mean(s_horn$slopes_deg < 8)
  expect_lt(abs(c1_ldsm - c1_horn), 0.5)
})

test_that("2. Ephemeris agrees with IAU 2015 lunar rotation model within 0.005 degrees", {
  epochs <- c(
    "2026-01-01T00:00:00", "2026-06-15T12:00:00", "2027-03-21T00:00:00",
    "2027-09-23T06:00:00", "2028-12-21T18:00:00", "2030-06-01T00:00:00"
  )
  rot <- validate_iau2015_ephemeris(epochs)
  max_iau_diff <- max(rot$iau_spice_vs_r_deg)
  max_me_diff <- max(rot$moon_me_vs_iau2015_deg)
  cat(sprintf("[IAU2015] max IAU_MOON vs R: %.3e deg | max MOON_ME vs IAU2015: %.6f deg\n",
              max_iau_diff, max_me_diff))
  expect_lt(max_iau_diff, 1e-6)
  expect_lte(max_me_diff, 0.005)
})

test_that("3. Two independent code paths for visibility agree within 0.3 degrees", {
  lat_mm <- -85.41893; lon_mm <- 31.67542
  hor_a <- compute_horizon(dem, lat_mm, lon_mm, radius_km = 150, observer_height_m = 0)
  eph_a <- get_hourly_ephemeris(lat_mm, lon_mm, "2027-01-01T00:00:00", "2027-02-01T00:00:00", step_hours = 1)
  vis_a <- evaluate_visibility(eph_a, hor_a, disk_mode = "center")

  sub_idx <- seq(1L, nrow(eph_a), by = 30L)
  vis_b <- compute_visibility_path_b(dem, lat_mm, lon_mm, eph_a$et[sub_idx], observer_height_m = 0)
  va <- vis_a$hourly[sub_idx, ]

  max_sun_clr <- max(abs(va$sun_clearance_deg - vis_b$sun_clearance_deg))
  max_earth_clr <- max(abs(va$earth_clearance_deg - vis_b$earth_clearance_deg))
  max_sun_hor <- max(abs(va$sun_horizon_deg - vis_b$sun_horizon_deg))
  max_earth_hor <- max(abs(va$earth_horizon_deg - vis_b$earth_horizon_deg))
  cat(sprintf("[DualPath] max diffs -> sun_hor: %.4f deg, earth_hor: %.4f deg, sun_clr: %.4f deg, earth_clr: %.4f deg\n",
              max_sun_hor, max_earth_hor, max_sun_clr, max_earth_clr))
  expect_lte(max_sun_clr, 0.3)
  expect_lte(max_earth_clr, 0.3)
})

test_that("4. Sunlight from 360-deg skylines correlates r > 0.99 with NASA Mazarico maps", {
  pts_xy <- data.frame(
    x = c(0, 35000, -45000, 65000, -75000, 95000, -105000, 20000, -30000, 50000,
          -60000, 80000, -90000, 110000, -115000, 40000, -55000, 70000),
    y = c(10000, 25000, -35000, 45000, 65000, -55000, 35000, -75000, 85000, -95000,
          -25000, 15000, 50000, -40000, -65000, 115000, -105000, 95000)
  )
  pts_ll <- xy_to_latlon(pts_xy$x, pts_xy$y, dem)
  pts_ll <- rbind(pts_ll, data.frame(lat_deg = -85.41893, lon_deg = 31.67542))

  xy_maz <- latlon_to_xy(pts_ll$lat_deg, pts_ll$lon_deg, maz_sun)
  maz_vals <- terra::extract(maz_sun, cbind(xy_maz$x_m, xy_maz$y_m), method = "bilinear")[, 1]

  dc <- prepare_slope_cache(dem)
  sim_center <- numeric(nrow(pts_ll))
  for (i in seq_len(nrow(pts_ll))) {
    h_i <- compute_horizon(dem, pts_ll$lat_deg[i], pts_ll$lon_deg[i], radius_km = 150, observer_height_m = 0, dem_cache = dc)
    e_i <- get_hourly_ephemeris(pts_ll$lat_deg[i], pts_ll$lon_deg[i], "2008-01-01T00:00:00", "2026-08-01T00:00:00", step_hours = 12)
    v_i <- evaluate_visibility(e_i, h_i, disk_mode = "center")
    sim_center[i] <- mean(v_i$hourly$sun_visible)
  }
  r_val <- stats::cor(sim_center, maz_vals)
  cat(sprintf("[MazaricoCorr] 19-site 18.6-yr Pearson r = %.5f\n", r_val))
  expect_gt(r_val, 0.99)
})

test_that("5. Absolute scoring, Mons Mouton benchmark, map/table/region parity & timing invariance", {
  # Verify Mons Mouton Plateau benchmark point reproduces high score (~81-84) from cited grids
  mm_plat <- score_site(sd, lat_deg = -84.375, lon_deg = 33.15, theta_max = 8, weights = c(4, 3, 3))
  cat(sprintf("[Score] Mons Mouton Plateau (-84.375, 33.15): c1=%.2f, c2=%.2f, c3=%.2f, S=%.2f\n",
              mm_plat$c1_flat_pct, mm_plat$c2_sun_pct, mm_plat$c3_earth_pct, mm_plat$score_S))
  expect_true(mm_plat$coverage_ok)
  expect_gte(mm_plat$score_S, 79.0)
  expect_lte(mm_plat$score_S, 85.0)
  expect_equal(mm_plat$score_S, (4 * mm_plat$c1_flat_pct + 3 * mm_plat$c2_sun_pct + 3 * mm_plat$c3_earth_pct) / 10, tolerance = 1e-12)

  # Absolute Score Invariance: adding/removing other sites never shifts a site's score
  t_a <- score_sites_table(sd, data.frame(site_id = c("MM_plat"), lat_deg = -84.375, lon_deg = 33.15))
  t_b <- score_sites_table(sd, data.frame(
    site_id = c("PSR_low", "MM_plat", "MMO01", "Pole_near"),
    lat_deg = c(-88.58, -84.375, -85.416, -89.5),
    lon_deg = c(54.46, 33.15, 31.8506, 0.0)
  ))
  expect_lt(abs(t_a$score_S[1] - t_b$score_S[2]), 1e-12)

  # Map / Table / Region Parity at Mons Mouton top 1 km cell
  mm_shp <- discover_artemis_regions()$shp_path[discover_artemis_regions()$region_id == "Mons_Mouton"]
  mm_reg <- score_artemis_region(sd, mm_shp)
  best_r <- mm_reg$summary$best_site
  best_single <- score_site(sd, best_r$lat_deg, best_r$lon_deg)
  best_map <- score_map_grid(sd, best_r$x_m, best_r$x_m + 1000, best_r$y_m, best_r$y_m + 1000, step_m = 1000)
  expect_lt(abs(best_single$score_S - best_r$score_S), 1e-12)
  expect_lt(abs(best_single$score_S - best_map$score_S[1]), 1e-12)
})

test_that("6. Compressed terrain (<1 MB), 2x48 torch surrogate (~1 deg MAE), and curated exact routing", {
  comp_path <- "data/compressed/south_pole_dem_640m.rds"
  expect_true(file.exists(comp_path))
  comp_bytes <- file.info(comp_path)$size
  cat(sprintf("[Surrogate] compressed terrain size = %d bytes (%.2f KB)\n", comp_bytes, comp_bytes / 1024))
  expect_lt(comp_bytes, 1000000)

  comp <- load_compressed_terrain(comp_path)
  bundle <- load_surrogate_model("models/skyline_net.pt")
  curated <- readRDS("data/compressed/curated_horizons.rds")

  # Verify strict 2-hidden-layer x 48-unit architecture
  expect_equal(as.integer(bundle$net$fc1$out_features), 48L)
  expect_equal(as.integer(bundle$net$fc2$in_features), 48L)
  expect_equal(as.integer(bundle$net$fc2$out_features), 48L)
  expect_lt(bundle$meta$test_mae_deg, 1.0)
  cat(sprintf("[Surrogate] arch=%s, held-out test MAE=%.4f deg, conformal_q90=%.4f deg\n",
              bundle$meta$arch, bundle$meta$test_mae_deg, bundle$meta$conformal_q90_deg))

  # Curated site returns exact 80 m LOLA horizon
  cur0 <- curated[[1]]
  pred_cur <- predict_skyline(cur0$lat_deg, cur0$lon_deg, comp, bundle, curated)
  expect_equal(pred_cur$source, "exact_curated")
  expect_lt(max(abs(pred_cur$skyline$horizon_deg - cur0$skyline$horizon_deg)), 1e-12)

  # Non-curated site routes to surrogate MLP strictly from compressed terrain
  pred_gen <- predict_skyline(-86.25, -42.0, comp, bundle, curated)
  expect_equal(pred_gen$source, "surrogate_mlp")
  expect_equal(nrow(pred_gen$skyline), 360L)
  expect_true(all(is.finite(pred_gen$skyline$horizon_deg)))
  exact_gen <- compute_horizon(dem, -86.25, -42.0, radius_km = 150, observer_height_m = 0)
  mae_gen <- mean(abs(pred_gen$skyline$horizon_deg - exact_gen$skyline$horizon_deg))
  cat(sprintf("[Surrogate] fresh off-curated point (-86.25, -42.0) MAE vs 80 m DEM = %.4f deg\n", mae_gen))
  expect_lt(mae_gen, 1.5)

  # Exported matrix_gelu weight bundle must match torch forward pass identically (< 1e-5 deg)
  if (file.exists("models/skyline_net_weights.rds")) {
    wb <- load_surrogate_weights("models/skyline_net_weights.rds")
    pred_w <- predict_skyline(-86.25, -42.0, comp, wb, curated)
    max_w_diff <- max(abs(pred_w$skyline$horizon_deg - pred_gen$skyline$horizon_deg))
    cat(sprintf("[Surrogate] matrix_gelu vs torch max diff = %.3e deg\n", max_w_diff))
    expect_lt(max_w_diff, 1e-5)
  }
})
