# Isolated build, benchmark, and evaluation test for R/surrogate.R
source("R/terrain.R")
source("R/score.R")
source("R/surrogate.R")

cat("=== 1. Building < 1 MB Compressed Terrain ===\n")
comp_info <- build_compressed_terrain()
cat(sprintf("Built %s: %d bytes (%.2f KB, %.3f MB), grid %dx%d at %.0fx%.0f m\n",
            comp_info$path, comp_info$bytes, comp_info$bytes / 1024, comp_info$bytes / 1e6,
            comp_info$nrow, comp_info$ncol, comp_info$res_m[1], comp_info$res_m[2]))
stopifnot(comp_info$bytes < 1000000)

cat("\n=== 2. Curated Rim/Summit Exact Horizons ===\n")
cur_path <- "data/compressed/curated_horizons.rds"
if (file.exists(cur_path)) {
  curated_rec <- readRDS(cur_path)
  curated_df <- do.call(rbind, lapply(curated_rec, function(r) {
    data.frame(site_id = r$site_id, category = r$category, lat_deg = r$lat_deg, lon_deg = r$lon_deg, stringsAsFactors = FALSE)
  }))
  cat(sprintf("Loaded existing %d curated exact horizons (%d bytes)\n", length(curated_rec), file.info(cur_path)$size))
} else {
  sd <- load_scoring_data()
  regs <- discover_artemis_regions()
  curated_rows <- list()
  for (i in seq_len(nrow(regs))) {
    reg_res <- score_artemis_region(sd, regs$shp_path[i])
    b <- reg_res$summary$best_site
    curated_rows[[i]] <- data.frame(
      site_id = paste0(regs$region_id[i], "_Top"),
      category = paste0("Artemis III ", regs$region[i]),
      lat_deg = b$lat_deg,
      lon_deg = b$lon_deg,
      stringsAsFactors = FALSE
    )
  }
  shack_crop <- terra::crop(sd$dem, terra::ext(-30000, 30000, -30000, 30000))
  shack_max_idx <- which.max(terra::values(shack_crop))
  shack_xy <- terra::xyFromCell(shack_crop, shack_max_idx)
  shack_ll <- xy_to_latlon(shack_xy[1], shack_xy[2], sd$dem)
  curated_rows[[length(curated_rows) + 1L]] <- data.frame(
    site_id = "Shackleton_Rim_Peak",
    category = "Lunar South Pole Rim Peak (LOLA max within 30 km)",
    lat_deg = shack_ll$lat_deg,
    lon_deg = shack_ll$lon_deg,
    stringsAsFactors = FALSE
  )
  curated_rows[[length(curated_rows) + 1L]] <- data.frame(
    site_id = "Mons_Mouton_MMO01",
    category = "Mons Mouton Reference Site MMO01",
    lat_deg = -85.4160,
    lon_deg = 31.8506,
    stringsAsFactors = FALSE
  )
  curated_rows[[length(curated_rows) + 1L]] <- data.frame(
    site_id = "Mons_Mouton_Plateau_High",
    category = "Mons Mouton Flat Plateau (~83.85)",
    lat_deg = -84.3750,
    lon_deg = 33.1500,
    stringsAsFactors = FALSE
  )
  curated_df <- do.call(rbind, curated_rows)
  print(curated_df)
  curated_rec <- build_curated_horizons(curated_sites_df = curated_df, out_path = cur_path)
  cat(sprintf("Saved %d curated exact horizons (%d bytes)\n", length(curated_rec), file.info(cur_path)$size))
}

cat("\n=== 3. Spatially Blocked 80 m Skyline Dataset ===\n")
ds_cache <- "C:/Users/KOUSHAL/.gemini/antigravity/brain/f9795d36-b9cb-4057-b7a2-0df541c2a81e/scratch/surrogate_ds.rds"
if (file.exists(ds_cache)) {
  ds <- readRDS(ds_cache)
  cat(sprintf("Loaded cached %d sites (%d train, %d val, %d test)\n",
              nrow(ds$sites), sum(ds$sites$split == "train"), sum(ds$sites$split == "val"), sum(ds$sites$split == "test")))
} else {
  t0 <- proc.time()[3]
  ds <- generate_surrogate_dataset(n_per_block = 12L, seed = 2026L)
  saveRDS(ds, ds_cache)
  cat(sprintf("Generated %d sites (%d train, %d val, %d test) in %.1fs\n",
              nrow(ds$sites), sum(ds$sites$split == "train"), sum(ds$sites$split == "val"), sum(ds$sites$split == "test"),
              proc.time()[3] - t0))
}

cat("\n=== 4. Benchmarking 2x48 Torch Architectures (Ray-Conditioned vs 360-Output) ===\n")
bench <- train_and_benchmark_surrogate(ds, model_out_path = "models/skyline_net.pt")
cat("Ray-Conditioned 2x48 MLP metrics:\n"); print(unlist(bench$ray_metrics))
cat("Direct 360-Output 2x48 MLP metrics:\n"); print(unlist(bench$direct360_metrics))
cat(sprintf("Selected winner: %s | Model file bytes: %d\n",
            bench$winner, file.info("models/skyline_net.pt")$size))

cat("\n=== 5. Testing Hybrid Dispatcher (Curated Exact vs Surrogate General) ===\n")
comp <- load_compressed_terrain()
bundle <- load_surrogate_model()
p_cur <- predict_skyline(curated_df$lat_deg[1], curated_df$lon_deg[1], comp, bundle, curated_rec)
p_gen <- predict_skyline(bench$test_sites$lat_deg[1], bench$test_sites$lon_deg[1], comp, bundle, curated_rec)
gen_mae <- mean(abs(p_gen$skyline$horizon_deg - bench$test_truth[1, ]))
cat(sprintf("Curated query -> source=%s, matched=%s, q90=%.3f deg\n",
            p_cur$source, p_cur$matched_site_id, p_cur$skyline$uncertainty_q90_deg[1]))
cat(sprintf("General held-out query -> source=%s, arch=%s, q90=%.3f deg, actual MAE=%.3f deg\n",
            p_gen$source, p_gen$arch, p_gen$conformal_q90_deg, gen_mae))
