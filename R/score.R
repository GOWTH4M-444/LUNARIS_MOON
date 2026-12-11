# R/score.R
# Absolute landing-site scoring engine (c1 flat ground, c2 Sun visibility,
# c3 Earth visibility, composite S).
# Strictly decoupled from ephemeris.R and visibility.R: hour-by-hour timing
# must never influence site scoring or ranking.

#' Load cited LOLA and Mazarico rasters required for site scoring.
load_scoring_data <- function(lola_dem_path = "data/lola/LDEM_80S_80MPP_ADJ.TIF",
                              lola_slope_path = "data/lola/LDSM_80S_80MPP_ADJ.TIF",
                              mazarico_sun_path = "data/mazarico/AVGVISIB_75S_120M_201608.TIF",
                              mazarico_earth_path = "data/mazarico/AVGVISIB_75S_120M_201608_EARTH.TIF") {
  dem <- load_lunar_raster(lola_dem_path)
  slope <- if (!is.null(lola_slope_path) && file.exists(lola_slope_path)) load_lunar_raster(lola_slope_path) else NULL
  maz_sun <- load_lunar_raster(mazarico_sun_path)
  maz_earth <- load_lunar_raster(mazarico_earth_path)

  # Detect native unit scale of Mazarico grids (0..1 fraction vs 0..100 percent)
  sun_mm <- terra::minmax(maz_sun, compute = TRUE)
  sun_scale <- if (is.finite(sun_mm[2]) && sun_mm[2] <= 1.0001) 100.0 else 1.0
  earth_mm <- terra::minmax(maz_earth, compute = TRUE)
  earth_scale <- if (is.finite(earth_mm[2]) && earth_mm[2] <= 1.0001) 100.0 else 1.0

  list(
    dem = dem,
    slope = slope,
    maz_sun = maz_sun,
    maz_earth = maz_earth,
    sun_scale = sun_scale,
    earth_scale = earth_scale
  )
}

#' Bilinearly extract Sun (c2) and Earth (c3) visibility percentages [0, 100]
#' from Mazarico 120 m grids at exact lunar (lat_deg, lon_deg). Never snaps to nearest cell.
extract_mazarico_bilinear <- function(scoring_data, lat_deg, lon_deg) {
  xy_s <- latlon_to_xy(lat_deg, lon_deg, scoring_data$maz_sun)
  xy_e <- latlon_to_xy(lat_deg, lon_deg, scoring_data$maz_earth)

  c2_raw <- terra::extract(scoring_data$maz_sun, cbind(xy_s$x_m, xy_s$y_m), method = "bilinear")[, 1]
  c3_raw <- terra::extract(scoring_data$maz_earth, cbind(xy_e$x_m, xy_e$y_m), method = "bilinear")[, 1]

  list(
    c2_sun_pct = pmin(pmax(c2_raw * scoring_data$sun_scale, 0), 100),
    c3_earth_pct = pmin(pmax(c3_raw * scoring_data$earth_scale, 0), 100)
  )
}

#' Compute absolute landing-site score S in [0, 100] for a single coordinate.
#' Independent of any comparison sites or timing windows.
score_site <- function(scoring_data,
                       lat_deg,
                       lon_deg,
                       theta_max = 8,
                       weights = c(4, 3, 3),
                       radius_m = 1000,
                       slope_cache = NULL,
                       precomputed_vis = NULL,
                       precomputed_elev = NULL) {
  stopifnot(length(lat_deg) == 1, length(lon_deg) == 1, length(weights) == 3)
  if (any(!is.finite(weights)) || any(weights < 0) || sum(weights) <= 0) {
    stop("weights must be 3 non-negative numbers with positive sum.")
  }

  slp <- compute_local_slope(
    dem = scoring_data$dem,
    lat_deg = lat_deg,
    lon_deg = lon_deg,
    radius_m = radius_m,
    slope_raster = scoring_data$slope,
    slope_cache = slope_cache
  )
  c1 <- if (slp$n_valid > 0) 100.0 * sum(slp$slopes_deg < theta_max) / slp$n_valid else NA_real_

  if (!is.null(precomputed_vis)) {
    c2 <- precomputed_vis$c2_sun_pct
    c3 <- precomputed_vis$c3_earth_pct
  } else {
    vis <- extract_mazarico_bilinear(scoring_data, lat_deg, lon_deg)
    c2 <- vis$c2_sun_pct[1]
    c3 <- vis$c3_earth_pct[1]
  }

  w1 <- weights[1]; w2 <- weights[2]; w3 <- weights[3]
  s_val <- if (all(is.finite(c(c1, c2, c3)))) {
    (w1 * c1 + w2 * c2 + w3 * c3) / (w1 + w2 + w3)
  } else {
    NA_real_
  }

  elev_m <- if (!is.null(precomputed_elev)) {
    precomputed_elev
  } else {
    terra::extract(scoring_data$dem, matrix(c(slp$x_m, slp$y_m), ncol = 2), method = "bilinear")[1, 1]
  }

  data.frame(
    lat_deg = lat_deg,
    lon_deg = normalize_lon_180(lon_deg),
    x_m = slp$x_m,
    y_m = slp$y_m,
    elev_m = elev_m,
    c1_flat_pct = c1,
    c2_sun_pct = c2,
    c3_earth_pct = c3,
    score_S = s_val,
    theta_max_deg = theta_max,
    w1 = w1, w2 = w2, w3 = w3,
    n_slope_pixels = slp$n_valid,
    n_slope_na = slp$n_na,
    mean_slope_deg = slp$mean_slope_deg,
    median_slope_deg = slp$median_slope_deg,
    slope_source = slp$source,
    coverage_ok = is.finite(s_val) && slp$n_valid >= 400 && slp$n_na == 0,
    stringsAsFactors = FALSE
  )
}

#' Score a data.frame of candidate sites identically via score_site() (no cross-site normalization).
score_sites_table <- function(scoring_data,
                              sites_df,
                              theta_max = 8,
                              weights = c(4, 3, 3),
                              radius_m = 1000) {
  stopifnot("lat_deg" %in% names(sites_df), "lon_deg" %in% names(sites_df))
  if (nrow(sites_df) == 0) {
    return(data.frame())
  }

  # Pre-crop rasters once to the batch bounding box (+ buffer) and cache slope matrix for fast bit-identical lookups
  work_data <- scoring_data
  slp_cache <- NULL
  vis_batch <- NULL
  elev_batch <- NULL
  if (nrow(sites_df) >= 4) {
    crop_to_sites <- function(r, pad_m) {
      xy <- latlon_to_xy(sites_df$lat_deg, sites_df$lon_deg, r)
      req <- terra::ext(min(xy$x_m) - pad_m, max(xy$x_m) + pad_m, min(xy$y_m) - pad_m, max(xy$y_m) + pad_m)
      ix <- terra::intersect(req, terra::ext(r))
      if (is.null(ix)) r else terra::crop(r, ix)
    }
    pad_lola <- radius_m * 1.2 + 500
    pad_maz <- 1000
    work_data$dem <- crop_to_sites(scoring_data$dem, pad_lola)
    if (!is.null(scoring_data$slope)) {
      work_data$slope <- crop_to_sites(scoring_data$slope, pad_lola)
      slp_cache <- prepare_slope_cache(work_data$slope)
    }
    work_data$maz_sun <- crop_to_sites(scoring_data$maz_sun, pad_maz)
    work_data$maz_earth <- crop_to_sites(scoring_data$maz_earth, pad_maz)
    vis_batch <- extract_mazarico_bilinear(work_data, sites_df$lat_deg, sites_df$lon_deg)
    xy_dem <- latlon_to_xy(sites_df$lat_deg, sites_df$lon_deg, work_data$dem)
    elev_batch <- terra::extract(work_data$dem, cbind(xy_dem$x_m, xy_dem$y_m), method = "bilinear")[, 1]
  }

  rows <- lapply(seq_len(nrow(sites_df)), function(i) {
    v_i <- if (!is.null(vis_batch)) {
      list(c2_sun_pct = vis_batch$c2_sun_pct[i], c3_earth_pct = vis_batch$c3_earth_pct[i])
    } else NULL
    e_i <- if (!is.null(elev_batch)) elev_batch[i] else NULL
    r <- score_site(
      scoring_data = work_data,
      lat_deg = sites_df$lat_deg[i],
      lon_deg = sites_df$lon_deg[i],
      theta_max = theta_max,
      weights = weights,
      radius_m = radius_m,
      slope_cache = slp_cache,
      precomputed_vis = v_i,
      precomputed_elev = e_i
    )
    if ("site_id" %in% names(sites_df)) {
      r$site_id <- sites_df$site_id[i]
    }
    if ("region" %in% names(sites_df)) {
      r$region <- sites_df$region[i]
    }
    r
  })
  do.call(rbind, rows)
}

#' Site-local sensitivity sweep of c1 and S across slope thresholds (strictly single-site).
score_site_sensitivity <- function(scoring_data,
                                   lat_deg,
                                   lon_deg,
                                   theta_grid = c(4, 6, 8, 10, 12, 15),
                                   weights = c(4, 3, 3),
                                   radius_m = 1000) {
  slp <- compute_local_slope(
    dem = scoring_data$dem, lat_deg = lat_deg, lon_deg = lon_deg,
    radius_m = radius_m, slope_raster = scoring_data$slope
  )
  vis <- extract_mazarico_bilinear(scoring_data, lat_deg, lon_deg)
  c2 <- vis$c2_sun_pct[1]
  c3 <- vis$c3_earth_pct[1]
  w1 <- weights[1]; w2 <- weights[2]; w3 <- weights[3]

  c1_vec <- vapply(theta_grid, function(th) {
    100.0 * sum(slp$slopes_deg < th) / slp$n_valid
  }, numeric(1))
  s_vec <- (w1 * c1_vec + w2 * c2 + w3 * c3) / (w1 + w2 + w3)

  data.frame(
    theta_max_deg = theta_grid,
    c1_flat_pct = c1_vec,
    c2_sun_pct = rep(c2, length(theta_grid)),
    c3_earth_pct = rep(c3, length(theta_grid)),
    score_S = s_vec,
    stringsAsFactors = FALSE
  )
}

#' Discover downloaded USGS Artemis III candidate region 1 km grid shapefiles.
discover_artemis_regions <- function(usgs_dir = "data/usgs") {
  shps <- list.files(usgs_dir, pattern = "1km.*\\.shp$", recursive = TRUE, full.names = TRUE)
  if (length(shps) == 0) {
    return(data.frame(region = character(0), region_id = character(0), shp_path = character(0), stringsAsFactors = FALSE))
  }
  reg_names <- sub("_PolarLGRS.*$|_LGRS.*$", "", basename(shps))
  data.frame(
    region = gsub("_", " ", reg_names),
    region_id = reg_names,
    shp_path = shps,
    stringsAsFactors = FALSE
  )
}

#' Evaluate identical absolute scores across every 1 km grid centroid of a USGS Artemis III region.
score_artemis_region <- function(scoring_data,
                                 region_shp_path,
                                 theta_max = 8,
                                 weights = c(4, 3, 3),
                                 radius_m = 1000) {
  v <- terra::vect(region_shp_path)
  cent <- terra::centroids(v)
  ll <- terra::crds(terra::project(cent, get_moon_geog_crs(scoring_data$dem)))
  df_in <- data.frame(
    site_id = if ("LGRS_ACC" %in% names(v)) as.character(v$LGRS_ACC) else as.character(seq_len(nrow(v))),
    lat_deg = ll[, 2],
    lon_deg = ll[, 1],
    stringsAsFactors = FALSE
  )
  scored <- score_sites_table(scoring_data, df_in, theta_max = theta_max, weights = weights, radius_m = radius_m)

  valid_s <- scored$score_S[is.finite(scored$score_S)]
  best_idx <- which.max(scored$score_S)
  list(
    cells = scored,
    summary = list(
      n_cells = nrow(scored),
      mean_S = mean(valid_s),
      median_S = stats::median(valid_s),
      p90_S = as.numeric(stats::quantile(valid_s, 0.90)),
      max_S = scored$score_S[best_idx],
      best_site = scored[best_idx, , drop = FALSE]
    )
  )
}

#' Score a regular map grid over projected bounds using the exact same score_site() engine.
score_map_grid <- function(scoring_data,
                           xmin, xmax, ymin, ymax,
                           step_m = 1000,
                           theta_max = 8,
                           weights = c(4, 3, 3),
                           radius_m = 1000) {
  xs <- seq(xmin, xmax, by = step_m)
  ys <- seq(ymin, ymax, by = step_m)
  grd <- expand.grid(x_m = xs, y_m = ys)
  ll <- xy_to_latlon(grd$x_m, grd$y_m, scoring_data$dem)
  sites_df <- data.frame(
    site_id = sprintf("grid_%d_%d", round(grd$x_m), round(grd$y_m)),
    lat_deg = ll$lat_deg,
    lon_deg = ll$lon_deg,
    stringsAsFactors = FALSE
  )
  score_sites_table(scoring_data, sites_df, theta_max = theta_max, weights = weights, radius_m = radius_m)
}
