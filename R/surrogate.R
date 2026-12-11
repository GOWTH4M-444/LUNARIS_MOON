# R/surrogate.R
# Compressed south-pole terrain builder (< 1 MB), 2-hidden-layer x 48-unit
# torch MLP skyline surrogate, spatial-block evaluation, conformal bounds,
# and curated rim/summit exact-horizon dispatcher.

ensure_torch <- function() {
  if (!requireNamespace("torch", quietly = TRUE)) {
    stop("Package 'torch' is required for neural surrogate training or .pt loading.")
  }
  if (!("package:torch" %in% search())) {
    suppressPackageStartupMessages(attachNamespace("torch"))
  }
  invisible(TRUE)
}

#' Build lossless spatial-delta int16 compressed south-pole DEM strictly under 1 MB.
build_compressed_terrain <- function(dem_path = "data/lola/LDEM_80S_80MPP_ADJ.TIF",
                                     out_path = "data/compressed/south_pole_dem_640m.rds",
                                     fact = 8L) {
  dem <- load_lunar_raster(dem_path)
  agg <- terra::aggregate(dem, fact = as.integer(fact), fun = "mean")
  m <- matrix(
    as.integer(round(terra::as.matrix(agg, wide = TRUE))),
    nrow = nrow(agg), ncol = ncol(agg)
  )
  # Lossless column-wise first difference (reconstructed via cumulative sum)
  d <- m
  d[, -1L] <- m[, -1L, drop = FALSE] - m[, -ncol(m), drop = FALSE]

  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  payload <- list(
    delta_mat = d,
    ext = as.vector(terra::ext(agg)),
    res = terra::res(agg),
    crs_wkt = terra::crs(agg),
    proj_str = terra::crs(agg, proj = TRUE),
    moon_radius_m = get_moon_radius_m(agg),
    stere = get_stereographic_params(agg),
    fact = as.integer(fact)
  )
  saveRDS(payload, out_path, compress = "xz")
  sz <- file.info(out_path)$size
  if (!is.finite(sz) || sz >= 1000000) {
    stop(sprintf("Compressed terrain file exceeds 1 MB limit (%s bytes).", sz))
  }
  list(path = out_path, bytes = sz, nrow = nrow(agg), ncol = ncol(agg), res_m = terra::res(agg))
}

#' Load the < 1 MB compressed terrain file into memory (no dependency on raw 80 m DEM).
load_compressed_terrain <- function(path = "data/compressed/south_pole_dem_640m.rds") {
  if (!file.exists(path)) {
    stop("Compressed terrain file not found: ", path)
  }
  p <- readRDS(path)
  mat <- p$delta_mat
  for (j in 2:ncol(mat)) {
    mat[, j] <- mat[, j - 1L] + mat[, j]
  }
  storage.mode(mat) <- "double"
  list(
    mat = mat,
    ext = p$ext,
    res = p$res,
    crs_wkt = p$crs_wkt,
    proj_str = p$proj_str,
    moon_radius_m = p$moon_radius_m,
    stere = p$stere,
    bytes = file.info(path)$size
  )
}

#' Project (lat_deg, lon_deg) to XY using only compressed terrain stereographic metadata.
comp_latlon_to_xy <- function(lat_deg, lon_deg, comp) {
  p <- comp$stere
  phi <- lat_deg * pi / 180
  lam <- lon_deg * pi / 180
  rho <- 2 * p$moon_radius_m * p$k_0 * cos(phi) / (1 - sin(phi))
  list(x_m = rho * sin(lam), y_m = rho * cos(lam))
}

#' Project XY to (lat_deg, lon_deg) using only compressed terrain stereographic metadata.
comp_xy_to_latlon <- function(x_m, y_m, comp) {
  p <- comp$stere
  rho <- sqrt(x_m^2 + y_m^2)
  c_ang <- 2 * atan2(rho, 2 * p$moon_radius_m * p$k_0)
  lat_rad <- ifelse(rho == 0, -pi / 2, asin(-cos(c_ang)))
  lon_rad <- ifelse(rho == 0, 0, atan2(x_m, y_m))
  data.frame(lat_deg = lat_rad * 180 / pi, lon_deg = lon_rad * 180 / pi)
}

#' Extract 360 x D_ray directional/multi-scale features strictly from the < 1 MB compressed terrain.
extract_ray_features <- function(comp, lat_deg, lon_deg, radius_km = 150, observer_height_m = 0) {
  p <- comp$stere
  r_moon <- comp$moon_radius_m
  xy0 <- comp_latlon_to_xy(lat_deg, lon_deg, comp)
  x0 <- xy0$x_m[1]; y0 <- xy0$y_m[1]
  z0 <- bilinear_matrix_interp(comp$mat, comp$ext, comp$res, x0, y0)[1]
  if (!is.finite(z0)) {
    stop("Query point falls outside compressed terrain coverage.")
  }
  r0 <- r_moon + z0 + observer_height_m

  n_az <- 360L
  az_deg <- seq(0, 359, by = 1)
  az_rad <- az_deg * pi / 180
  step_m <- 320 # half of 640 m compressed grid spacing for smooth ray integration
  s_m <- seq(step_m, radius_km * 1000, by = step_m)
  psi <- s_m / r_moon

  tri <- moon_surface_triad(lat_deg, lon_deg)
  dir_x <- cos(az_rad) * tri$N[1] + sin(az_rad) * tri$E[1]
  dir_y <- cos(az_rad) * tri$N[2] + sin(az_rad) * tri$E[2]
  dir_z <- cos(az_rad) * tri$N[3] + sin(az_rad) * tri$E[3]

  cos_psi <- cos(psi); sin_psi <- sin(psi)
  ux <- tcrossprod(rep(tri$U[1], n_az), cos_psi) + tcrossprod(dir_x, sin_psi)
  uy <- tcrossprod(rep(tri$U[2], n_az), cos_psi) + tcrossprod(dir_y, sin_psi)
  uz <- tcrossprod(rep(tri$U[3], n_az), cos_psi) + tcrossprod(dir_z, sin_psi)

  scale_r <- 2 * r_moon * p$k_0 / (1 - uz)
  x_vec <- as.numeric(scale_r * uy)
  y_vec <- as.numeric(scale_r * ux)

  z_vec <- bilinear_matrix_interp(comp$mat, comp$ext, comp$res, x_vec, y_vec)
  z_mat <- matrix(z_vec, nrow = n_az, ncol = length(s_m))
  r_mat <- r_moon + z_mat
  cos_mat <- matrix(cos_psi, nrow = n_az, ncol = length(s_m), byrow = TRUE)
  sin_mat <- matrix(sin_psi, nrow = n_az, ncol = length(s_m), byrow = TRUE)
  el_mat <- atan2(r_mat * cos_mat - r0, r_mat * sin_mat) * 180 / pi

  safe_row_max <- function(mat, fallback = 0.0) {
    v <- apply(mat, 1, function(r) {
      ok <- r[is.finite(r)]
      if (length(ok) == 0L) NA_real_ else max(ok)
    })
    bad <- !is.finite(v)
    if (any(bad)) v[bad] <- if (length(fallback) == 1L) fallback else fallback[bad]
    v
  }

  # Overall compressed horizon per ray & neighbor smoothing/envelopes
  h_comp <- safe_row_max(el_mat, fallback = 0.0)
  idx_shift <- function(v, k) v[((seq_along(v) - 1L + k) %% length(v)) + 1L]
  h_p1 <- idx_shift(h_comp, 1L)
  h_m1 <- idx_shift(h_comp, -1L)
  h_p2 <- idx_shift(h_comp, 2L)
  h_m2 <- idx_shift(h_comp, -2L)
  h_nbr_max <- pmax(h_m2, h_m1, h_comp, h_p1, h_p2)
  h_nbr_min <- pmin(h_m2, h_m1, h_comp, h_p1, h_p2)

  # 10 logarithmic radial distance band horizon maxima
  band_edges <- c(0, 1000, 2200, 4500, 9000, 18000, 32000, 55000, 85000, 120000, 150001)
  band_feats <- matrix(0, nrow = n_az, ncol = length(band_edges) - 1L)
  for (b in seq_len(length(band_edges) - 1L)) {
    cols_b <- which(s_m > band_edges[b] & s_m <= band_edges[b + 1L])
    band_feats[, b] <- safe_row_max(el_mat[, cols_b, drop = FALSE], fallback = h_comp)
  }

  # Near-field local compressed slope & curvature cues along ray (steps 1, 2, 4 -> 320m, 640m, 1280m)
  clean_num <- function(x) ifelse(is.finite(x), x, 0.0)
  slope_320 <- clean_num((z_mat[, 1] - z0) / 320.0)
  slope_640 <- clean_num((z_mat[, 2] - z0) / 640.0)
  slope_1280 <- clean_num((z_mat[, 4] - z0) / 1280.0)
  z_near_ring <- z_mat[, 1:6] # up to ~1.9 km
  rel_sd <- stats::sd(as.numeric(z_near_ring), na.rm = TRUE)
  curv_val <- mean(as.numeric(z_mat[, 2]), na.rm = TRUE) - z0
  local_relief_sd <- rep(clean_num(rel_sd), n_az)
  local_curv <- rep(clean_num(curv_val), n_az)

  feats <- cbind(
    h_comp = h_comp,
    h_p1 = h_p1,
    h_m1 = h_m1,
    h_nbr_max = h_nbr_max,
    h_nbr_min = h_nbr_min,
    band_feats,
    slope_320 = slope_320,
    slope_640 = slope_640,
    slope_1280 = slope_1280,
    local_relief_sd = local_relief_sd,
    local_curv = local_curv,
    z0_km = rep(z0 / 1000.0, n_az),
    x_norm = rep(x0 / 150000.0, n_az),
    y_norm = rep(y0 / 150000.0, n_az),
    sin_az = sin(az_rad),
    cos_az = cos(az_rad)
  )
  colnames(feats) <- c(
    "h_comp", "h_p1", "h_m1", "h_nbr_max", "h_nbr_min",
    paste0("band_", seq_len(ncol(band_feats))),
    "slope_320", "slope_640", "slope_1280", "local_relief_sd", "local_curv",
    "z0_km", "x_norm", "y_norm", "sin_az", "cos_az"
  )
  feats
}

#' Summarize compressed ray features into a single fixed-length vector for the 360-output MLP.
summarize_site_features <- function(ray_feats) {
  # Group 360 rays into 36 sectors of 10 degrees each across near/mid/far shells + overall
  sec_id <- rep(1:36, each = 10)
  h_sec <- tapply(ray_feats[, "h_comp"], sec_id, max)
  near_sec <- tapply(pmax(ray_feats[, "band_1"], ray_feats[, "band_2"], ray_feats[, "band_3"]), sec_id, max)
  mid_sec <- tapply(pmax(ray_feats[, "band_4"], ray_feats[, "band_5"], ray_feats[, "band_6"]), sec_id, max)
  far_sec <- tapply(pmax(ray_feats[, "band_7"], ray_feats[, "band_8"], ray_feats[, "band_9"], ray_feats[, "band_10"]), sec_id, max)
  c(
    as.numeric(h_sec),
    as.numeric(near_sec),
    as.numeric(mid_sec),
    as.numeric(far_sec),
    mean(ray_feats[, "h_comp"]),
    ray_feats[1, c("local_relief_sd", "local_curv", "z0_km", "x_norm", "y_norm")]
  )
}

#' 2-hidden-layer x 48-unit Ray-Conditioned MLP (in_dim -> 48 -> 48 -> 1).
skyline_ray_mlp <- function(in_dim) {
  ensure_torch()
  cls <- torch::nn_module(
    "SkylineRayMLP",
    initialize = function(d_in) {
      self$fc1 <- torch::nn_linear(d_in, 48)
      self$fc2 <- torch::nn_linear(48, 48)
      self$out <- torch::nn_linear(48, 1)
      self$act <- torch::nn_gelu()
    },
    forward = function(x) {
      self$out(self$act(self$fc2(self$act(self$fc1(x)))))
    }
  )
  cls(in_dim)
}

#' 2-hidden-layer x 48-unit Direct 360-Output MLP (in_dim -> 48 -> 48 -> 360).
skyline_360_mlp <- function(in_dim) {
  ensure_torch()
  cls <- torch::nn_module(
    "Skyline360MLP",
    initialize = function(d_in) {
      self$fc1 <- torch::nn_linear(d_in, 48)
      self$fc2 <- torch::nn_linear(48, 48)
      self$out <- torch::nn_linear(48, 360)
      self$act <- torch::nn_gelu()
    },
    forward = function(x) {
      self$out(self$act(self$fc2(self$act(self$fc1(x)))))
    }
  )
  cls(in_dim)
}

#' Generate spatially blocked ground-truth 80 m skylines & compressed-terrain features.
generate_surrogate_dataset <- function(dem_path = "data/lola/LDEM_80S_80MPP_ADJ.TIF",
                                       comp_path = "data/compressed/south_pole_dem_640m.rds",
                                       n_per_block = 12L,
                                       seed = 2026L) {
  set.seed(seed)
  dem <- load_lunar_raster(dem_path)
  comp <- load_compressed_terrain(comp_path)
  dem_cache <- prepare_slope_cache(dem)

  # 5 x 5 spatial blocks over [-145, 145] km (each 58 km x 58 km) -> 100% 150 km LOLA coverage
  edges <- seq(-145000, 145000, length.out = 6)
  pts_list <- list()
  idx <- 1L
  for (bx in 1:5) {
    for (by in 1:5) {
      # Deterministic checkerboard-balanced spatial split across inner and outer rings
      block_id <- (bx - 1L) * 5L + by
      split_name <- if (block_id %in% c(2, 7, 15, 17, 24)) {
        "test"
      } else if (block_id %in% c(4, 10, 11, 19, 22)) {
        "val"
      } else {
        "train"
      }
      xs <- stats::runif(n_per_block, edges[bx] + 1000, edges[bx + 1L] - 1000)
      ys <- stats::runif(n_per_block, edges[by] + 1000, edges[by + 1L] - 1000)
      ll <- xy_to_latlon(xs, ys, dem)
      pts_list[[idx]] <- data.frame(
        site_idx = ((idx - 1L) * n_per_block + seq_len(n_per_block)),
        block_id = block_id,
        split = split_name,
        x_m = xs,
        y_m = ys,
        lat_deg = ll$lat_deg,
        lon_deg = ll$lon_deg,
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }
  sites <- do.call(rbind, pts_list)
  n_sites <- nrow(sites)

  y_horizons <- matrix(0, nrow = n_sites, ncol = 360L)
  ray_list <- vector("list", n_sites)
  site_feats_list <- vector("list", n_sites)

  for (i in seq_len(n_sites)) {
    h_exact <- compute_horizon(
      dem, sites$lat_deg[i], sites$lon_deg[i],
      radius_km = 150, observer_height_m = 0, dem_cache = dem_cache
    )
    y_horizons[i, ] <- h_exact$skyline$horizon_deg
    rf <- extract_ray_features(comp, sites$lat_deg[i], sites$lon_deg[i], radius_km = 150)
    ray_list[[i]] <- rf
    site_feats_list[[i]] <- summarize_site_features(rf)
    if (i %% 25L == 0L || i == n_sites) {
      cat(sprintf("  dataset progress: %d / %d sites\n", i, n_sites))
    }
  }

  site_feats <- do.call(rbind, site_feats_list)
  list(
    sites = sites,
    y_horizons = y_horizons,
    ray_list = ray_list,
    site_feats = site_feats
  )
}

#' Train and benchmark Ray-Conditioned vs 360-Output 2x48 MLPs; save best to models/skyline_net.pt.
train_and_benchmark_surrogate <- function(dataset,
                                          model_out_path = "models/skyline_net.pt",
                                          epochs_ray = 55L,
                                          epochs_360 = 180L,
                                          seed = 2026L) {
  ensure_torch()
  torch_manual_seed(seed)
  set.seed(seed)

  sp_col <- dataset$sites$split
  tr_idx <- which(sp_col == "train")
  va_idx <- which(sp_col == "val")
  te_idx <- which(sp_col == "test")

  # ---- 1. Train & Evaluate Model A: Ray-Conditioned 2x48 MLP ----
  x_ray_tr_raw <- do.call(rbind, dataset$ray_list[tr_idx])
  x_ray_va_raw <- do.call(rbind, dataset$ray_list[va_idx])
  x_ray_te_raw <- do.call(rbind, dataset$ray_list[te_idx])

  ray_mean <- colMeans(x_ray_tr_raw)
  ray_sd <- apply(x_ray_tr_raw, 2, stats::sd)
  ray_sd[!is.finite(ray_sd) | ray_sd < 1e-6] <- 1.0

  norm_ray <- function(m) sweep(sweep(m, 2, ray_mean, "-"), 2, ray_sd, "/")

  # Shape as [n_sites, 360, D_ray] so physics-informed circular smoothness loss applies per site
  to_3d <- function(idx_vec) {
    arr <- array(0, dim = c(length(idx_vec), 360L, ncol(x_ray_tr_raw)))
    for (k in seq_along(idx_vec)) {
      arr[k, , ] <- norm_ray(dataset$ray_list[[idx_vec[k]]])
    }
    arr
  }

  x_tr_arr <- to_3d(tr_idx)
  y_tr_arr <- dataset$y_horizons[tr_idx, , drop = FALSE]
  x_va_a <- torch_tensor(to_3d(va_idx), dtype = torch_float())
  y_va_a <- torch_tensor(dataset$y_horizons[va_idx, , drop = FALSE], dtype = torch_float())
  x_te_a <- torch_tensor(to_3d(te_idx), dtype = torch_float())
  y_te_a <- dataset$y_horizons[te_idx, , drop = FALSE]

  circ_diff <- function(t) {
    torch_cat(list(t[, 2:360], t[, 1:1]), dim = 2L) - t
  }

  m_ray <- skyline_ray_mlp(ncol(x_ray_tr_raw))
  opt_a <- optim_adam(m_ray$parameters, lr = 3e-3, weight_decay = 1e-5)
  sched_a <- lr_cosine_annealing(opt_a, T_max = epochs_ray, eta_min = 1e-4)

  best_val_a <- Inf
  best_state_a <- NULL
  batch_sites <- 16L
  n_tr <- length(tr_idx)

  for (ep in seq_len(epochs_ray)) {
    m_ray$train()
    perm <- sample.int(n_tr)
    for (s0 in seq(1L, n_tr, by = batch_sites)) {
      b_ids <- perm[s0:min(s0 + batch_sites - 1L, n_tr)]
      xb <- torch_tensor(x_tr_arr[b_ids, , , drop = FALSE], dtype = torch_float())
      yb <- torch_tensor(y_tr_arr[b_ids, , drop = FALSE], dtype = torch_float())
      opt_a$zero_grad()
      pred_b <- m_ray(xb)$squeeze(3) # [B, 360]
      loss_l1 <- nnf_l1_loss(pred_b, yb)
      # Physics-informed circular azimuthal smoothness consistency loss
      loss_circ <- nnf_l1_loss(circ_diff(pred_b), circ_diff(yb))
      loss <- loss_l1 + 0.15 * loss_circ
      loss$backward()
      opt_a$step()
    }
    sched_a$step()

    m_ray$eval()
    with_no_grad({
      pv <- m_ray(x_va_a)$squeeze(3)
      val_mae <- as.numeric((pv - y_va_a)$abs()$mean()$item())
      if (val_mae < best_val_a) {
        best_val_a <- val_mae
        best_state_a <- lapply(m_ray$state_dict(), function(t) t$clone())
      }
    })
  }
  m_ray$load_state_dict(best_state_a)
  m_ray$eval()
  with_no_grad({
    pred_va_a <- as.matrix(m_ray(x_va_a)$squeeze(3)$cpu())
    pred_te_a <- as.matrix(m_ray(x_te_a)$squeeze(3)$cpu())
  })
  err_va_a <- abs(pred_va_a - dataset$y_horizons[va_idx, , drop = FALSE])
  err_te_a <- abs(pred_te_a - y_te_a)
  metrics_a <- list(
    arch = "ray_conditioned_2x48",
    in_dim = ncol(x_ray_tr_raw),
    val_mae_deg = mean(err_va_a),
    test_mae_deg = mean(err_te_a),
    test_rmse_deg = sqrt(mean(err_te_a^2)),
    test_p90_err_deg = as.numeric(stats::quantile(err_te_a, 0.90)),
    conformal_q90_deg = as.numeric(stats::quantile(err_va_a, 0.90))
  )

  # ---- 2. Train & Evaluate Model B: Direct 360-Output 2x48 MLP ----
  x_s_tr <- dataset$site_feats[tr_idx, , drop = FALSE]
  x_s_va <- dataset$site_feats[va_idx, , drop = FALSE]
  x_s_te <- dataset$site_feats[te_idx, , drop = FALSE]

  site_mean <- colMeans(x_s_tr)
  site_sd <- apply(x_s_tr, 2, stats::sd)
  site_sd[!is.finite(site_sd) | site_sd < 1e-6] <- 1.0
  norm_site <- function(m) sweep(sweep(m, 2, site_mean, "-"), 2, site_sd, "/")

  x_tr_b_arr <- norm_site(x_s_tr)
  x_va_b <- torch_tensor(norm_site(x_s_va), dtype = torch_float())
  x_te_b <- torch_tensor(norm_site(x_s_te), dtype = torch_float())

  m_360 <- skyline_360_mlp(ncol(x_s_tr))
  opt_b <- optim_adam(m_360$parameters, lr = 4e-3, weight_decay = 1e-4)
  sched_b <- lr_cosine_annealing(opt_b, T_max = epochs_360, eta_min = 1e-4)

  best_val_b <- Inf
  best_state_b <- NULL
  for (ep in seq_len(epochs_360)) {
    m_360$train()
    perm <- sample.int(n_tr)
    for (s0 in seq(1L, n_tr, by = 32L)) {
      b_ids <- perm[s0:min(s0 + 31L, n_tr)]
      xb_b <- torch_tensor(x_tr_b_arr[b_ids, , drop = FALSE], dtype = torch_float())
      yb <- torch_tensor(y_tr_arr[b_ids, , drop = FALSE], dtype = torch_float())
      opt_b$zero_grad()
      pb <- m_360(xb_b)
      loss <- nnf_l1_loss(pb, yb) + 0.15 * nnf_l1_loss(circ_diff(pb), circ_diff(yb))
      loss$backward()
      opt_b$step()
    }
    sched_b$step()
    m_360$eval()
    with_no_grad({
      pv <- m_360(x_va_b)
      val_mae <- as.numeric((pv - y_va_a)$abs()$mean()$item())
      if (val_mae < best_val_b) {
        best_val_b <- val_mae
        best_state_b <- lapply(m_360$state_dict(), function(t) t$clone())
      }
    })
  }
  m_360$load_state_dict(best_state_b)
  m_360$eval()
  with_no_grad({
    pred_va_b <- as.matrix(m_360(x_va_b)$cpu())
    pred_te_b <- as.matrix(m_360(x_te_b)$cpu())
  })
  err_va_b <- abs(pred_va_b - dataset$y_horizons[va_idx, , drop = FALSE])
  err_te_b <- abs(pred_te_b - y_te_a)
  metrics_b <- list(
    arch = "direct_360_2x48",
    in_dim = ncol(x_s_tr),
    val_mae_deg = mean(err_va_b),
    test_mae_deg = mean(err_te_b),
    test_rmse_deg = sqrt(mean(err_te_b^2)),
    test_p90_err_deg = as.numeric(stats::quantile(err_te_b, 0.90)),
    conformal_q90_deg = as.numeric(stats::quantile(err_va_b, 0.90))
  )

  # Select winner based on validation MAE (no test leakage in model selection!)
  use_ray <- metrics_a$val_mae_deg <= metrics_b$val_mae_deg
  winner_metrics <- if (use_ray) metrics_a else metrics_b
  winner_state <- if (use_ray) best_state_a else best_state_b
  winner_mean <- if (use_ray) ray_mean else site_mean
  winner_sd <- if (use_ray) ray_sd else site_sd

  meta_list <- list(
    arch = winner_metrics$arch,
    in_dim = winner_metrics$in_dim,
    scaler_mean = as.numeric(winner_mean),
    scaler_sd = as.numeric(winner_sd),
    conformal_q90_deg = winner_metrics$conformal_q90_deg,
    val_mae_deg = winner_metrics$val_mae_deg,
    test_mae_deg = winner_metrics$test_mae_deg,
    test_rmse_deg = winner_metrics$test_rmse_deg,
    benchmark = list(ray = metrics_a, direct360 = metrics_b)
  )
  meta_json <- jsonlite::toJSON(meta_list, auto_unbox = TRUE, digits = 10)
  meta_tensor <- torch_tensor(as.integer(charToRaw(as.character(meta_json))), dtype = torch_int())

  dir.create(dirname(model_out_path), recursive = TRUE, showWarnings = FALSE)
  torch_save(list(state = winner_state, meta = meta_tensor), model_out_path)

  list(
    model_path = model_out_path,
    winner = winner_metrics$arch,
    ray_metrics = metrics_a,
    direct360_metrics = metrics_b,
    test_predictions = if (use_ray) pred_te_a else pred_te_b,
    test_truth = y_te_a,
    test_sites = dataset$sites[te_idx, , drop = FALSE]
  )
}

#' Load saved models/skyline_net.pt bundle.
load_surrogate_model <- function(model_path = "models/skyline_net.pt") {
  if (!file.exists(model_path)) {
    stop("Trained surrogate model not found: ", model_path)
  }
  ensure_torch()
  loaded <- torch_load(model_path)
  meta_str <- rawToChar(as.raw(as.integer(loaded$meta$cpu())))
  meta <- jsonlite::fromJSON(meta_str)
  net <- if (identical(meta$arch, "ray_conditioned_2x48")) {
    skyline_ray_mlp(as.integer(meta$in_dim))
  } else {
    skyline_360_mlp(as.integer(meta$in_dim))
  }
  net$load_state_dict(loaded$state)
  net$eval()
  list(net = net, meta = meta, backend = "torch")
}

#' Export trained 2x48 torch weights into a lightweight matrix bundle (zero libtorch at web runtime).
export_surrogate_weights <- function(model_path = "models/skyline_net.pt",
                                     out_path = "models/skyline_net_weights.rds") {
  bundle <- load_surrogate_model(model_path)
  st <- bundle$net$state_dict()
  weights <- list(
    fc1_weight = as.matrix(st[["fc1.weight"]]$cpu()),
    fc1_bias = as.numeric(st[["fc1.bias"]]$cpu()),
    fc2_weight = as.matrix(st[["fc2.weight"]]$cpu()),
    fc2_bias = as.numeric(st[["fc2.bias"]]$cpu()),
    out_weight = as.matrix(st[["out.weight"]]$cpu()),
    out_bias = as.numeric(st[["out.bias"]]$cpu())
  )
  dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
  payload <- list(backend = "matrix_gelu", weights = weights, meta = bundle$meta)
  saveRDS(payload, out_path, compress = "xz")
  payload
}

#' Load lightweight exported weights without attaching libtorch (~170+ MB RAM savings).
load_surrogate_weights <- function(weights_path = "models/skyline_net_weights.rds",
                                   fallback_pt_path = "models/skyline_net.pt") {
  if (file.exists(weights_path)) {
    return(readRDS(weights_path))
  }
  load_surrogate_model(fallback_pt_path)
}

eval_surrogate_matrix_gelu <- function(x_mat, weights) {
  # Exact PyTorch nn_gelu(approximate = "none"): z * Phi(z)
  gelu_exact <- function(z) z * stats::pnorm(z)
  h1 <- sweep(x_mat %*% t(weights$fc1_weight), 2L, weights$fc1_bias, "+")
  a1 <- gelu_exact(h1)
  h2 <- sweep(a1 %*% t(weights$fc2_weight), 2L, weights$fc2_bias, "+")
  a2 <- gelu_exact(h2)
  sweep(a2 %*% t(weights$out_weight), 2L, weights$out_bias, "+")
}

#' Precompute exact 80 m LOLA horizons for curated rim/summit and Artemis III sites.
build_curated_horizons <- function(dem_path = "data/lola/LDEM_80S_80MPP_ADJ.TIF",
                                   curated_sites_df,
                                   out_path = "data/compressed/curated_horizons.rds") {
  dem <- load_lunar_raster(dem_path)
  dc <- prepare_slope_cache(dem)
  records <- vector("list", nrow(curated_sites_df))
  for (i in seq_len(nrow(curated_sites_df))) {
    h <- compute_horizon(
      dem,
      lat_deg = curated_sites_df$lat_deg[i],
      lon_deg = curated_sites_df$lon_deg[i],
      radius_km = 150,
      observer_height_m = 0,
      dem_cache = dc
    )
    h$site_id <- curated_sites_df$site_id[i]
    h$category <- curated_sites_df$category[i]
    records[[i]] <- h
  }
  saveRDS(records, out_path, compress = "xz")
  records
}

#' Predict 360-deg skyline at (lat_deg, lon_deg):
#' Returns exact 80 m LOLA horizon if matching a curated rim/summit site within match_tol_m,
#' otherwise evaluates skyline_net.pt strictly from the < 1 MB compressed terrain file.
predict_skyline <- function(lat_deg,
                            lon_deg,
                            comp,
                            surrogate_bundle,
                            curated_records = NULL,
                            match_tol_m = 250,
                            observer_height_m = 0) {
  # 1. Check curated exact-horizon registry using true spherical arc distance
  if (!is.null(curated_records) && length(curated_records) > 0) {
    u_q <- moon_surface_triad(lat_deg, lon_deg)$U
    dists <- vapply(curated_records, function(rec) {
      u_c <- moon_surface_triad(rec$lat_deg, rec$lon_deg)$U
      acos(min(max(sum(u_q * u_c), -1), 1)) * comp$moon_radius_m
    }, numeric(1))
    best_c <- which.min(dists)
    if (is.finite(dists[best_c]) && dists[best_c] <= match_tol_m &&
        abs(curated_records[[best_c]]$observer_height_m - observer_height_m) < 1e-6) {
      rec <- curated_records[[best_c]]
      rec$source <- "exact_curated"
      rec$matched_site_id <- rec$site_id
      rec$matched_dist_m <- dists[best_c]
      rec$skyline$uncertainty_q90_deg <- 0.0
      return(rec)
    }
  }

  # 2. Evaluate trained 2x48 torch surrogate from < 1 MB compressed terrain
  meta <- surrogate_bundle$meta
  rf <- extract_ray_features(comp, lat_deg, lon_deg, radius_km = 150, observer_height_m = observer_height_m)
  xy0 <- comp_latlon_to_xy(lat_deg, lon_deg, comp)
  z0_comp <- bilinear_matrix_interp(comp$mat, comp$ext, comp$res, xy0$x_m[1], xy0$y_m[1])[1]

  raw_feats <- if (identical(meta$arch, "ray_conditioned_2x48")) rf else matrix(summarize_site_features(rf), nrow = 1)
  x_norm <- sweep(sweep(raw_feats, 2, as.numeric(meta$scaler_mean), "-"), 2, as.numeric(meta$scaler_sd), "/")
  if (identical(surrogate_bundle$backend, "matrix_gelu")) {
    pred_deg <- as.numeric(eval_surrogate_matrix_gelu(x_norm, surrogate_bundle$weights))
  } else {
    ensure_torch()
    xt <- torch_tensor(x_norm, dtype = torch_float())
    squeeze_dim <- if (identical(meta$arch, "ray_conditioned_2x48")) 2L else 1L
    with_no_grad({
      pred_deg <- as.numeric(surrogate_bundle$net(xt)$squeeze(squeeze_dim)$cpu())
    })
  }

  sk <- data.frame(
    azimuth_deg = seq(0, 359, by = 1),
    horizon_deg = pred_deg,
    uncertainty_q90_deg = rep(as.numeric(meta$conformal_q90_deg), 360L),
    stringsAsFactors = FALSE
  )

  list(
    lat_deg = lat_deg,
    lon_deg = normalize_lon_180(lon_deg),
    x_m = xy0$x_m[1],
    y_m = xy0$y_m[1],
    ground_elev_m = z0_comp,
    observer_height_m = observer_height_m,
    radius_km = 150,
    moon_radius_m = comp$moon_radius_m,
    source = "surrogate_mlp",
    arch = meta$arch,
    conformal_q90_deg = as.numeric(meta$conformal_q90_deg),
    skyline = sk
  )
}
