# R/terrain.R
# Planetary geodesy, local slope extraction, and 360-degree geodesic horizon
# computation from cited LOLA 80 m lunar south-pole rasters.

#' Load a cited raster file safely as a terra SpatRaster.
load_lunar_raster <- function(path) {
  if (!file.exists(path)) {
    stop("Cited raster file not found: ", path)
  }
  terra::rast(path)
}

#' Extract lunar reference sphere radius (meters) from a SpatRaster CRS.
get_moon_radius_m <- function(dem) {
  wkt <- terra::crs(dem)
  if (is.null(wkt) || !nzchar(wkt)) {
    stop("Raster has no CRS metadata; cannot determine lunar reference radius.")
  }
  m <- regmatches(wkt, regexec('ELLIPSOID\\[[^,]+,\\s*([0-9]+(?:\\.[0-9]+)?)', wkt))[[1]]
  if (length(m) >= 2) {
    return(as.numeric(m[2]))
  }
  proj_str <- terra::crs(dem, proj = TRUE)
  m_r <- regmatches(proj_str, regexec('\\+R=([0-9]+(?:\\.[0-9]+)?)', proj_str))[[1]]
  if (length(m_r) >= 2) {
    return(as.numeric(m_r[2]))
  }
  m_a <- regmatches(proj_str, regexec('\\+a=([0-9]+(?:\\.[0-9]+)?)', proj_str))[[1]]
  if (length(m_a) >= 2) {
    return(as.numeric(m_a[2]))
  }
  stop("Unable to parse lunar reference radius from raster CRS.")
}

#' Parse Polar Stereographic parameters from a SpatRaster PROJ string.
get_stereographic_params <- function(dem) {
  proj_str <- terra::crs(dem, proj = TRUE)
  extract_num <- function(pattern, default = NA_real_) {
    m <- regmatches(proj_str, regexec(pattern, proj_str))[[1]]
    if (length(m) >= 2) as.numeric(m[2]) else default
  }
  list(
    is_stere = grepl("\\+proj=stere", proj_str),
    lat_0 = extract_num("\\+lat_0=([-0-9.]+)"),
    lon_0 = extract_num("\\+lon_0=([-0-9.]+)", 0),
    k_0 = extract_num("\\+k=([0-9.]+)", 1),
    x_0 = extract_num("\\+x_0=([-0-9.]+)", 0),
    y_0 = extract_num("\\+y_0=([-0-9.]+)", 0),
    moon_radius_m = get_moon_radius_m(dem),
    proj_str = proj_str
  )
}

#' Wrap longitudes into (-180, 180] degrees.
normalize_lon_180 <- function(lon_deg) {
  ((lon_deg + 180) %% 360) - 180
}

#' Build spherical lunar geographic CRS matching the raster reference sphere.
get_moon_geog_crs <- function(dem) {
  r_m <- get_moon_radius_m(dem)
  sprintf("+proj=longlat +R=%.6f +no_defs", r_m)
}

#' Convert lunar (lat_deg, lon_deg) to raster projected (x_m, y_m).
latlon_to_xy <- function(lat_deg, lon_deg, dem, stere_params = NULL) {
  stopifnot(length(lat_deg) == length(lon_deg), all(is.finite(lat_deg)), all(is.finite(lon_deg)))
  if (any(lat_deg < -90 | lat_deg > 90)) {
    stop("lat_deg must lie within [-90, 90].")
  }
  if (!is.null(stere_params)) {
    p <- stere_params
    fast_south <- p$is_stere &&
      is.finite(p$lat_0) && abs(p$lat_0 + 90) < 1e-9 &&
      abs(p$lon_0) < 1e-9 && abs(p$x_0) < 1e-9 && abs(p$y_0) < 1e-9
    if (fast_south) {
      phi <- lat_deg * pi / 180
      lam <- normalize_lon_180(lon_deg) * pi / 180
      rho <- 2 * p$moon_radius_m * p$k_0 * cos(phi) / (1 - sin(phi))
      return(data.frame(x_m = rho * sin(lam), y_m = rho * cos(lam)))
    }
  }
  pts <- terra::vect(
    cbind(lon = normalize_lon_180(lon_deg), lat = lat_deg),
    type = "points",
    crs = get_moon_geog_crs(dem)
  )
  proj_pts <- terra::project(pts, terra::crs(dem))
  crds <- terra::crds(proj_pts)
  data.frame(x_m = crds[, 1], y_m = crds[, 2])
}

#' Convert raster projected (x_m, y_m) to lunar (lat_deg, lon_deg).
xy_to_latlon <- function(x_m, y_m, dem, stere_params = NULL) {
  stopifnot(length(x_m) == length(y_m), all(is.finite(x_m)), all(is.finite(y_m)))
  p <- if (is.null(stere_params)) get_stereographic_params(dem) else stere_params
  fast_south <- p$is_stere &&
    is.finite(p$lat_0) && abs(p$lat_0 + 90) < 1e-9 &&
    abs(p$lon_0) < 1e-9 && abs(p$x_0) < 1e-9 && abs(p$y_0) < 1e-9

  if (fast_south) {
    rho <- sqrt(x_m^2 + y_m^2)
    c_ang <- 2 * atan2(rho, 2 * p$moon_radius_m * p$k_0)
    lat_rad <- ifelse(rho == 0, -pi / 2, asin(-cos(c_ang)))
    lon_rad <- ifelse(rho == 0, 0, atan2(x_m, y_m))
    return(data.frame(lat_deg = lat_rad * 180 / pi, lon_deg = lon_rad * 180 / pi))
  }

  pts <- terra::vect(cbind(x = x_m, y = y_m), type = "points", crs = terra::crs(dem))
  geog_pts <- terra::project(pts, get_moon_geog_crs(dem))
  crds <- terra::crds(geog_pts)
  data.frame(lat_deg = crds[, 2], lon_deg = crds[, 1])
}

#' Conformal Polar Stereographic map scale factor k(lat) for a raster.
polar_scale_factor <- function(lat_deg, dem, stere_params = NULL) {
  p <- if (is.null(stere_params)) get_stereographic_params(dem) else stere_params
  if (!p$is_stere || !is.finite(p$lat_0) || abs(abs(p$lat_0) - 90) > 1e-6) {
    return(rep(1, length(lat_deg)))
  }
  phi <- lat_deg * pi / 180
  if (p$lat_0 < 0) {
    return(2 * p$k_0 / (1 - sin(phi)))
  }
  2 * p$k_0 / (1 + sin(phi))
}

#' Orthonormal topocentric (Up, North, East) unit triad in MOON_ME Cartesian frame.
#' Azimuth 0 deg = North, 90 deg = East (clockwise).
moon_surface_triad <- function(lat_deg, lon_deg) {
  phi <- lat_deg * pi / 180
  lam <- lon_deg * pi / 180
  u <- c(cos(phi) * cos(lam), cos(phi) * sin(lam), sin(phi))
  e <- c(-sin(lam), cos(lam), 0)
  n <- c(-sin(phi) * cos(lam), -sin(phi) * sin(lam), cos(phi))
  list(U = u, N = n, E = e)
}

#' Vectorized bilinear interpolation over an in-memory raster value matrix.
bilinear_matrix_interp <- function(mat, ext_vec, res_vec, x_pts, y_pts) {
  nr <- nrow(mat)
  nc <- ncol(mat)
  dx <- res_vec[1]
  dy <- res_vec[2]
  xmin <- ext_vec[1]
  ymax <- ext_vec[4]

  # 1-based fractional matrix coordinates (row 1 at ymax - dy/2, col 1 at xmin + dx/2)
  col_f <- (x_pts - xmin) / dx + 0.5
  row_f <- (ymax - y_pts) / dy + 0.5

  out <- rep(NA_real_, length(x_pts))
  eps <- 1e-9
  valid <- is.finite(col_f) & is.finite(row_f) &
    col_f >= (1 - eps) & col_f <= (nc + eps) &
    row_f >= (1 - eps) & row_f <= (nr + eps)
  if (!any(valid)) {
    return(out)
  }

  cf <- pmin(pmax(col_f[valid], 1), nc)
  rf <- pmin(pmax(row_f[valid], 1), nr)

  c0 <- pmin(floor(cf), nc - 1L)
  r0 <- pmin(floor(rf), nr - 1L)
  c1 <- c0 + 1L
  r1 <- r0 + 1L

  wc <- cf - c0
  wr <- rf - r0

  v00 <- mat[cbind(r0, c0)]
  v01 <- mat[cbind(r0, c1)]
  v10 <- mat[cbind(r1, c0)]
  v11 <- mat[cbind(r1, c1)]

  interp <- (1 - wr) * ((1 - wc) * v00 + wc * v01) +
    wr * ((1 - wc) * v10 + wc * v11)
  out[valid] <- interp
  out
}

#' Project unit sphere vectors U = (ux, uy, uz) directly to raster XY.
project_sphere_vectors_to_xy <- function(ux, uy, uz, dem, stere_params = NULL) {
  p <- if (is.null(stere_params)) get_stereographic_params(dem) else stere_params
  fast_south <- p$is_stere &&
    is.finite(p$lat_0) && abs(p$lat_0 + 90) < 1e-9 &&
    abs(p$lon_0) < 1e-9 && abs(p$x_0) < 1e-9 && abs(p$y_0) < 1e-9

  if (fast_south) {
    denom <- 1 - uz
    scale_r <- 2 * p$moon_radius_m * p$k_0 / denom
    return(list(x_m = scale_r * uy, y_m = scale_r * ux))
  }

  lat_deg <- asin(pmin(pmax(uz, -1), 1)) * 180 / pi
  lon_deg <- atan2(uy, ux) * 180 / pi
  xy <- latlon_to_xy(lat_deg, lon_deg, dem)
  list(x_m = xy$x_m, y_m = xy$y_m)
}

#' Build a fast in-memory raster matrix bundle for repeated local queries (bit-identical to SpatRaster crop).
prepare_slope_cache <- function(rast_obj) {
  list(
    mat = terra::as.matrix(rast_obj, wide = TRUE),
    ext = as.vector(terra::ext(rast_obj)),
    res = terra::res(rast_obj),
    crs = terra::crs(rast_obj),
    moon_radius_m = get_moon_radius_m(rast_obj),
    stere = get_stereographic_params(rast_obj)
  )
}

#' Extract slope values within a true lunar spherical radius around (lat_deg, lon_deg).
#' Uses cited LDSM slope raster if provided; otherwise computes scale-corrected
#' 8-neighbor Horn slope from the DEM. Optional slope_cache accelerates batch queries.
compute_local_slope <- function(dem, lat_deg, lon_deg, radius_m = 1000, slope_raster = NULL, slope_cache = NULL) {
  stopifnot(length(lat_deg) == 1, length(lon_deg) == 1, radius_m > 0)
  st <- if (!is.null(slope_cache) && !is.null(slope_cache$stere)) slope_cache$stere else NULL
  r_moon <- if (!is.null(st)) st$moon_radius_m else get_moon_radius_m(dem)
  xy0 <- latlon_to_xy(lat_deg, lon_deg, dem, stere_params = st)
  x0 <- xy0$x_m[1]
  y0 <- xy0$y_m[1]
  k0 <- polar_scale_factor(lat_deg, dem, stere_params = st)

  if (!is.null(slope_cache)) {
    dx <- slope_cache$res[1]; dy <- slope_cache$res[2]
    xmin <- slope_cache$ext[1]; ymax <- slope_cache$ext[4]
    nr <- nrow(slope_cache$mat); nc <- ncol(slope_cache$mat)
    pad_m <- radius_m * max(k0, 1) * 1.1 + 3 * max(dx, dy)

    c_min <- max(1L, as.integer(floor((x0 - pad_m - xmin) / dx)) + 1L)
    c_max <- min(nc, as.integer(ceiling((x0 + pad_m - xmin) / dx)) + 1L)
    r_min <- max(1L, as.integer(floor((ymax - (y0 + pad_m)) / dy)) + 1L)
    r_max <- min(nr, as.integer(ceiling((ymax - (y0 - pad_m)) / dy)) + 1L)
    if (c_min > c_max || r_min > r_max) {
      stop("Query point neighborhood falls outside cached raster extent.")
    }

    cols <- c_min:c_max
    rows <- r_min:r_max
    xs <- xmin + (cols - 0.5) * dx
    ys <- ymax - (rows - 0.5) * dy
    grd <- expand.grid(row = rows, col = cols)
    df <- data.frame(
      x = xs[grd$col - c_min + 1L],
      y = ys[grd$row - r_min + 1L],
      slope_deg = slope_cache$mat[cbind(grd$row, grd$col)]
    )
    src_label <- "LDSM"
    target_rast <- if (!is.null(slope_raster)) slope_raster else dem
  } else {
    target_rast <- if (!is.null(slope_raster)) slope_raster else dem
    res_max <- max(terra::res(target_rast))
    pad_m <- radius_m * max(k0, 1) * 1.1 + 3 * res_max
    win_ext <- terra::ext(x0 - pad_m, x0 + pad_m, y0 - pad_m, y0 + pad_m)
    rast_ext <- terra::ext(target_rast)
    crop_ext <- terra::intersect(win_ext, rast_ext)
    if (is.null(crop_ext)) {
      stop("Query point neighborhood falls outside raster extent.")
    }

    if (!is.null(slope_raster)) {
      slp_crop <- terra::crop(slope_raster, crop_ext)
      src_label <- "LDSM"
    } else {
      dem_crop <- terra::crop(dem, crop_ext)
      slp_map <- terra::terrain(dem_crop, v = "slope", unit = "degrees", neighbors = 8)
      # Convert map-coordinate slope to true ground slope via local scale factor k(lat)
      slp_crop <- atan(k0 * tan(slp_map * pi / 180)) * 180 / pi
      src_label <- "DEM_Horn8_ScaleCorrected"
    }

    df <- terra::as.data.frame(slp_crop, xy = TRUE, na.rm = FALSE)
    names(df)[3] <- "slope_deg"
  }

  # Filter strictly by true spherical surface arc distance from (lat_deg, lon_deg)
  ll_cells <- xy_to_latlon(df$x, df$y, target_rast, stere_params = st)
  tri0 <- moon_surface_triad(lat_deg, lon_deg)$U
  phi <- ll_cells$lat_deg * pi / 180
  lam <- ll_cells$lon_deg * pi / 180
  dots <- pmin(pmax(
    cos(phi) * cos(lam) * tri0[1] + cos(phi) * sin(lam) * tri0[2] + sin(phi) * tri0[3],
    -1
  ), 1)
  dist_m <- acos(dots) * r_moon

  in_circle <- dist_m <= radius_m
  vals <- df$slope_deg[in_circle]
  valid_vals <- vals[is.finite(vals)]

  list(
    lat_deg = lat_deg,
    lon_deg = normalize_lon_180(lon_deg),
    x_m = x0,
    y_m = y0,
    radius_m = radius_m,
    scale_factor = k0,
    n_cells_in_circle = sum(in_circle),
    n_valid = length(valid_vals),
    n_na = sum(!is.finite(vals)),
    slopes_deg = valid_vals,
    mean_slope_deg = if (length(valid_vals) > 0) mean(valid_vals) else NA_real_,
    median_slope_deg = if (length(valid_vals) > 0) stats::median(valid_vals) else NA_real_,
    p95_slope_deg = if (length(valid_vals) > 0) as.numeric(stats::quantile(valid_vals, 0.95)) else NA_real_,
    max_slope_deg = if (length(valid_vals) > 0) max(valid_vals) else NA_real_,
    source = src_label
  )
}

#' Compute a 360-degree geodesic terrain horizon out to radius_km from (lat_deg, lon_deg).
#' Uses bilinear DEM sampling and exact spherical lunar curvature geometry.
compute_horizon <- function(dem,
                            lat_deg,
                            lon_deg,
                            radius_km = 150,
                            observer_height_m = 0,
                            n_az = 360L,
                            step_m = NULL,
                            dem_cache = NULL) {
  stopifnot(length(lat_deg) == 1, length(lon_deg) == 1, radius_km > 0, n_az >= 4)
  sp <- if (!is.null(dem_cache)) dem_cache$stere else get_stereographic_params(dem)
  r_moon <- sp$moon_radius_m
  res_dem <- if (!is.null(dem_cache)) dem_cache$res else terra::res(dem)
  if (is.null(step_m)) {
    step_m <- min(res_dem)
  }

  xy0 <- latlon_to_xy(lat_deg, lon_deg, dem)
  x0 <- xy0$x_m[1]
  y0 <- xy0$y_m[1]
  if (!is.null(dem_cache)) {
    z0_ground <- bilinear_matrix_interp(dem_cache$mat, dem_cache$ext, dem_cache$res, x0, y0)[1]
  } else {
    z0_ground <- terra::extract(dem, matrix(c(x0, y0), ncol = 2), method = "bilinear")[1, 1]
  }
  if (!is.finite(z0_ground)) {
    stop("Observer coordinate is outside valid DEM coverage or has NA elevation.")
  }
  r0 <- r_moon + z0_ground + observer_height_m

  az_deg <- seq(0, 360 - 360 / n_az, length.out = n_az)
  az_rad <- az_deg * pi / 180
  s_m <- seq(step_m, radius_km * 1000, by = step_m)
  psi <- s_m / r_moon

  tri <- moon_surface_triad(lat_deg, lon_deg)
  # Directional vectors for all azimuths: n_az x 3
  dir_x <- cos(az_rad) * tri$N[1] + sin(az_rad) * tri$E[1]
  dir_y <- cos(az_rad) * tri$N[2] + sin(az_rad) * tri$E[2]
  dir_z <- cos(az_rad) * tri$N[3] + sin(az_rad) * tri$E[3]

  cos_psi <- cos(psi)
  sin_psi <- sin(psi)

  # Vectorized outer product: n_az x n_steps
  ux <- tcrossprod(rep(tri$U[1], n_az), cos_psi) + tcrossprod(dir_x, sin_psi)
  uy <- tcrossprod(rep(tri$U[2], n_az), cos_psi) + tcrossprod(dir_y, sin_psi)
  uz <- tcrossprod(rep(tri$U[3], n_az), cos_psi) + tcrossprod(dir_z, sin_psi)

  proj_pts <- project_sphere_vectors_to_xy(as.numeric(ux), as.numeric(uy), as.numeric(uz), dem, sp)
  x_vec <- proj_pts$x_m
  y_vec <- proj_pts$y_m

  if (!is.null(dem_cache)) {
    z_vec <- bilinear_matrix_interp(dem_cache$mat, dem_cache$ext, dem_cache$res, x_vec, y_vec)
  } else {
    # Crop minimal bounding box of all ray coordinates plus 2-pixel buffer
    buf <- 2 * max(res_dem)
    req_ext <- terra::ext(min(x_vec) - buf, max(x_vec) + buf, min(y_vec) - buf, max(y_vec) + buf)
    crop_ext <- terra::intersect(req_ext, terra::ext(dem))
    if (is.null(crop_ext)) {
      stop("Horizon ray domain does not intersect DEM extent.")
    }
    dem_crop <- terra::crop(dem, crop_ext)
    mat <- terra::as.matrix(dem_crop, wide = TRUE)
    ext_crop <- as.vector(terra::ext(dem_crop))
    z_vec <- bilinear_matrix_interp(mat, ext_crop, terra::res(dem_crop), x_vec, y_vec)
  }
  z_mat <- matrix(z_vec, nrow = n_az, ncol = length(s_m))

  # Exact spherical elevation angle: atan2(r_i * cos(psi) - r_0, r_i * sin(psi))
  r_mat <- r_moon + z_mat
  cos_mat <- matrix(cos_psi, nrow = n_az, ncol = length(s_m), byrow = TRUE)
  sin_mat <- matrix(sin_psi, nrow = n_az, ncol = length(s_m), byrow = TRUE)
  elev_mat <- atan2(r_mat * cos_mat - r0, r_mat * sin_mat) * 180 / pi

  ux_mat <- matrix(ux, nrow = n_az, ncol = length(s_m))
  uy_mat <- matrix(uy, nrow = n_az, ncol = length(s_m))
  uz_mat <- matrix(uz, nrow = n_az, ncol = length(s_m))

  horizon_deg <- rep(NA_real_, n_az)
  blocking_dist_km <- rep(NA_real_, n_az)
  blocking_elev_m <- rep(NA_real_, n_az)
  blocking_lat_deg <- rep(NA_real_, n_az)
  blocking_lon_deg <- rep(NA_real_, n_az)
  ray_coverage_frac <- rowMeans(is.finite(elev_mat))

  for (i in seq_len(n_az)) {
    row_el <- elev_mat[i, ]
    if (any(is.finite(row_el))) {
      idx <- which.max(row_el)
      horizon_deg[i] <- row_el[idx]
      blocking_dist_km[i] <- s_m[idx] / 1000
      blocking_elev_m[i] <- z_mat[i, idx]
      blocking_lat_deg[i] <- asin(pmin(pmax(uz_mat[i, idx], -1), 1)) * 180 / pi
      blocking_lon_deg[i] <- atan2(uy_mat[i, idx], ux_mat[i, idx]) * 180 / pi
    }
  }

  skyline <- data.frame(
    azimuth_deg = az_deg,
    horizon_deg = horizon_deg,
    blocking_dist_km = blocking_dist_km,
    blocking_elev_m = blocking_elev_m,
    blocking_lat_deg = blocking_lat_deg,
    blocking_lon_deg = blocking_lon_deg,
    ray_coverage_frac = ray_coverage_frac
  )

  list(
    lat_deg = lat_deg,
    lon_deg = normalize_lon_180(lon_deg),
    x_m = x0,
    y_m = y0,
    ground_elev_m = z0_ground,
    observer_height_m = observer_height_m,
    radius_km = radius_km,
    step_m = step_m,
    moon_radius_m = r_moon,
    skyline = skyline
  )
}

#' Plot a 360-degree skyline elevation profile (azimuth clockwise from North).
plot_horizon <- function(horizon_res, output_png = NULL, title = NULL) {
  sk <- horizon_res$skyline
  if (!is.null(output_png)) {
    dir.create(dirname(output_png), recursive = TRUE, showWarnings = FALSE)
    grDevices::png(output_png, width = 1200, height = 650, res = 130)
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  if (is.null(title)) {
    title <- sprintf(
      "360-deg Terrain Horizon (%.4f deg lat, %.4f deg lon, z0=%.1f m, R=%.0f km)",
      horizon_res$lat_deg, horizon_res$lon_deg,
      horizon_res$ground_elev_m + horizon_res$observer_height_m,
      horizon_res$radius_km
    )
  }

  ylim <- range(c(0, sk$horizon_deg), na.rm = TRUE)
  ylim <- ylim + c(-0.5, 0.5)

  graphics::par(mar = c(4.5, 4.5, 3.5, 1.5))
  graphics::plot(
    sk$azimuth_deg, sk$horizon_deg,
    type = "n",
    xlim = c(0, 360), ylim = ylim,
    xaxt = "n",
    xlab = "Azimuth (deg, clockwise from North)",
    ylab = "Horizon Elevation Angle (deg)",
    main = title
  )
  graphics::axis(1, at = seq(0, 360, by = 45), labels = c("0 (N)", "45", "90 (E)", "135", "180 (S)", "225", "270 (W)", "315", "360 (N)"))
  graphics::grid(col = "gray85")
  graphics::polygon(
    c(sk$azimuth_deg, 360, 0),
    c(sk$horizon_deg, ylim[1], ylim[1]),
    col = grDevices::rgb(0.25, 0.30, 0.38, 0.25),
    border = NA
  )
  graphics::lines(sk$azimuth_deg, sk$horizon_deg, col = "#1b4f72", lwd = 2)
  graphics::abline(h = 0, lty = 2, col = "#7f8c8d")
  graphics::legend(
    "topright",
    legend = c(
      sprintf("Min horizon: %.3f deg", min(sk$horizon_deg, na.rm = TRUE)),
      sprintf("Mean horizon: %.3f deg", mean(sk$horizon_deg, na.rm = TRUE)),
      sprintf("Max horizon: %.3f deg", max(sk$horizon_deg, na.rm = TRUE))
    ),
    bty = "n", cex = 0.9
  )
  invisible(output_png)
}
