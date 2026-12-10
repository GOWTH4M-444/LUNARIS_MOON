# R/visibility.R
# Horizon-based Sun/Earth visibility windows, time-until-set, penumbral disk
# fraction, and independent 3D line-of-sight verification path.

#' Circularly interpolate a 360-degree terrain skyline at arbitrary azimuths (deg).
interp_horizon_at_azimuth <- function(horizon_obj, az_deg) {
  if (is.list(horizon_obj) && !is.data.frame(horizon_obj) && "skyline" %in% names(horizon_obj)) {
    sk <- horizon_obj$skyline
    az_grid <- sk$azimuth_deg
    hor_vals <- sk$horizon_deg
  } else if (is.data.frame(horizon_obj)) {
    az_grid <- horizon_obj$azimuth_deg
    hor_vals <- horizon_obj$horizon_deg
  } else if (is.numeric(horizon_obj) && length(horizon_obj) == 360L) {
    az_grid <- seq(0, 359, by = 1)
    hor_vals <- as.numeric(horizon_obj)
  } else {
    stop("Unsupported horizon_obj structure.")
  }

  ord <- order(az_grid)
  az_grid <- az_grid[ord]
  hor_vals <- hor_vals[ord]

  # Wrap around [0, 360] cleanly
  az_wrap <- c(az_grid, az_grid[1] + 360)
  val_wrap <- c(hor_vals, hor_vals[1])
  q <- az_deg %% 360
  q <- ifelse(q < az_grid[1], q + 360, q)
  stats::approx(x = az_wrap, y = val_wrap, xout = q, method = "linear", rule = 2)$y
}

#' Compute illuminated fraction of a circular disk of angular radius r_deg
#' above a horizontal terrain horizon at clearance c = el_center - horizon (deg).
circular_disk_visible_fraction <- function(clearance_deg, ang_radius_deg) {
  d <- -clearance_deg
  r <- pmax(ang_radius_deg, 1e-6)
  frac <- rep(0.0, length(clearance_deg))
  full <- d <= -r
  partial <- (d > -r) & (d < r)
  frac[full] <- 1.0
  if (any(partial)) {
    dp <- d[partial]
    rp <- r[partial]
    # Fraction of disk area above y = d: 1 - segment_below / (pi * r^2)
    theta <- acos(pmin(pmax(dp / rp, -1), 1))
    seg_above <- rp^2 * theta - dp * sqrt(pmax(rp^2 - dp^2, 0))
    frac[partial] <- pmin(pmax(seg_above / (pi * rp^2), 0), 1)
  }
  frac
}

#' Extract contiguous boolean visibility intervals (power-on or radio-on windows).
extract_contiguous_windows <- function(utc_vec, et_vec, visible_flag, step_hours = NULL) {
  n <- length(visible_flag)
  if (n == 0 || !any(visible_flag)) {
    return(data.frame(
      window_id = integer(0),
      start_utc = character(0),
      end_utc = character(0),
      n_steps = integer(0),
      duration_hours = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  if (is.null(step_hours)) {
    step_hours <- if (n >= 2) stats::median(diff(et_vec)) / 3600 else 1
  }
  rl <- rle(as.logical(visible_flag))
  ends <- cumsum(rl$lengths)
  starts <- ends - rl$lengths + 1L
  keep <- which(rl$values)
  data.frame(
    window_id = seq_along(keep),
    start_utc = utc_vec[starts[keep]],
    end_utc = utc_vec[ends[keep]],
    n_steps = rl$lengths[keep],
    duration_hours = rl$lengths[keep] * step_hours,
    stringsAsFactors = FALSE
  )
}

#' Compute time-until-set (hours remaining until next TRUE -> FALSE transition)
#' and longest continuous outage duration (hours) for thermal/comm sizing.
compute_time_until_set <- function(et_vec, visible_flag, step_hours = NULL) {
  n <- length(visible_flag)
  if (is.null(step_hours)) {
    step_hours <- if (n >= 2) stats::median(diff(et_vec)) / 3600 else 1
  }
  tus <- rep(0.0, n)
  next_false_et <- NA_real_
  for (i in seq.int(n, 1)) {
    if (!visible_flag[i]) {
      tus[i] <- 0.0
      next_false_et <- et_vec[i]
    } else if (is.na(next_false_et)) {
      tus[i] <- NA_real_ # remains visible through end of requested window
    } else {
      tus[i] <- (next_false_et - et_vec[i]) / 3600.0
    }
  }
  tus
}

#' Evaluate Sun and Earth visibility windows against a 360-deg terrain skyline.
#' Strictly belongs to the Timing pipeline (never feeds site scoring S).
evaluate_visibility <- function(ephem_df, horizon_obj, disk_mode = c("center", "upper_limb")) {
  disk_mode <- match.arg(disk_mode)
  step_hours <- if (nrow(ephem_df) >= 2) stats::median(diff(ephem_df$et)) / 3600 else 1

  sun_hor <- interp_horizon_at_azimuth(horizon_obj, ephem_df$sun_az_deg)
  earth_hor <- interp_horizon_at_azimuth(horizon_obj, ephem_df$earth_az_deg)

  sun_clear <- ephem_df$sun_el_deg - sun_hor
  earth_clear <- ephem_df$earth_el_deg - earth_hor

  if (disk_mode == "center") {
    sun_vis <- sun_clear > 0
    earth_vis <- earth_clear > 0
  } else {
    sun_vis <- (sun_clear + ephem_df$sun_ang_radius_deg) > 0
    earth_vis <- (earth_clear + ephem_df$earth_ang_radius_deg) > 0
  }

  sun_disk_frac <- circular_disk_visible_fraction(sun_clear, ephem_df$sun_ang_radius_deg)
  earth_disk_frac <- circular_disk_visible_fraction(earth_clear, ephem_df$earth_ang_radius_deg)

  hourly <- data.frame(
    utc = ephem_df$utc,
    et = ephem_df$et,
    sun_az_deg = ephem_df$sun_az_deg,
    sun_el_deg = ephem_df$sun_el_deg,
    sun_horizon_deg = sun_hor,
    sun_clearance_deg = sun_clear,
    sun_visible = sun_vis,
    sun_disk_fraction = sun_disk_frac,
    sun_time_until_set_hr = compute_time_until_set(ephem_df$et, sun_vis, step_hours),
    earth_az_deg = ephem_df$earth_az_deg,
    earth_el_deg = ephem_df$earth_el_deg,
    earth_horizon_deg = earth_hor,
    earth_clearance_deg = earth_clear,
    earth_visible = earth_vis,
    earth_disk_fraction = earth_disk_frac,
    earth_time_until_set_hr = compute_time_until_set(ephem_df$et, earth_vis, step_hours),
    stringsAsFactors = FALSE
  )

  power_windows <- extract_contiguous_windows(hourly$utc, hourly$et, hourly$sun_visible, step_hours)
  radio_windows <- extract_contiguous_windows(hourly$utc, hourly$et, hourly$earth_visible, step_hours)
  eclipse_windows <- extract_contiguous_windows(hourly$utc, hourly$et, !hourly$sun_visible, step_hours)
  blackout_windows <- extract_contiguous_windows(hourly$utc, hourly$et, !hourly$earth_visible, step_hours)

  list(
    hourly = hourly,
    power_windows = power_windows,
    radio_windows = radio_windows,
    eclipse_windows = eclipse_windows,
    blackout_windows = blackout_windows,
    summary = list(
      disk_mode = disk_mode,
      n_steps = nrow(hourly),
      step_hours = step_hours,
      sun_visible_pct = 100 * mean(hourly$sun_visible),
      sun_mean_disk_pct = 100 * mean(hourly$sun_disk_fraction),
      earth_visible_pct = 100 * mean(hourly$earth_visible),
      max_continuous_power_hr = if (nrow(power_windows) > 0) max(power_windows$duration_hours) else 0,
      max_continuous_eclipse_hr = if (nrow(eclipse_windows) > 0) max(eclipse_windows$duration_hours) else 0,
      max_continuous_radio_hr = if (nrow(radio_windows) > 0) max(radio_windows$duration_hours) else 0,
      max_continuous_blackout_hr = if (nrow(blackout_windows) > 0) max(blackout_windows$duration_hours) else 0
    )
  )
}

#' Independent Code Path B for end-to-end visibility cross-validation:
#' - Ephemeris from J2000 spkpos + pxform + recazl (get_ephemeris_alt_path)
#' - Horizon via direct 3D Cartesian Moon-centered LOS vectors + terra::extract
#'   at exact target azimuths (completely bypassing 360-deg skyline table & matrix interp).
compute_visibility_path_b <- function(dem,
                                    lat_deg,
                                    lon_deg,
                                    et_vec,
                                    observer_height_m = 0,
                                    radius_km = 150,
                                    step_m = NULL,
                                    abcorr = "LT+S",
                                    frame = "MOON_ME",
                                    spice_dir = "data/spice") {
  r_moon <- get_moon_radius_m(dem)
  if (is.null(step_m)) {
    step_m <- min(terra::res(dem))
  }
  eph_b <- get_ephemeris_alt_path(
    lat_deg = lat_deg, lon_deg = lon_deg, et_vec = et_vec,
    observer_elev_m = observer_height_m, abcorr = abcorr, frame = frame, spice_dir = spice_dir
  )

  xy0 <- latlon_to_xy(lat_deg, lon_deg, dem)
  z0 <- terra::extract(dem, cbind(xy0$x_m, xy0$y_m), method = "bilinear")[1, 1]
  r0 <- r_moon + z0 + observer_height_m
  tri <- moon_surface_triad(lat_deg, lon_deg)
  p0 <- r0 * tri$U

  s_m <- seq(step_m, radius_km * 1000, by = step_m)
  psi <- s_m / r_moon

  ray_horizon_3d <- function(az_vec_deg) {
    out <- numeric(length(az_vec_deg))
    for (k in seq_along(az_vec_deg)) {
      a <- az_vec_deg[k] * pi / 180
      d_vec <- cos(a) * tri$N + sin(a) * tri$E
      u_pts <- outer(cos(psi), tri$U) + outer(sin(psi), d_vec)
      lat_p <- asin(pmin(pmax(u_pts[, 3], -1), 1)) * 180 / pi
      lon_p <- atan2(u_pts[, 2], u_pts[, 1]) * 180 / pi
      xy_p <- latlon_to_xy(lat_p, lon_p, dem)
      z_p <- terra::extract(dem, cbind(xy_p$x_m, xy_p$y_m), method = "bilinear")[, 1]
      r_p <- r_moon + z_p
      # 3D Moon-centered vector difference P_i - P_0 projected onto U_0 and d_vec
      dx <- r_p * u_pts[, 1] - p0[1]
      dy <- r_p * u_pts[, 2] - p0[2]
      dz <- r_p * u_pts[, 3] - p0[3]
      up_comp <- dx * tri$U[1] + dy * tri$U[2] + dz * tri$U[3]
      horiz_comp <- dx * d_vec[1] + dy * d_vec[2] + dz * d_vec[3]
      el_deg <- atan2(up_comp, horiz_comp) * 180 / pi
      out[k] <- max(el_deg, na.rm = TRUE)
    }
    out
  }

  sun_hor_b <- ray_horizon_3d(eph_b$sun_az_deg)
  earth_hor_b <- ray_horizon_3d(eph_b$earth_az_deg)

  data.frame(
    et = et_vec,
    sun_az_deg = eph_b$sun_az_deg,
    sun_el_deg = eph_b$sun_el_deg,
    sun_horizon_deg = sun_hor_b,
    sun_clearance_deg = eph_b$sun_el_deg - sun_hor_b,
    sun_visible = eph_b$sun_el_deg > sun_hor_b,
    earth_az_deg = eph_b$earth_az_deg,
    earth_el_deg = eph_b$earth_el_deg,
    earth_horizon_deg = earth_hor_b,
    earth_clearance_deg = eph_b$earth_el_deg - earth_hor_b,
    earth_visible = eph_b$earth_el_deg > earth_hor_b,
    stringsAsFactors = FALSE
  )
}
