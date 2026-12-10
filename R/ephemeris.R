# R/ephemeris.R
# Lunar surface ephemeris (Sun & Earth topocentric azimuth/elevation, range,
# angular radii) and IAU 2015 rotation model verification via SPICE (reticulate/spiceypy).

.spice_env <- new.env(parent = emptyenv())
.spice_env$initialized <- FALSE
.spice_env$spice_dir <- NULL

#' Initialize reticulate/spiceypy and furnish cited SPICE kernels.
init_spice <- function(spice_dir = "data/spice", force_reload = FALSE) {
  if (.spice_env$initialized && !force_reload && identical(.spice_env$spice_dir, normalizePath(spice_dir, mustWork = FALSE))) {
    return(invisible(TRUE))
  }

  req_kernels <- c(
    "naif0012.tls",
    "de421.bsp",
    "moon_pa_de421_1900-2050.bpc",
    "moon_080317.tf",
    "pck00010.tpc"
  )
  kpaths <- file.path(spice_dir, req_kernels)
  missing <- kpaths[!file.exists(kpaths)]
  if (length(missing) > 0) {
    stop("Missing required SPICE kernel(s): ", paste(missing, collapse = ", "))
  }

  if (!reticulate::py_available(initialize = FALSE)) {
    env_py <- Sys.getenv("RETICULATE_PYTHON", unset = "")
    if (nzchar(env_py) && file.exists(env_py)) {
      reticulate::use_python(env_py, required = TRUE)
    } else {
      reticulate::use_virtualenv("r-spice", required = TRUE)
    }
  }

  if (is.null(.spice_env$py_mod)) {
    reticulate::py_run_string("
import math
import numpy as np
import spiceypy as sp

def _load_kernels(paths):
    sp.kclear()
    for p in paths:
        sp.furnsh(p)

def _get_body_radii(body):
    return np.asarray(sp.bodvrd(body, 'RADII', 3)[1], dtype=float)

def _get_iau_moon_constants():
    return {
        'pole_ra': np.asarray(sp.bodvrd('MOON', 'POLE_RA', 3)[1], dtype=float),
        'pole_dec': np.asarray(sp.bodvrd('MOON', 'POLE_DEC', 3)[1], dtype=float),
        'pm': np.asarray(sp.bodvrd('MOON', 'PM', 3)[1], dtype=float),
        'nut_ra': np.asarray(sp.bodvrd('MOON', 'NUT_PREC_RA', 13)[1], dtype=float),
        'nut_dec': np.asarray(sp.bodvrd('MOON', 'NUT_PREC_DEC', 13)[1], dtype=float),
        'nut_pm': np.asarray(sp.bodvrd('MOON', 'NUT_PREC_PM', 13)[1], dtype=float),
        'angles': np.asarray(sp.gdpool('BODY3_NUT_PREC_ANGLES', 0, 26), dtype=float).reshape(13, 2)
    }

def _topocentric_batch_primary(lat_deg, lon_deg, obs_elev_m, utc_start, utc_end, step_hours, abcorr, frame):
    r_moon = float(sp.bodvrd('MOON', 'RADII', 3)[1][0])
    r_sun = float(sp.bodvrd('SUN', 'RADII', 3)[1][0])
    r_earth = float(np.mean(sp.bodvrd('EARTH', 'RADII', 3)[1]))

    et0 = sp.str2et(utc_start)
    et1 = sp.str2et(utc_end)
    dt = float(step_hours) * 3600.0
    n = int(math.floor((et1 - et0) / dt + 1e-9)) + 1
    ets = et0 + np.arange(n, dtype=float) * dt

    lat_r = math.radians(lat_deg)
    lon_r = math.radians(lon_deg)
    r_obs = r_moon + float(obs_elev_m) / 1000.0
    obs_pos = sp.latrec(r_obs, lon_r, lat_r)

    u_vec = np.array([math.cos(lat_r) * math.cos(lon_r), math.cos(lat_r) * math.sin(lon_r), math.sin(lat_r)])
    e_vec = np.array([-math.sin(lon_r), math.cos(lon_r), 0.0])
    n_vec = np.array([-math.sin(lat_r) * math.cos(lon_r), -math.sin(lat_r) * math.sin(lon_r), math.cos(lat_r)])

    utc_strs = []
    sun_az = np.empty(n); sun_el = np.empty(n); sun_rng = np.empty(n); sun_ang = np.empty(n)
    earth_az = np.empty(n); earth_el = np.empty(n); earth_rng = np.empty(n); earth_ang = np.empty(n)

    for i, et in enumerate(ets):
        utc_strs.append(sp.et2utc(float(et), 'ISOC', 0))
        vs, _ = sp.spkcpo('SUN', float(et), frame, 'OBSERVER', abcorr, obs_pos, 'MOON', frame)
        vs = np.asarray(vs[:3], dtype=float)
        rs = float(np.linalg.norm(vs))
        ue, un, uu = float(np.dot(vs, e_vec)), float(np.dot(vs, n_vec)), float(np.dot(vs, u_vec))
        sun_az[i] = math.degrees(math.atan2(ue, un)) % 360.0
        sun_el[i] = math.degrees(math.atan2(uu, math.hypot(ue, un)))
        sun_rng[i] = rs
        sun_ang[i] = math.degrees(math.asin(min(1.0, r_sun / rs)))

        ve, _ = sp.spkcpo('EARTH', float(et), frame, 'OBSERVER', abcorr, obs_pos, 'MOON', frame)
        ve = np.asarray(ve[:3], dtype=float)
        re = float(np.linalg.norm(ve))
        ee, en, eu = float(np.dot(ve, e_vec)), float(np.dot(ve, n_vec)), float(np.dot(ve, u_vec))
        earth_az[i] = math.degrees(math.atan2(ee, en)) % 360.0
        earth_el[i] = math.degrees(math.atan2(eu, math.hypot(ee, en)))
        earth_rng[i] = re
        earth_ang[i] = math.degrees(math.asin(min(1.0, r_earth / re)))

    return {
        'utc': utc_strs,
        'et': ets.tolist(),
        'sun_az_deg': sun_az.tolist(),
        'sun_el_deg': sun_el.tolist(),
        'sun_range_km': sun_rng.tolist(),
        'sun_ang_radius_deg': sun_ang.tolist(),
        'earth_az_deg': earth_az.tolist(),
        'earth_el_deg': earth_el.tolist(),
        'earth_range_km': earth_rng.tolist(),
        'earth_ang_radius_deg': earth_ang.tolist(),
        'moon_radius_km': r_moon,
    }

def _topocentric_batch_alt(lat_deg, lon_deg, obs_elev_m, ets, abcorr, frame):
    # Independent Code Path B: J2000 spkpos + pxform + recazl in local ENU frame
    r_moon = float(sp.bodvrd('MOON', 'RADII', 3)[1][0])
    lat_r = math.radians(lat_deg)
    lon_r = math.radians(lon_deg)
    r_obs = r_moon + float(obs_elev_m) / 1000.0
    obs_pos = np.asarray(sp.latrec(r_obs, lon_r, lat_r), dtype=float)

    u_vec = np.array([math.cos(lat_r) * math.cos(lon_r), math.cos(lat_r) * math.sin(lon_r), math.sin(lat_r)])
    e_vec = np.array([-math.sin(lon_r), math.cos(lon_r), 0.0])
    n_vec = np.array([-math.sin(lat_r) * math.cos(lon_r), -math.sin(lat_r) * math.sin(lon_r), math.cos(lat_r)])
    # Rotation from body-fixed frame to local East-North-Up (X=E, Y=N, Z=U)
    # In ENU frame, azimuth clockwise from North (Y): recazl with azccw=False? Check: recazl uses az from +X toward +Y!
    # Wait: in North-West-Up (X=N, Y=-E, Z=U), clockwise from +X (North) toward -Y (+E) corresponds to azccw=False!
    rot_nwu = np.vstack([n_vec, -e_vec, u_vec])

    n = len(ets)
    sun_az = np.empty(n); sun_el = np.empty(n)
    earth_az = np.empty(n); earth_el = np.empty(n)

    for i, et in enumerate(ets):
        et_f = float(et)
        xf = np.asarray(sp.pxform('J2000', frame, et_f), dtype=float)
        vs_j, _ = sp.spkpos('SUN', et_f, 'J2000', abcorr, 'MOON')
        vs_loc = rot_nwu @ (xf @ np.asarray(vs_j, dtype=float) - obs_pos)
        _, az_s, el_s = sp.recazl(vs_loc, False, True)
        sun_az[i] = math.degrees(az_s) % 360.0
        sun_el[i] = math.degrees(el_s)

        ve_j, _ = sp.spkpos('EARTH', et_f, 'J2000', abcorr, 'MOON')
        ve_loc = rot_nwu @ (xf @ np.asarray(ve_j, dtype=float) - obs_pos)
        _, az_e, el_e = sp.recazl(ve_loc, False, True)
        earth_az[i] = math.degrees(az_e) % 360.0
        earth_el[i] = math.degrees(el_e)

    return {
        'sun_az_deg': sun_az.tolist(),
        'sun_el_deg': sun_el.tolist(),
        'earth_az_deg': earth_az.tolist(),
        'earth_el_deg': earth_el.tolist(),
    }

def _frame_matrices_batch(ets, from_frame, to_frame):
    return [np.asarray(sp.pxform(from_frame, to_frame, float(et)), dtype=float).tolist() for et in ets]
")
    .spice_env$py_mod <- reticulate::py
  }

  .spice_env$py_mod$`_load_kernels`(normalizePath(kpaths, winslash = "/"))
  .spice_env$initialized <- TRUE
  .spice_env$spice_dir <- normalizePath(spice_dir, mustWork = FALSE)
  invisible(TRUE)
}

#' Format POSIXct / character UTC timestamps cleanly for SPICE str2et.
format_utc_iso <- function(t_in) {
  if (inherits(t_in, "POSIXt")) {
    return(format(as.POSIXct(t_in, tz = "UTC"), "%Y-%m-%dT%H:%M:%S", tz = "UTC"))
  }
  as.character(t_in)
}

#' Compute hourly (or custom-step) lunar topocentric Sun & Earth ephemeris via SPICE.
get_hourly_ephemeris <- function(lat_deg,
                                 lon_deg,
                                 start_utc,
                                 end_utc,
                                 step_hours = 1,
                                 observer_elev_m = 0,
                                 abcorr = "LT+S",
                                 frame = "MOON_ME",
                                 spice_dir = "data/spice") {
  stopifnot(length(lat_deg) == 1, length(lon_deg) == 1, is.finite(lat_deg), is.finite(lon_deg), step_hours > 0)
  init_spice(spice_dir)

  res <- .spice_env$py_mod$`_topocentric_batch_primary`(
    as.numeric(lat_deg),
    as.numeric(lon_deg),
    as.numeric(observer_elev_m),
    format_utc_iso(start_utc),
    format_utc_iso(end_utc),
    as.numeric(step_hours),
    as.character(abcorr),
    as.character(frame)
  )

  df <- data.frame(
    utc = unlist(res$utc),
    et = as.numeric(unlist(res$et)),
    sun_az_deg = as.numeric(unlist(res$sun_az_deg)),
    sun_el_deg = as.numeric(unlist(res$sun_el_deg)),
    sun_range_km = as.numeric(unlist(res$sun_range_km)),
    sun_ang_radius_deg = as.numeric(unlist(res$sun_ang_radius_deg)),
    earth_az_deg = as.numeric(unlist(res$earth_az_deg)),
    earth_el_deg = as.numeric(unlist(res$earth_el_deg)),
    earth_range_km = as.numeric(unlist(res$earth_range_km)),
    earth_ang_radius_deg = as.numeric(unlist(res$earth_ang_radius_deg)),
    stringsAsFactors = FALSE
  )
  attr(df, "lat_deg") <- lat_deg
  attr(df, "lon_deg") <- lon_deg
  attr(df, "observer_elev_m") <- observer_elev_m
  attr(df, "abcorr") <- abcorr
  attr(df, "frame") <- frame
  attr(df, "moon_radius_km") <- as.numeric(res$moon_radius_km)
  df
}

#' Independent Code Path B ephemeris evaluator (J2000 spkpos + pxform + recazl).
get_ephemeris_alt_path <- function(lat_deg,
                                   lon_deg,
                                   et_vec,
                                   observer_elev_m = 0,
                                   abcorr = "LT+S",
                                   frame = "MOON_ME",
                                   spice_dir = "data/spice") {
  init_spice(spice_dir)
  res <- .spice_env$py_mod$`_topocentric_batch_alt`(
    as.numeric(lat_deg),
    as.numeric(lon_deg),
    as.numeric(observer_elev_m),
    as.list(unname(as.numeric(et_vec))),
    as.character(abcorr),
    as.character(frame)
  )
  data.frame(
    et = as.numeric(et_vec),
    sun_az_deg = as.numeric(unlist(res$sun_az_deg)),
    sun_el_deg = as.numeric(unlist(res$sun_el_deg)),
    earth_az_deg = as.numeric(unlist(res$earth_az_deg)),
    earth_el_deg = as.numeric(unlist(res$earth_el_deg)),
    stringsAsFactors = FALSE
  )
}

#' Pure-R IAU 2015 Working Group rotation matrix (ICRF/J2000 -> Moon Mean Earth)
#' reading all polynomial and nutation coefficients directly from pck00010.tpc via SPICE pool.
iau2015_moon_matrix_r <- function(et_sec, spice_dir = "data/spice") {
  init_spice(spice_dir)
  c_iau <- .spice_env$py_mod$`_get_iau_moon_constants`()
  p_ra <- as.numeric(c_iau$pole_ra)
  p_dec <- as.numeric(c_iau$pole_dec)
  p_pm <- as.numeric(c_iau$pm)
  n_ra <- as.numeric(c_iau$nut_ra)
  n_dec <- as.numeric(c_iau$nut_dec)
  n_pm <- as.numeric(c_iau$nut_pm)
  ang_mat <- c_iau$angles
  if (!is.matrix(ang_mat)) {
    ang_mat <- matrix(as.numeric(ang_mat), nrow = 13, ncol = 2, byrow = TRUE)
  }

  d <- et_sec / 86400.0
  t_cen <- d / 36525.0
  e_deg <- ang_mat[, 1] + ang_mat[, 2] * t_cen
  e_rad <- e_deg * pi / 180.0

  alpha_deg <- p_ra[1] + p_ra[2] * t_cen + p_ra[3] * t_cen^2 + sum(n_ra * sin(e_rad))
  delta_deg <- p_dec[1] + p_dec[2] * t_cen + p_dec[3] * t_cen^2 + sum(n_dec * cos(e_rad))
  w_deg <- p_pm[1] + p_pm[2] * d + p_pm[3] * d^2 + sum(n_pm * sin(e_rad))

  rz <- function(a) {
    ca <- cos(a); sa <- sin(a)
    matrix(c(ca, sa, 0, -sa, ca, 0, 0, 0, 1), nrow = 3, byrow = TRUE)
  }
  rx <- function(a) {
    ca <- cos(a); sa <- sin(a)
    matrix(c(1, 0, 0, 0, ca, sa, 0, -sa, ca), nrow = 3, byrow = TRUE)
  }

  phi_a <- (alpha_deg + 90.0) * pi / 180.0
  theta_d <- (90.0 - delta_deg) * pi / 180.0
  w_rad <- w_deg * pi / 180.0

  # SPICE standard body-fixed IAU orientation: Rz(W) * Rx(90 - delta) * Rz(alpha + 90)
  rz(w_rad) %*% rx(theta_d) %*% rz(phi_a)
}

#' Compare SPICE ephemeris rotation frames (MOON_ME, IAU_MOON) against pure-R IAU 2015 model.
validate_iau2015_ephemeris <- function(utc_epochs, spice_dir = "data/spice") {
  init_spice(spice_dir)
  ets <- unname(vapply(format_utc_iso(utc_epochs), function(u) as.numeric(.spice_env$py_mod$sp$str2et(u)), numeric(1), USE.NAMES = FALSE))
  mats_me <- .spice_env$py_mod$`_frame_matrices_batch`(as.list(ets), "J2000", "MOON_ME")
  mats_iau <- .spice_env$py_mod$`_frame_matrices_batch`(as.list(ets), "J2000", "IAU_MOON")

  rot_angle_deg <- function(r1, r2) {
    tr <- sum(diag(r1 %*% t(r2)))
    val <- min(max((tr - 1.0) / 2.0, -1.0), 1.0)
    acos(val) * 180.0 / pi
  }

  diff_iau_r <- numeric(length(ets))
  diff_me_iau <- numeric(length(ets))
  for (i in seq_along(ets)) {
    r_me <- matrix(as.numeric(unlist(mats_me[[i]])), nrow = 3, byrow = TRUE)
    r_iau_sp <- matrix(as.numeric(unlist(mats_iau[[i]])), nrow = 3, byrow = TRUE)
    r_iau_r <- iau2015_moon_matrix_r(ets[i], spice_dir)
    diff_iau_r[i] <- rot_angle_deg(r_iau_sp, r_iau_r)
    diff_me_iau[i] <- rot_angle_deg(r_me, r_iau_r)
  }

  data.frame(
    utc = format_utc_iso(utc_epochs),
    et = ets,
    iau_spice_vs_r_deg = diff_iau_r,
    moon_me_vs_iau2015_deg = diff_me_iau,
    stringsAsFactors = FALSE
  )
}
