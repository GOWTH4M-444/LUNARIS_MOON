# Isolated unit + LOLA 80 m verification tests for R/terrain.R
source("R/terrain.R")

cat("=== 1. Analytical Spherical Geometry Verification ===\n")
# Create a synthetic 80 m raster on the Moon (IAU_2015:30135) with an exact conical ridge
# around (lat=-89, lon=0) at surface arc distance 40 km and height +1000 m over a flat z=0 sphere.
crs_moon <- "+proj=stere +lat_0=-90 +lon_0=0 +k=1 +x_0=0 +y_0=0 +R=1737400 +units=m +no_defs"

# 200 km x 200 km synthetic DEM centered on South Pole at 80 m resolution
synth <- terra::rast(xmin = -160000, xmax = 160000, ymin = -160000, ymax = 160000, res = 80, crs = crs_moon)
r_moon <- get_moon_radius_m(synth)

# Test bilinear interpolation parity against terra::extract on a tilted analytical plane z = 0.01*x - 0.005*y
xy_grid <- terra::crds(synth, df = TRUE)
terra::values(synth) <- 0.01 * xy_grid$x - 0.005 * xy_grid$y
test_pts <- cbind(x = c(-1234.5, 4567.8, 0.0, 25010.2), y = c(987.6, -2345.1, 0.0, 14320.7))
ref_ext <- terra::extract(synth, test_pts, method = "bilinear")[, 1]
mat <- terra::as.matrix(synth, wide = TRUE)
fast_ext <- bilinear_matrix_interp(mat, as.vector(terra::ext(synth)), terra::res(synth), test_pts[, 1], test_pts[, 2])
max_interp_diff <- max(abs(ref_ext - fast_ext))
cat(sprintf("Bilinear matrix vs terra::extract max diff: %.3e m\n", max_interp_diff))
stopifnot(is.finite(max_interp_diff), max_interp_diff < 1e-8)

# Test exact flat-sphere horizon at South Pole: for flat z=0 sphere, horizon at distance d=150 km is -psi/2
terra::values(synth) <- 0
flat_hor <- compute_horizon(synth, lat_deg = -90, lon_deg = 0, radius_km = 150, observer_height_m = 0, step_m = 80)
# First sample at step_m=80 m has highest elevation (-psi_min/2 = -80 / (2*1737400) rad)
expected_first_deg <- -(80 / (2 * r_moon)) * 180 / pi
flat_err <- max(abs(flat_hor$skyline$horizon_deg - expected_first_deg))
cat(sprintf("Flat sphere analytical horizon err: %.6f deg (expected %.6f deg)\n", flat_err, expected_first_deg))
stopifnot(flat_err < 1e-4)

# Test analytical raised ring at 40 km radius around South Pole, height +2000 m
rad_xy <- sqrt(xy_grid$x^2 + xy_grid$y^2)
# Distance along stereographic plane corresponding to spherical arc s = 40000 m from pole
psi_ring <- 40000 / r_moon
rho_ring <- 2 * r_moon * tan(psi_ring / 2)
z_ring <- ifelse(abs(rad_xy - rho_ring) <= 120, 2000, 0)
terra::values(synth) <- z_ring
ring_hor <- compute_horizon(synth, lat_deg = -90, lon_deg = 0, radius_km = 150, observer_height_m = 0, step_m = 80)
expected_ring_deg <- atan2((r_moon + 2000) * cos(psi_ring) - r_moon, (r_moon + 2000) * sin(psi_ring)) * 180 / pi
ring_err <- max(abs(ring_hor$skyline$horizon_deg - expected_ring_deg))
cat(sprintf("Ring DEM analytical horizon: mean=%.4f deg, expected=%.4f deg, max_err=%.4f deg\n",
            mean(ring_hor$skyline$horizon_deg), expected_ring_deg, ring_err))
stopifnot(ring_err < 0.05)

# Test analytical tilted plane slope with scale correction at lat = -85 deg: z = tan(10 deg) * true_x
k85 <- polar_scale_factor(-85, synth)
# Map plane slope such that true slope = 10 deg -> dz/dx_map = tan(10 deg) / k85
terra::values(synth) <- (tan(10 * pi / 180) / k85) * xy_grid$x
slp_test <- compute_local_slope(synth, lat_deg = -85, lon_deg = 0, radius_m = 1000)
cat(sprintf("Analytical 10-deg slope test: mean=%.4f deg (n_valid=%d, expected ~491 at 80m)\n",
            slp_test$mean_slope_deg, slp_test$n_valid))
stopifnot(abs(slp_test$mean_slope_deg - 10) < 0.05)

cat("\n=== 2. Real LOLA 80 m DEM Verification (Mons Mouton from USGS Shapefile) ===\n")
mm_shp <- terra::vect("data/usgs/Mons_Mouton/Mons_Mouton/Mons_Mouton_PolarLGRS_ACC_1km_S_Grid.shp")
mm_ll <- terra::crds(terra::project(terra::centroids(mm_shp), "+proj=longlat +R=1737400 +no_defs"))
sample_lon <- mean(mm_ll[, 1])
sample_lat <- mean(mm_ll[, 2])
cat(sprintf("Mons Mouton centroid from USGS shapefile: lat=%.5f deg, lon=%.5f deg\n", sample_lat, sample_lon))

dem <- load_lunar_raster("data/lola/LDEM_80S_80MPP_ADJ.TIF")

# Verify fast polar stereographic analytical projection against terra::project across 4 quadrants
q_lat <- c(-85, -85, -85, -85)
q_lon <- c(0, 90, 180, -90)
q_tri <- lapply(seq_along(q_lat), function(i) moon_surface_triad(q_lat[i], q_lon[i])$U)
q_proj_fast <- project_sphere_vectors_to_xy(
  sapply(q_tri, `[`, 1), sapply(q_tri, `[`, 2), sapply(q_tri, `[`, 3), dem
)
q_proj_terra <- latlon_to_xy(q_lat, q_lon, dem)
proj_err <- max(abs(q_proj_fast$x_m - q_proj_terra$x_m), abs(q_proj_fast$y_m - q_proj_terra$y_m))
cat(sprintf("4-quadrant stereographic fast vs terra::project max diff: %.3e m\n", proj_err))
stopifnot(is.finite(proj_err), proj_err < 1e-6)

t0 <- proc.time()[3]
mm_slope <- compute_local_slope(dem, lat_deg = sample_lat, lon_deg = sample_lon, radius_m = 1000)
t_slp <- proc.time()[3] - t0
cat(sprintf("LOLA 80 m 1 km slope window (%.2fs): n_cells=%d, n_valid=%d, n_na=%d, mean=%.3f deg, median=%.3f deg, p95=%.3f deg, frac<8deg=%.2f%%\n",
            t_slp, mm_slope$n_cells_in_circle, mm_slope$n_valid, mm_slope$n_na,
            mm_slope$mean_slope_deg, mm_slope$median_slope_deg, mm_slope$p95_slope_deg,
            100 * mean(mm_slope$slopes_deg < 8)))

t1 <- proc.time()[3]
mm_hor <- compute_horizon(dem, lat_deg = sample_lat, lon_deg = sample_lon, radius_km = 150, observer_height_m = 0)
t_hor <- proc.time()[3] - t1
cat(sprintf("LOLA 80 m 360-deg horizon out to 150 km (%.2fs): ground_elev=%.2f m, min=%.3f deg, mean=%.3f deg, max=%.3f deg, min_ray_cov=%.3f\n",
            t_hor, mm_hor$ground_elev_m,
            min(mm_hor$skyline$horizon_deg), mean(mm_hor$skyline$horizon_deg), max(mm_hor$skyline$horizon_deg),
            min(mm_hor$skyline$ray_coverage_frac)))

print(head(mm_hor$skyline, 8))
out_plot <- "tests/mons_mouton_horizon_test.png"
plot_horizon(mm_hor, output_png = out_plot)
cat("Saved horizon plot:", out_plot, "\n")
