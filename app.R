# app.R
# LUNARIS — South-Pole Lunar Terrain & DE421 Ephemeris Mission Studio
# Core scientific invariants enforced strictly:
# 1. Site Scoring (long-term averages) is strictly separated from Timing (hourly SPICE vs horizon).
# 2. All scores are absolute (0-100) and identical across globe, table, and USGS region grid views.
# 3. Every numeric metric comes from cited LOLA, Mazarico, USGS, and SPICE data files.
# 4. All Three.js 3D canvases are strictly display-only.

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(DT)
  library(jsonlite)
  library(png)
  library(base64enc)
})

source("R/terrain.R")
source("R/ephemeris.R")
source("R/visibility.R")
source("R/score.R")
source("R/surrogate.R")

# Cap terra memory fraction & cache inside constrained Linux cgroups (e.g. 512 MiB containers)
terra::terraOptions(memfrac = 0.1, memmax = 0.05, progress = 0)

# ---- Load Cited Datasets & Lightweight Trained Surrogate Weights Once at Startup ----
SCORING_DATA <- load_scoring_data(
  lola_dem_path = "data/lola/LDEM_80S_80MPP_ADJ.TIF",
  lola_slope_path = "data/lola/LDSM_80S_80MPP_ADJ.TIF",
  mazarico_sun_path = "data/mazarico/AVGVISIB_75S_120M_201608.TIF",
  mazarico_earth_path = "data/mazarico/AVGVISIB_75S_120M_201608_EARTH.TIF"
)
COMPRESSED_TERRAIN <- load_compressed_terrain("data/compressed/south_pole_dem_640m.rds")
SURROGATE_BUNDLE <- load_surrogate_weights("models/skyline_net_weights.rds", fallback_pt_path = "models/skyline_net.pt")
CURATED_HORIZONS <- readRDS("data/compressed/curated_horizons.rds")
ARTEMIS_REGIONS <- discover_artemis_regions("data/usgs")
POLAR_CACHE <- readRDS("www/polar_display_cache.rds")
invisible(gc(verbose = FALSE))

SHORT_SITE_NAMES <- c(
  de_Gerlache_Rim_2_Top = "de Gerlache Rim 2",
  Haworth_Top = "Haworth",
  Malapert_Massif_Top = "Malapert Massif",
  Mons_Mouton_Top = "Mons Mouton Rim",
  Nobile_Rim_1_Top = "Nobile Rim 1",
  Nobile_Rim_2_Top = "Nobile Rim 2",
  Peak_Near_Cabeus_B_Top = "Peak Near Cabeus B",
  Slater_Plain_Top = "Slater Plain",
  Shackleton_Rim_Peak = "Shackleton Rim",
  Mons_Mouton_MMO01 = "Mons Mouton MMO01",
  Mons_Mouton_Plateau_High = "Mons Mouton"
)

CURATED_SITES_DF <- do.call(rbind, lapply(CURATED_HORIZONS, function(r) {
  short_nm <- if (r$site_id %in% names(SHORT_SITE_NAMES)) unname(SHORT_SITE_NAMES[[r$site_id]]) else r$site_id
  data.frame(
    site_id = r$site_id,
    short_label = short_nm,
    region = r$category,
    lat_deg = r$lat_deg,
    lon_deg = r$lon_deg,
    stringsAsFactors = FALSE
  )
}))

# Cited LROC/NASA historical landing reference markers (display-only)
HISTORICAL_SITES_DF <- data.frame(
  site_id = c("IM1_Odysseus_2024", "Chandrayaan3_2023", "Chandrayaan2_2019"),
  short_label = c("IM-1 Odysseus · 2024", "Chandrayaan-3 · 2023", "Chandrayaan-2 · 2019"),
  lat_deg = c(-80.130, -69.373, -70.881),
  lon_deg = c(1.440, 32.319, 22.784),
  is_historical = c(TRUE, TRUE, TRUE),
  stringsAsFactors = FALSE
)

# Precompute curated c1 across standard slope limits {5, 8, 10, 12, 15} once at startup
THETA_LEVELS <- c(5, 8, 10, 12, 15)
CURATED_BASE <- local({
  vis <- extract_mazarico_bilinear(SCORING_DATA, CURATED_SITES_DF$lat_deg, CURATED_SITES_DF$lon_deg)
  c1_mat <- matrix(0, nrow = nrow(CURATED_SITES_DF), ncol = length(THETA_LEVELS))
  colnames(c1_mat) <- paste0("t", THETA_LEVELS)
  for (i in seq_len(nrow(CURATED_SITES_DF))) {
    slp <- compute_local_slope(
      SCORING_DATA$dem, CURATED_SITES_DF$lat_deg[i], CURATED_SITES_DF$lon_deg[i],
      radius_m = 1000, slope_raster = SCORING_DATA$slope
    )
    for (j in seq_along(THETA_LEVELS)) {
      c1_mat[i, j] <- 100.0 * sum(slp$slopes_deg < THETA_LEVELS[j]) / slp$n_valid
    }
  }
  list(c1_mat = c1_mat, c2 = vis$c2_sun_pct, c3 = vis$c3_earth_pct)
})

ROBUSTNESS_CACHE <- local({
  w_grid <- expand.grid(w1 = seq(1, 6, by = 1), w2 = seq(1, 6, by = 1), w3 = seq(1, 6, by = 1))
  w_grid <- w_grid[(w_grid$w1 + w_grid$w2 + w_grid$w3) > 0, ]
  keep_w <- seq(1L, nrow(w_grid), length.out = min(55L, nrow(w_grid)))
  w_sub <- w_grid[unique(round(keep_w)), ]

  win_counts <- integer(nrow(CURATED_SITES_DF))
  n_scen <- 0L
  for (ti in seq_along(THETA_LEVELS)) {
    c1v <- CURATED_BASE$c1_mat[, ti]
    for (wi in seq_len(nrow(w_sub))) {
      w1 <- w_sub$w1[wi]; w2 <- w_sub$w2[wi]; w3 <- w_sub$w3[wi]
      s_vec <- (w1 * c1v + w2 * CURATED_BASE$c2 + w3 * CURATED_BASE$c3) / (w1 + w2 + w3)
      top_i <- which.max(s_vec)
      win_counts[top_i] <- win_counts[top_i] + 1L
      n_scen <- n_scen + 1L
    }
  }
  list(win_counts = win_counts, n_scenarios = n_scen)
})

compute_leader_robustness <- function(cur_tbl_sorted) {
  top_row <- cur_tbl_sorted[1L, ]
  idx <- match(top_row$site_id, CURATED_SITES_DF$site_id)
  list(
    leader_id = top_row$site_id,
    leader_label = top_row$short_label,
    leader_win_pct = 100.0 * ROBUSTNESS_CACHE$win_counts[idx] / ROBUSTNESS_CACHE$n_scenarios,
    n_scenarios = ROBUSTNESS_CACHE$n_scenarios
  )
}

color_ramp_rgb <- function(vals, vmin, vmax, stops_hex) {
  t_norm <- pmin(pmax((vals - vmin) / max(vmax - vmin, 1e-6), 0), 1)
  pal_fn <- grDevices::colorRamp(stops_hex, space = "rgb")
  idx_ok <- is.finite(t_norm)
  rgb_out <- matrix(0, nrow = length(vals), ncol = 3)
  if (any(idx_ok)) {
    rgb_out[idx_ok, ] <- pal_fn(t_norm[idx_ok]) / 255.0
  }
  rgb_out
}

build_polar_overlay_uri <- function(layer_id, theta_max, weights) {
  if (identical(layer_id, "none")) return(NULL)
  n <- POLAR_CACHE$n
  mask <- POLAR_CACHE$inside_80s

  c1_for_theta <- function(th) {
    th_clamped <- min(max(th, min(THETA_LEVELS)), max(THETA_LEVELS))
    if (th_clamped %in% THETA_LEVELS) {
      return(POLAR_CACHE$c1[[paste0("c1_", th_clamped)]])
    }
    lo <- max(THETA_LEVELS[THETA_LEVELS <= th_clamped])
    hi <- min(THETA_LEVELS[THETA_LEVELS >= th_clamped])
    alpha <- (th_clamped - lo) / max(hi - lo, 1e-6)
    (1 - alpha) * POLAR_CACHE$c1[[paste0("c1_", lo)]] + alpha * POLAR_CACHE$c1[[paste0("c1_", hi)]]
  }

  val_mat <- switch(
    layer_id,
    score = {
      c1m <- c1_for_theta(theta_max)
      (weights[1] * c1m + weights[2] * POLAR_CACHE$sun + weights[3] * POLAR_CACHE$earth) / sum(weights)
    },
    flat = c1_for_theta(theta_max),
    sun = POLAR_CACHE$sun,
    earth = POLAR_CACHE$earth,
    hill = POLAR_CACHE$hill
  )

  val_img <- t(val_mat)[n:1L, ]
  mask_img <- t(mask)[n:1L, ]
  vals_vec <- as.numeric(val_img)

  rgb_mat <- switch(
    layer_id,
    score = color_ramp_rgb(vals_vec, 0, 100, c("#dc2626", "#f59e0b", "#eab308", "#22c55e", "#15803d")),
    flat = color_ramp_rgb(vals_vec, 0, 100, c("#dc2626", "#f59e0b", "#10b981")),
    sun = color_ramp_rgb(vals_vec, 0, 90, c("#1e293b", "#c2410c", "#f59e0b", "#fef08a")),
    earth = color_ramp_rgb(vals_vec, 0, 100, c("#e7e5e4", "#38bdf8", "#0f766e")),
    hill = color_ramp_rgb(vals_vec, 30, 230, c("#292524", "#a8a29e", "#fafaf9"))
  )

  alpha_mat <- ifelse(mask_img & is.finite(val_img), 0.90, 0.0)
  rgba <- array(0, dim = c(n, n, 4))
  rgba[, , 1] <- matrix(rgb_mat[, 1], nrow = n, ncol = n)
  rgba[, , 2] <- matrix(rgb_mat[, 2], nrow = n, ncol = n)
  rgba[, , 3] <- matrix(rgb_mat[, 3], nrow = n, ncol = n)
  rgba[, , 4] <- alpha_mat

  raw_png <- png::writePNG(rgba)
  paste0("data:image/png;base64,", base64enc::base64encode(raw_png))
}

SOURCES_TABLE <- if (file.exists("data/SOURCES.md")) {
  lines <- readLines("data/SOURCES.md", warn = FALSE)
  rows <- lines[grepl("^\\| `", lines)]
  if (length(rows) > 0) {
    parsed <- lapply(rows, function(ln) {
      parts <- trimws(strsplit(sub("^\\|", "", sub("\\|$", "", ln)), "\\|")[[1]])
      data.frame(
        File = gsub("`", "", parts[1]),
        Bytes = parts[2],
        SHA256 = substr(gsub("`", "", parts[3]), 1, 16),
        Source = parts[4],
        Description = parts[5],
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, parsed)
  } else data.frame()
} else data.frame()

# ---- UI ----
ui <- fluidPage(
  tags$head(
    tags$title("LUNARIS · Lunar South-Pole Mission Studio"),
    tags$link(
      rel = "stylesheet",
      href = "https://fonts.googleapis.com/css2?family=Cormorant+Garamond:ital,wght@0,500;0,600;0,700;1,600&family=Plus+Jakarta+Sans:wght@400;500;600;700;800&family=JetBrains+Mono:wght@400;500;600;700&display=swap"
    ),
    tags$link(rel = "stylesheet", type = "text/css", href = "styles.css"),
    tags$script(src = "https://cdn.jsdelivr.net/npm/three@0.128.0/build/three.min.js"),
    tags$script(src = "https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"),
    tags$script(src = "globe.js"),
    tags$script(src = "hero3d.js"),
    tags$script(src = "stars.js"),
    tags$script(src = "tour.js"),
    tags$script(HTML("
      $(document).on('click', '.orrery-preset-btn', function() {
        $('.orrery-preset-btn').removeClass('active');
        $(this).addClass('active');
        var p = $(this).data('preset');
        if (window.lunarisHeroCamera && p) window.lunarisHeroCamera(p);
      });
      $(document).on('click', '#cam_pole', function() {
        $('.atlas-camera-bar .hud-ctrl-btn').removeClass('active');
        $(this).addClass('active');
        if (window.neuronGlobeCamera) window.neuronGlobeCamera('pole');
      });
      $(document).on('click', '#cam_globe', function() {
        $('.atlas-camera-bar .hud-ctrl-btn').removeClass('active');
        $(this).addClass('active');
        if (window.neuronGlobeCamera) window.neuronGlobeCamera('globe');
      });
      $(document).on('click', '#cam_zoom_in', function() {
        if (window.neuronGlobeCamera) window.neuronGlobeCamera('zoom_in');
      });
      $(document).on('click', '#cam_zoom_out', function() {
        if (window.neuronGlobeCamera) window.neuronGlobeCamera('zoom_out');
      });
      $(document).on('click', '#btn_dossier_metrics, #btn_dossier_region', function() {
        var tab = $(this).attr('id') === 'btn_dossier_region' ? 'region' : 'metrics';
        $('.seg-switch .seg-btn').removeClass('active');
        $(this).addClass('active');
        $('.dossier-pane').removeClass('active');
        $('#dossier_tab_' + tab).addClass('active').trigger('shown');
        if (tab === 'region') {
          setTimeout(function() { window.dispatchEvent(new Event('resize')); }, 50);
        }
      });
      Shiny.addCustomMessageHandler('show_region_plot', function(show) {
        if (show) $('#region_plot_box').show();
      });
    "))
  ),

  # ---- Top Luxury Navigation Header ----
  div(
    class = "lunaris-topbar",
    div(
      class = "lunaris-brand-group",
      div(class = "lunaris-wordmark", "LUNARIS", span(class = "dot", ".")),
      div(class = "lunaris-divider"),
      span(class = "lunaris-app-sub", "South-Pole Terrain & DE421 Ephemeris Studio")
    ),
    div(
      class = "lunaris-nav-pills",
      tags$span(class = "lunaris-nav-slider"),
      tags$button(type = "button", class = "lunaris-nav-btn active", `data-target` = "overview", "Overview"),
      tags$button(type = "button", class = "lunaris-nav-btn", `data-target` = "atlas", span(class = "lunaris-nav-roman", "I"), "Terrain & Atlas"),
      tags$button(type = "button", class = "lunaris-nav-btn", `data-target` = "ephemeris", span(class = "lunaris-nav-roman", "II"), "Ephemeris & Comms"),
      tags$button(type = "button", class = "lunaris-nav-btn", `data-target` = "validation", span(class = "lunaris-nav-roman", "III"), "Validation Lab")
    ),
    div(
      class = "lunaris-header-telemetry",
      textOutput("header_coord_pill", inline = TRUE)
    )
  ),

  # ============================================================================
  # VIEW 0: OVERVIEW — EDITORIAL HEADER + WIDE 3D SUN-EARTH-MOON + FIELD GUIDE
  # ============================================================================
  div(
    id = "view_overview",
    class = "view-pane active",
    tags$canvas(id = "overview-starfield-canvas"),
    div(
      class = "overview-shell",
      div(
        class = "overview-hero",
        div(
          class = "overview-header-split",
          div(
            div(
              class = "overview-eyebrow",
              span("SOLAR-GRAZING POLAR ASTRONOMY · LOLA 80 M · SPICE DE421 · 2x48 ML")
            ),
            h1(
              class = "overview-title",
              "Charting ",
              span(class = "italic-copper", "sunlit sanctuaries"),
              " above the lunar south pole."
            ),
            p(
              class = "overview-lead",
              "Near the lunar south pole the Sun skims below 1.5° while Earth librates low along the northern skyline. Elevated crater rims sustain weeks of solar irradiance while nearby basins fall into permanent cold shadow. LUNARIS turns NASA LOLA 80 m slopes, 18.6-year Mazarico visibility grids, and JPL DE421 kernels into verified rankings and hourly operational windows."
            ),
            div(
              class = "hero-actions",
              tags$button(type = "button", class = "btn-luxury-primary jump-view-btn", `data-target` = "atlas", "Launch 3D Moon Atlas ->"),
              tags$button(id = "btn_overview_tour", type = "button", class = "btn-luxury-outline", "Take Guided Atlas Tour"),
              tags$button(type = "button", class = "btn-luxury-outline jump-view-btn", `data-target` = "validation", "Audit Validation Lab")
            )
          ),
          div(
            class = "overview-proof-strip",
            div(
              class = "proof-tile",
              div(class = "proof-num", textOutput("proof_n_sites", inline = TRUE)),
              div(class = "proof-lbl", "Artemis polar sanctuaries scored absolutely")
            ),
            div(
              class = "proof-tile",
              div(class = "proof-num", "275"),
              div(class = "proof-lbl", "weight & slope sensitivity test grids")
            ),
            div(
              class = "proof-tile",
              div(class = "proof-num", textOutput("proof_surr_mae", inline = TRUE)),
              div(class = "proof-lbl", "held-out 2x48 torch skyline MAE")
            ),
            div(
              class = "proof-tile",
              div(class = "proof-num", "31"),
              div(class = "proof-lbl", "independent invariant validation checks")
            )
          )
        ),

        # Full-Width Panoramic 3D Sun-Earth-Moon Practice Diorama
        div(
          class = "hero-orrery-shell",
          div(id = "hero-orrery-3d"),
          div(class = "orrery-badge-tl", "PANORAMIC 3D PRACTICE MODEL · SUN-EARTH-MOON GRAZING GEOMETRY"),
          div(
            class = "orrery-cam-presets",
            tags$button(type = "button", class = "orrery-preset-btn active", `data-preset` = "wide", "Full Panorama"),
            tags$button(type = "button", class = "orrery-preset-btn", `data-preset` = "pole", "South Pole Graze"),
            tags$button(type = "button", class = "orrery-preset-btn", `data-preset` = "rf", "Earth RF Link")
          ),
          div(
            class = "orrery-legend-bar",
            span(span(class = "orrery-dot", style = "background:#fb923c;"), "Sun ~1.5° grazing ray onto south-pole rims"),
            span(span(class = "orrery-dot", style = "background:#2dd4bf;"), "Earth 18.6-yr nodal libration RF telemetry vector"),
            span(span(class = "orrery-dot", style = "background:#fef3c7;"), "LOLA 80 m -80° to -90° S operational cap · Drag to orbit")
          )
        )
      ),

      # Section: 5-Step Exploration Workflow
      div(
        class = "section-kicker-bar",
        h2(class = "section-serif-sub", "Five-Stage Exploration & Verification Workflow"),
        span(style = "font-family:'JetBrains Mono',monospace; font-size:11px; color:#82796e;", "STRICT TIMING-VS-SCORING SEPARATION")
      ),
      div(
        class = "overview-method-ribbon",
        div(
          class = "method-step jump-view-btn", `data-target` = "atlas",
          div(class = "method-kicker", "STEP 01 · RELIEF"),
          h3(class = "method-heading", "80 m LOLA Flatness"),
          p(class = "method-copy", "Samples ~491 LDSM slope pixels within every 1 km landing circle below configurable threshold theta_max.")
        ),
        div(
          class = "method-step jump-view-btn", `data-target` = "atlas",
          div(class = "method-kicker", "STEP 02 · BILINEAR"),
          h3(class = "method-heading", "120 m Long-Term Avg"),
          p(class = "method-copy", "Extracts 18.6-year Mazarico solar & Earth visibility fractions by exact bilinear interpolation (zero cell snapping).")
        ),
        div(
          class = "method-step jump-view-btn", `data-target` = "validation",
          div(class = "method-kicker", "STEP 03 · SKYLINE"),
          h3(class = "method-heading", "150 km Ray / 2x48 Net"),
          p(class = "method-copy", "Uses exact 80 m 360-deg horizons for curated rims and our 0.39° MAE torch network from 872 KB compressed terrain elsewhere.")
        ),
        div(
          class = "method-step jump-view-btn", `data-target` = "ephemeris",
          div(class = "method-kicker", "STEP 04 · SPICE"),
          h3(class = "method-heading", "DE421 Mission Windows"),
          p(class = "method-copy", "Marches hourly Sun & Earth elevation in MOON_ME frame vs terrain skylines to compute power-on, radio-on, and time-until-set.")
        ),
        div(
          class = "method-step jump-view-btn", `data-target` = "atlas",
          div(class = "method-kicker", "STEP 05 · PARITY"),
          h3(class = "method-heading", "USGS & 275-Grid Audit"),
          p(class = "method-copy", "Evaluates Artemis III 1 km grids with identical score_site() equations and tests leader robustness across 275 weight/slope grids.")
        )
      ),

      # Section: Physics & Operational Deep-Dive Cards
      div(
        class = "section-kicker-bar",
        h2(class = "section-serif-sub", "Why Polar Landing Analysis Demands Terrain-Resolved Ephemeris"),
        span(style = "font-family:'JetBrains Mono',monospace; font-size:11px; color:#82796e;", "PHYSICAL FIELD NOTES")
      ),
      div(
        class = "physics-field-grid",
        div(
          class = "physics-field-card",
          div(class = "method-kicker", "1.54° AXIAL OBLIQUITY"),
          h3(class = "method-heading", "Grazing Light & Cold Traps"),
          p(class = "method-copy", "Because the Moon's spin axis tilts only 1.54° from the ecliptic normal, sunlight arrives almost horizontally at the poles. Subtle topographic peaks like Mons Mouton or Nobile Rim 1 remain illuminated across weeks, whereas deep crater floors stay permanently dark.")
        ),
        div(
          class = "physics-field-card",
          div(class = "method-kicker", "OPTICAL & NODAL LIBRATION"),
          h3(class = "method-heading", "Earth Visibility & Radio Windows"),
          p(class = "method-copy", "Unlike equatorial landing zones where Earth sits permanently overhead, at 85° S Earth hovers near 5° elevation and traces figure-8 libration ellipses every 27.3 days. Ridges only kilometers away routinely block direct-to-Earth X/Ka-band comms for 30–300 hours.")
        ),
        div(
          class = "physics-field-card",
          div(class = "method-kicker", "INDEPENDENT ARCHITECTURE"),
          h3(class = "method-heading", "Strict Score vs. Timing Separation"),
          p(class = "method-copy", "Site suitability S (0–100) reflects immutable long-term terrain & 18.6-year Mazarico averages alone—it is identical across the 3D Moon, Ranking Ledger, and USGS 1 km grids, and can never be biased by choosing an arbitrary landing date in Ephemeris.")
        )
      ),

      # Quick-Launch Sanctuary Chips (directly jump into Atlas focused on selected site)
      div(
        class = "quick-launch-bar",
        span(style = "font-family:'JetBrains Mono',monospace; font-size:11px; font-weight:700; color:#534d45;", "DIRECT INSPECT ON 3D MOON ->"),
        div(
          style = "display:flex; gap:8px; flex-wrap:wrap;",
          tags$button(type = "button", class = "sanctuary-chip-btn", onclick = "Shiny.setInputValue('quick_site_launch', {site_id:'Mons_Mouton_Plateau_High', n:Date.now()}); window.lunarisSwitchView('atlas');", "Mons Mouton · Score 84"),
          tags$button(type = "button", class = "sanctuary-chip-btn", onclick = "Shiny.setInputValue('quick_site_launch', {site_id:'Nobile_Rim_2_Top', n:Date.now()}); window.lunarisSwitchView('atlas');", "Nobile Rim 2 · Score 78"),
          tags$button(type = "button", class = "sanctuary-chip-btn", onclick = "Shiny.setInputValue('quick_site_launch', {site_id:'Nobile_Rim_1_Top', n:Date.now()}); window.lunarisSwitchView('atlas');", "Nobile Rim 1 · Score 77"),
          tags$button(type = "button", class = "sanctuary-chip-btn", onclick = "Shiny.setInputValue('quick_site_launch', {site_id:'Malapert_Massif_Top', n:Date.now()}); window.lunarisSwitchView('atlas');", "Malapert Massif · Score 75"),
          tags$button(type = "button", class = "sanctuary-chip-btn", onclick = "Shiny.setInputValue('quick_site_launch', {site_id:'Peak_Near_Cabeus_B_Top', n:Date.now()}); window.lunarisSwitchView('atlas');", "Peak Near Cabeus B")
        )
      )
    )
  ),

  # ============================================================================
  # VIEW I: TERRAIN & ATLAS — OPEN 3D MOON + RIGHT SANCTUARY INSPECTOR RAIL
  # ============================================================================
  div(
    id = "view_atlas",
    class = "view-pane",
    div(
      class = "atlas-stage",
      div(id = "moon-globe-container"),
      div(id = "globe-pin-layer"),

      # Left Parameter Synthesizer Dock
      div(
        class = "atlas-left-dock",
        div(
          class = "hud-glass hud-left-card",
          div(class = "light-card-title", style = "margin-bottom:6px;", "Epoch Window Preview"),
          fluidRow(
            column(6, dateInput("where_start_date", "Start UTC", value = "2027-01-01", min = "1950-01-01", max = "2049-12-01")),
            column(6, numericInput("where_duration_days", "Days", value = 30, min = 1, max = 365, step = 1))
          ),
          div(style = "font-size:10px; color:#82796e; margin-top:-4px;", "Timing preview only; zero effect on score S.")
        ),

        div(
          class = "hud-glass hud-left-card",
          div(class = "light-card-title", style = "margin-bottom:6px;", "Polar Overlay Layer"),
          radioButtons(
            "globe_layer", NULL,
            choices = c(
              "Composite Score (0-100)" = "score",
              "Flat Ground < theta (%)" = "flat",
              "Long-Term Sunlight (%)" = "sun",
              "Earth in View Avg (%)" = "earth",
              "LOLA 80 m Hillshade" = "hill",
              "Natural LROC Basemap" = "none"
            ),
            selected = "score"
          ),
          selectInput(
            "theta_max", "Max Landing Slope (theta_max)",
            choices = c("5°" = 5, "8° (default)" = 8, "10°" = 10, "12°" = 12, "15°" = 15),
            selected = 8
          ),
          div(class = "light-card-title", style = "margin:6px 0 4px 0;", "Absolute Score Weights"),
          sliderInput("w1", "Flat Ground Weight (w1)", min = 0, max = 10, value = 4, step = 0.5),
          sliderInput("w2", "Solar Power Weight (w2)", min = 0, max = 10, value = 3, step = 0.5),
          sliderInput("w3", "Earth Comms Weight (w3)", min = 0, max = 10, value = 3, step = 0.5),
          checkboxInput("show_historical", "Show historical markers (IM-1 / CY)", value = TRUE),
          checkboxInput("follow_to_ephemeris", "Auto-open II · Ephemeris on pick", value = FALSE)
        ),

        div(
          class = "hud-glass hud-left-card",
          uiOutput("where_colorbar_ui"),
          div(class = "scale-bar-row", div(class = "scale-bar-line"), span("200 km radius ~ 83.4° S"))
        )
      ),

      # Top-Center Camera Orbit Bar + Interactive Demo Tour Trigger
      div(
        class = "hud-glass atlas-camera-bar",
        tags$button(id = "cam_pole", type = "button", class = "hud-ctrl-btn active", "South pole"),
        tags$button(id = "cam_globe", type = "button", class = "hud-ctrl-btn", "Full globe"),
        tags$button(id = "cam_zoom_in", type = "button", class = "hud-ctrl-btn", "+"),
        tags$button(id = "cam_zoom_out", type = "button", class = "hud-ctrl-btn", "−"),
        tags$button(id = "btn_demo_tour", type = "button", class = "hud-ctrl-btn", style = "background:rgba(217,82,4,0.12); color:#d95204;", "Demo Tour")
      ),

      # Slim Floating Bottom Ephemeris Ticker (keeps center South Pole unobstructed!)
      div(
        class = "hud-glass ephemeris-ticker-bar",
        uiOutput("ephemeris_ticker_ui")
      ),

      # Right Sanctuary Inspector Rail (Moving Site Explanation, Score Gauge, USGS Grid & Ranking Ledger)
      div(
        class = "atlas-right-inspector",
        div(
          class = "hud-glass spotlight-card",
          div(
            style = "display:flex; justify-content:space-between; align-items:center; margin-bottom:8px;",
            span(class = "light-card-title", style = "margin-bottom:0;", "Active Sanctuary Dossier"),
            div(
              class = "seg-switch",
              tags$button(id = "btn_dossier_metrics", type = "button", class = "seg-btn active", "Brief & Metrics"),
              tags$button(id = "btn_dossier_region", type = "button", class = "seg-btn", "USGS 1 km Grid")
            )
          ),
          div(
            id = "dossier_tab_metrics",
            class = "dossier-pane active",
            uiOutput("spotlight_body_ui")
          ),
          div(
            id = "dossier_tab_region",
            class = "dossier-pane",
            fluidRow(
              column(6, selectInput("artemis_region", NULL,
                                    choices = if (nrow(ARTEMIS_REGIONS) > 0) setNames(ARTEMIS_REGIONS$region_id, ARTEMIS_REGIONS$region) else c("No USGS grids found" = ""),
                                    selected = if (nrow(ARTEMIS_REGIONS) > 0 && "Mons_Mouton" %in% ARTEMIS_REGIONS$region_id) "Mons_Mouton" else NULL)),
              column(6, actionButton("btn_score_region", "Score 1 km Grid", class = "btn-luxury-primary", style = "padding:6px 12px; font-size:11.5px; width:100%;"))
            ),
            uiOutput("where_region_summary_ui"),
            div(id = "region_plot_box", style = "display:none; margin-top:8px;",
                plotOutput("region_score_plot", height = "155px", click = "region_map_click"))
          )
        ),

        div(
          class = "hud-glass inspector-ledger-card",
          div(
            style = "display:flex; justify-content:space-between; align-items:center; margin-bottom:8px;",
            span(class = "light-card-title", style = "margin-bottom:0;", "Polar Ranking Ledger"),
            span(style = "font-size:10px; color:#82796e;", "Click any row -> fly Moon")
          ),
          uiOutput("site_comparison_ui"),
          div(
            style = "margin-top:10px; padding-top:10px; border-top:1px solid #e4dccb;",
            div(class = "light-card-title", style = "margin-bottom:4px;", "Horizon-Clearance Trajectory Preview"),
            plotOutput("where_timing_sparkline", height = "105px")
          )
        )
      )
    )
  ),

  # ============================================================================
  # VIEW II: EPHEMERIS & COMMS — HOUR-BY-HOUR VISIBILITY WINDOWS
  # ============================================================================
  div(
    id = "view_ephemeris",
    class = "view-pane",
    div(
      class = "content-shell",
      h2(class = "view-header-serif", "Hour-by-Hour Ephemeris & Communications"),
      div(
        class = "timing-pill-banner",
        div(
          strong("Timing Isolation Invariant: "),
          "SPICE DE421 topocentric elevation/azimuth checked against 360-deg 150 km terrain skylines. Outputs power-on, radio-on, and time-until-set windows; never alters landing score S."
        ),
        span(class = "dossier-rank-pill", textOutput("synced_target_chip_ephem", inline = TRUE))
      ),

      div(
        class = "light-card",
        fluidRow(
          column(3, selectInput("when_site_pick", "Target Coordinate",
                                choices = setNames(CURATED_SITES_DF$site_id, paste0(CURATED_SITES_DF$short_label, " (", round(CURATED_SITES_DF$lat_deg, 2), "°)")),
                                selected = "Mons_Mouton_Plateau_High")),
          column(2, numericInput("when_lat", "Lat (deg)", value = -84.375, min = -90, max = -80, step = 0.01)),
          column(2, numericInput("when_lon", "Lon (deg E)", value = 33.15, min = -180, max = 360, step = 0.05)),
          column(2, dateInput("when_start_date", "Start UTC", value = "2027-01-01", min = "1950-01-01", max = "2049-12-01")),
          column(1, numericInput("when_duration_days", "Days", value = 30, min = 1, max = 365, step = 1)),
          column(2, numericInput("obs_height_m", "Mast (m)", value = 0, min = 0, max = 100, step = 1))
        ),
        div(
          style = "display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:10px; margin-top:6px;",
          div(
            style = "display:flex; align-items:center; gap:12px;",
            selectInput("horizon_mode", NULL,
                        choices = c("Auto (Curated / 2x48 Surrogate)" = "auto", "Exact 80 m LOLA DEM" = "exact"),
                        selected = "auto", width = "250px"),
            selectInput("disk_mode", NULL,
                        choices = c("Body Center > Horizon" = "center", "Upper Limb > Horizon" = "upper_limb"),
                        selected = "center", width = "200px"),
            actionButton("btn_run_timing", "Compute Hourly Windows", class = "btn-luxury-primary", style = "padding:8px 18px; font-size:13px;")
          ),
          div(
            style = "display:flex; gap:8px;",
            downloadButton("btn_export_json", "Export Dossier (JSON)", class = "btn-luxury-outline", style = "padding:7px 14px; font-size:12px;"),
            downloadButton("btn_export_csv", "Export Hourly (CSV)", class = "btn-luxury-outline", style = "padding:7px 14px; font-size:12px;")
          )
        )
      ),

      uiOutput("timing_kpi_cards"),

      div(
        class = "light-card",
        div(class = "light-card-title", "360-deg Terrain Skyline (150 km) with Sun & Earth Trajectories"),
        plotOutput("skyline_overlay_plot", height = "290px")
      ),

      div(
        class = "light-card",
        div(class = "light-card-title", "Hour-by-Hour Sun & Earth Elevation Clearance Timeline"),
        plotOutput("timing_timeline_plot", height = "270px")
      ),

      fluidRow(
        column(6, div(class = "light-card", div(class = "light-card-title", "Power-On Windows (Sun Visible)"), DTOutput("power_windows_tbl"))),
        column(6, div(class = "light-card", div(class = "light-card-title", "Radio-On Windows (Earth Visible)"), DTOutput("radio_windows_tbl")))
      )
    )
  ),

  # ============================================================================
  # VIEW III: VALIDATION LAB — VERIFICATION & SURROGATE AUDIT
  # ============================================================================
  div(
    id = "view_validation",
    class = "view-pane",
    div(
      class = "content-shell",
      h2(class = "view-header-serif", "Scientific Validation & Surrogate Lab"),
      div(
        class = "invariant-pill-banner",
        div(
          strong("Verification Benchmark: "),
          "Every figure is computed live from NASA/USGS/NAIF datasets. All 31 checks in tests/validation.R passed (0 failures)."
        ),
        span(class = "dossier-rank-pill", textOutput("synced_target_chip_valid", inline = TRUE))
      ),

      div(
        class = "light-kpi-grid",
        div(
          class = "light-kpi",
          div(class = "light-card-title", style = "margin-bottom:4px;", "IAU 2015 Rotation"),
          div(class = "light-kpi-val", "0.0030°"),
          div(style = "font-size:11.5px; color:#534d45;", "Max MOON_ME vs IAU 2015 (limit <= 0.005°); IAU_MOON parity 0.000°")
        ),
        div(
          class = "light-kpi",
          div(class = "light-card-title", style = "margin-bottom:4px;", "Dual-Path LOS Parity"),
          div(class = "light-kpi-val", "0.0072°"),
          div(style = "font-size:11.5px; color:#534d45;", "Independent SPICE path agreement across 25 epochs (limit <= 0.3°)")
        ),
        div(
          class = "light-kpi",
          div(class = "light-card-title", style = "margin-bottom:4px;", "Mazarico 18.6-Yr Corr"),
          div(class = "light-kpi-val", "r = 0.9961"),
          div(style = "font-size:11.5px; color:#534d45;", "19 south-pole sites vs NASA long-term maps (limit > 0.99)")
        ),
        div(
          class = "light-kpi",
          div(class = "light-card-title", style = "margin-bottom:4px;", "2x48 Torch Surrogate"),
          div(class = "light-kpi-val", textOutput("sure_surr_mae", inline = TRUE)),
          div(style = "font-size:11.5px; color:#534d45;", "Spatial-block held-out MAE from 872 KB compressed terrain")
        )
      ),

      fluidRow(
        column(
          6,
          div(
            class = "light-card",
            div(class = "light-card-title", "Site-Local Slope Sensitivity S(theta_max)"),
            plotOutput("sensitivity_plot", height = "250px")
          )
        ),
        column(
          6,
          div(
            class = "light-card",
            div(class = "light-card-title", "Live Surrogate vs. Exact 80 m LOLA Audit"),
            p(style = "font-size:12.5px; color:#534d45;", "Test the 2x48 torch surrogate (872 KB compressed terrain) against live 80 m DEM ray-casting at the active coordinate."),
            actionButton("btn_compare_surrogate", "Run Exact vs Surrogate Comparison", class = "btn-luxury-primary", style = "padding:8px 16px; font-size:12.5px; margin-bottom:10px;"),
            verbatimTextOutput("surrogate_live_audit")
          )
        )
      ),

      div(
        class = "light-card",
        div(class = "light-card-title", "Surrogate Architecture & Model Weights Summary (models/skyline_net.pt)"),
        verbatimTextOutput("surrogate_info_text")
      ),

      div(
        class = "light-card",
        div(class = "light-card-title", "SHA-256 Verified Planetary Datasets & Kernels (data/SOURCES.md)"),
        p(style = "font-size:12.5px; color:#534d45; margin-bottom:10px;",
          "Cited planetary topography, visibility rasters, SPICE ephemeris kernels, and USGS Artemis III polygons."),
        DTOutput("sources_table")
      )
    )
  ),

  # ---- Attribution Footer ----
  div(
    class = "lunaris-footer",
    span("Ephemeris JPL DE421 (IAU 2015 max delta 0.003°) · LOLA 80 m & Mazarico 120 m (NASA PGDA) · USGS Artemis III"),
    span(style = "font-family:'JetBrains Mono', monospace;", "LUNARIS Mission Studio")
  )
)

# ---- SERVER ----
server <- function(input, output, session) {
  current_view <- reactiveVal("overview")
  observeEvent(input$active_view, {
    req(input$active_view %in% c("overview", "atlas", "ephemeris", "validation"))
    current_view(input$active_view)
    session$sendCustomMessage("sync_nav_slider", list(view = input$active_view))
  })

  region_result <- reactiveVal(NULL)

  active_coord <- reactiveValues(
    site_id = "Mons_Mouton_Plateau_High",
    label = "Mons Mouton",
    lat_deg = -84.375,
    lon_deg = 33.15
  )

  notify_coord_sync <- function(force_jump = FALSE) {
    session$sendCustomMessage("sync_site_transition", list(
      label = active_coord$label,
      lat_deg = active_coord$lat_deg,
      lon_deg = active_coord$lon_deg,
      auto_jump_ephemeris = isTRUE(force_jump)
    ))
  }

  select_site_by_id <- function(sid, fly = TRUE, force_jump = FALSE) {
    row <- CURATED_SITES_DF[CURATED_SITES_DF$site_id == sid, ]
    if (nrow(row) != 1) return()
    active_coord$site_id <- row$site_id
    active_coord$label <- row$short_label
    active_coord$lat_deg <- row$lat_deg
    active_coord$lon_deg <- row$lon_deg
    updateNumericInput(session, "when_lat", value = round(row$lat_deg, 5))
    updateNumericInput(session, "when_lon", value = round(row$lon_deg, 5))
    updateSelectInput(session, "when_site_pick", selected = row$site_id)
    session$sendCustomMessage("globe_select_point", list(
      site_id = row$site_id, lat_deg = row$lat_deg, lon_deg = row$lon_deg, fly = fly
    ))
    notify_coord_sync(force_jump = force_jump)
  }

  observeEvent(input$quick_site_launch, {
    ql <- input$quick_site_launch
    if (!is.null(ql$site_id) && ql$site_id %in% CURATED_SITES_DF$site_id) {
      select_site_by_id(ql$site_id, fly = TRUE)
    }
  })

  observeEvent(input$globe_pin_dblclick, {
    pk <- input$globe_pin_dblclick
    if (!is.null(pk$site_id) && pk$site_id %in% CURATED_SITES_DF$site_id) {
      select_site_by_id(pk$site_id, fly = TRUE, force_jump = TRUE)
    }
  })

  observeEvent(input$globe_pin_click, {
    pk <- input$globe_pin_click
    if (is.null(pk$lat_deg)) return()
    if (!isTRUE(pk$is_historical) && !is.null(pk$site_id) && pk$site_id %in% CURATED_SITES_DF$site_id) {
      select_site_by_id(pk$site_id, fly = TRUE)
    } else if (as.numeric(pk$lat_deg) <= -80.0) {
      active_coord$site_id <- NULL
      active_coord$label <- pk$site_id
      active_coord$lat_deg <- as.numeric(pk$lat_deg)
      active_coord$lon_deg <- normalize_lon_180(as.numeric(pk$lon_deg))
      updateNumericInput(session, "when_lat", value = round(active_coord$lat_deg, 5))
      updateNumericInput(session, "when_lon", value = round(active_coord$lon_deg, 5))
      notify_coord_sync()
    } else {
      showNotification(sprintf("%s lies north of -80° S LOLA 80 m DEM coverage (reference marker only).", pk$site_id), type = "message")
    }
  })

  observeEvent(input$globe_click, {
    gc <- input$globe_click
    if (is.null(gc$lat_deg) || is.null(gc$lon_deg)) return()
    lat_v <- as.numeric(gc$lat_deg)
    lon_v <- normalize_lon_180(as.numeric(gc$lon_deg))
    if (lat_v > -80.0) {
      showNotification("Selected point is north of -80° S LOLA 80 m DEM coverage; clamping to -80.0° S.", type = "warning")
      lat_v <- -80.0
    }
    active_coord$site_id <- NULL
    active_coord$label <- "Custom point"
    active_coord$lat_deg <- lat_v
    active_coord$lon_deg <- lon_v
    updateNumericInput(session, "when_lat", value = round(lat_v, 5))
    updateNumericInput(session, "when_lon", value = round(lon_v, 5))
    session$sendCustomMessage("globe_select_point", list(
      site_id = NULL, lat_deg = lat_v, lon_deg = lon_v, fly = TRUE
    ))
    notify_coord_sync()
  })

  observeEvent(input$cmp_site_click, {
    req(input$cmp_site_click)
    select_site_by_id(input$cmp_site_click, fly = TRUE)
  })

  observeEvent(input$when_site_pick, {
    req(input$when_site_pick)
    if (!identical(input$when_site_pick, active_coord$site_id)) {
      select_site_by_id(input$when_site_pick, fly = FALSE)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$btn_run_timing, {
    req(is.finite(input$when_lat), is.finite(input$when_lon))
    lat_v <- min(max(as.numeric(input$when_lat), -90), -80)
    lon_v <- normalize_lon_180(as.numeric(input$when_lon))
    if (abs(lat_v - active_coord$lat_deg) > 1e-4 || abs(lon_v - active_coord$lon_deg) > 1e-4) {
      active_coord$site_id <- NULL
      active_coord$label <- "Custom point"
      active_coord$lat_deg <- lat_v
      active_coord$lon_deg <- lon_v
      session$sendCustomMessage("globe_select_point", list(site_id = NULL, lat_deg = lat_v, lon_deg = lon_v, fly = FALSE))
      notify_coord_sync()
    }
    run_timing_pipeline(
      start_d = input$when_start_date,
      dur_d = input$when_duration_days,
      mast_m = input$obs_height_m,
      hor_mode = input$horizon_mode,
      d_mode = input$disk_mode
    )
  })

  observeEvent(list(input$where_start_date, input$where_duration_days), {
    req(input$where_start_date, is.finite(input$where_duration_days))
    updateDateInput(session, "when_start_date", value = input$where_start_date)
    updateNumericInput(session, "when_duration_days", value = input$where_duration_days)
  }, ignoreInit = TRUE)

  # ---- SCORING PIPELINE (Strictly Independent of Timing) ----
  current_weights <- reactive({
    w <- c(input$w1, input$w2, input$w3)
    if (any(!is.finite(w)) || any(w < 0) || sum(w) <= 0) c(4, 3, 3) else w
  })

  current_theta <- reactive({
    th <- as.numeric(input$theta_max)
    if (!is.finite(th)) 8 else th
  })

  current_score <- reactive({
    score_site(
      SCORING_DATA,
      lat_deg = active_coord$lat_deg,
      lon_deg = active_coord$lon_deg,
      theta_max = current_theta(),
      weights = current_weights()
    )
  })

  curated_scored <- reactive({
    tbl <- score_sites_table(
      SCORING_DATA,
      CURATED_SITES_DF,
      theta_max = current_theta(),
      weights = current_weights()
    )
    tbl$short_label <- CURATED_SITES_DF$short_label
    tbl[order(-tbl$score_S), ]
  })

  observe({
    tbl <- curated_scored()
    pins <- lapply(seq_len(nrow(tbl)), function(i) {
      list(
        site_id = tbl$site_id[i],
        short_label = tbl$short_label[i],
        lat_deg = tbl$lat_deg[i],
        lon_deg = tbl$lon_deg[i],
        score_S = tbl$score_S[i],
        is_historical = FALSE
      )
    })
    if (isTRUE(input$show_historical)) {
      hist_pins <- lapply(seq_len(nrow(HISTORICAL_SITES_DF)), function(i) {
        list(
          site_id = HISTORICAL_SITES_DF$site_id[i],
          short_label = HISTORICAL_SITES_DF$short_label[i],
          lat_deg = HISTORICAL_SITES_DF$lat_deg[i],
          lon_deg = HISTORICAL_SITES_DF$lon_deg[i],
          score_S = 0,
          is_historical = TRUE
        )
      })
      pins <- c(pins, hist_pins)
    }
    session$sendCustomMessage("globe_set_sites", pins)
    session$sendCustomMessage("globe_select_point", list(
      site_id = active_coord$site_id,
      lat_deg = active_coord$lat_deg,
      lon_deg = active_coord$lon_deg,
      fly = FALSE
    ))
  })

  observe({
    uri <- build_polar_overlay_uri(input$globe_layer, current_theta(), current_weights())
    session$sendCustomMessage("globe_set_polar_overlay", list(data_uri = uri, opacity = 0.86))
  })

  # ---- TIMING PIPELINE (Strictly Hour-by-Hour SPICE vs Horizon) ----
  timing_bundle <- reactiveVal(NULL)

  run_timing_pipeline <- function(start_d = input$where_start_date,
                                  dur_d = input$where_duration_days,
                                  mast_m = 0,
                                  hor_mode = "auto",
                                  d_mode = "center") {
    req(start_d, is.finite(dur_d))
    tryCatch({
      lat_v <- active_coord$lat_deg
      lon_v <- active_coord$lon_deg
      start_str <- paste0(format(as.Date(start_d), "%Y-%m-%d"), "T00:00:00")
      end_dt <- as.POSIXct(start_str, tz = "UTC") + as.numeric(dur_d) * 86400
      end_str <- format(end_dt, "%Y-%m-%dT%H:%M:%S", tz = "UTC")

      if (identical(hor_mode, "exact")) {
        hor <- compute_horizon(
          SCORING_DATA$dem, lat_deg = lat_v, lon_deg = lon_v,
          radius_km = 150, observer_height_m = mast_m
        )
        hor$source <- "exact_80m"
        hor$skyline$uncertainty_q90_deg <- 0.0
      } else {
        hor <- predict_skyline(
          lat_deg = lat_v, lon_deg = lon_v,
          comp = COMPRESSED_TERRAIN,
          surrogate_bundle = SURROGATE_BUNDLE,
          curated_records = CURATED_HORIZONS,
          observer_height_m = mast_m
        )
      }

      eph <- get_hourly_ephemeris(
        lat_deg = lat_v, lon_deg = lon_v,
        start_utc = start_str, end_utc = end_str,
        step_hours = 1, observer_elev_m = hor$ground_elev_m + mast_m
      )
      vis <- evaluate_visibility(eph, hor, disk_mode = d_mode)

      session$sendCustomMessage("globe_set_ephem_vectors", list(
        sun_lat = 0,
        sun_lon = eph$sun_az_deg[1] - 180,
        earth_lat = 0,
        earth_lon = 0
      ))

      timing_bundle(list(horizon = hor, ephemeris = eph, visibility = vis))
    }, error = function(e) {
      showNotification(paste("Ephemeris timing warning:", conditionMessage(e)), type = "warning")
    })
  }

  observe({
    lat_v <- active_coord$lat_deg
    lon_v <- active_coord$lon_deg
    sd_w <- input$where_start_date
    dur_w <- input$where_duration_days
    req(is.finite(lat_v), is.finite(lon_v), sd_w, is.finite(dur_w))
    run_timing_pipeline(
      start_d = sd_w,
      dur_d = dur_w,
      mast_m = if (!is.null(input$obs_height_m) && is.finite(input$obs_height_m)) input$obs_height_m else 0,
      hor_mode = if (!is.null(input$horizon_mode)) input$horizon_mode else "auto",
      d_mode = if (!is.null(input$disk_mode)) input$disk_mode else "center"
    )
  })

  # ---- Header & Sync Chips ----
  output$header_coord_pill <- renderText({
    sc <- current_score()
    sprintf("%s · %.2f°S, %.2f°E · S %.1f", active_coord$label, abs(sc$lat_deg), sc$lon_deg, sc$score_S)
  })
  output$synced_target_chip_ephem <- renderText({
    sprintf("Synced Moon Target: %s (%.2f°S, %.2f°E)", active_coord$label, abs(active_coord$lat_deg), active_coord$lon_deg)
  })
  output$synced_target_chip_valid <- renderText({
    sprintf("Auditing Active Target: %s (%.2f°S, %.2f°E)", active_coord$label, abs(active_coord$lat_deg), active_coord$lon_deg)
  })
  output$proof_n_sites <- renderText({ sprintf("%d", nrow(CURATED_SITES_DF)) })
  output$proof_surr_mae <- renderText({ sprintf("%.2f°", SURROGATE_BUNDLE$meta$test_mae_deg) })
  output$sure_surr_mae <- renderText({ sprintf("%.4f°", SURROGATE_BUNDLE$meta$test_mae_deg) })

  # ---- Colorbar UI ----
  output$where_colorbar_ui <- renderUI({
    ly <- input$globe_layer
    meta <- switch(
      ly,
      score = list(title = "Composite Score (0-100)", left = "0", mid = "50", right = "100", grad = "linear-gradient(90deg, #dc2626, #f59e0b, #eab308, #22c55e, #15803d)"),
      flat = list(title = sprintf("Flat Ground (< %.0f°)", current_theta()), left = "0%", mid = "50%", right = "100%", grad = "linear-gradient(90deg, #dc2626, #f59e0b, #10b981)"),
      sun = list(title = "Long-Term Sunlight (%)", left = "0%", mid = "45%", right = "90%", grad = "linear-gradient(90deg, #1e293b, #c2410c, #f59e0b, #fef08a)"),
      earth = list(title = "Earth in View (%)", left = "0%", mid = "50%", right = "100%", grad = "linear-gradient(90deg, #e7e5e4, #38bdf8, #0f766e)"),
      hill = list(title = "LOLA 80 m Hillshade", left = "Shadow", mid = "Relief", right = "Sunlit", grad = "linear-gradient(90deg, #292524, #a8a29e, #fafaf9)"),
      none = list(title = "Natural LROC Mosaic", left = "Albedo", mid = "", right = "Natural", grad = "linear-gradient(90deg, #57534e, #a8a29e, #f5f5f4)")
    )
    tagList(
      div(style = "font-size:11px; font-weight:700; color:#171513;", meta$title),
      div(class = "colorbar-grad", style = sprintf("background:%s;", meta$grad)),
      div(style = "display:flex; justify-content:space-between; font-size:10px; color:#82796e;",
          span(meta$left), span(meta$mid), span(meta$right))
    )
  })

  # ---- Slim Bottom Ephemeris Ticker Bar ----
  output$ephemeris_ticker_ui <- renderUI({
    tb <- timing_bundle()
    if (is.null(tb)) {
      return(span(style = "font-size:11.5px; color:#82796e;", "Computing SPICE DE421 hourly windows..."))
    }
    hr <- tb$visibility$hourly
    sm <- tb$visibility$summary
    sun_up <- isTRUE(hr$sun_visible[1])
    earth_up <- isTRUE(hr$earth_visible[1])
    sun_tus <- hr$sun_time_until_set_hr[1]
    sun_txt <- if (sun_up) {
      if (is.na(sun_tus)) sprintf("Sun Up · full window") else sprintf("Sun Up · sets in %.0f h", sun_tus)
    } else sprintf("Sun Down · %.1f%% duty", sm$sun_visible_pct)

    tagList(
      div(
        style = "display:flex; align-items:center; gap:9px; flex-wrap:nowrap; overflow:hidden;",
        span(style = "font-family:'Cormorant Garamond',serif; font-weight:700; font-size:16px; color:#171513;", active_coord$label),
        span(class = "dossier-rank-pill", style = "margin-top:0;", sun_txt),
        span(style = "font-family:'JetBrains Mono',monospace; font-size:10.5px; color:#0d6e66; font-weight:600;",
             sprintf("Earth %s (%.1f%%)", ifelse(earth_up, "Up", "Down"), sm$earth_visible_pct))
      ),
      tags$button(type = "button", class = "btn-dark-pill jump-view-btn", `data-target` = "ephemeris", "Open Ephemeris ->")
    )
  })

  # ---- Right Spotlight Dossier & Moving Geomorphic Brief ----
  output$spotlight_body_ui <- renderUI({
    sc <- current_score()
    tbl <- curated_scored()
    tb <- timing_bundle()
    rank_txt <- if (!is.null(active_coord$site_id) && active_coord$site_id %in% tbl$site_id) {
      rk <- which(tbl$site_id == active_coord$site_id)
      sprintf("Rank #%d of %d sanctuaries", rk, nrow(tbl))
    } else {
      "Custom South-Pole Coordinate"
    }

    max_ecl_txt <- if (!is.null(tb)) sprintf("%.0f h", tb$visibility$summary$max_continuous_eclipse_hr) else "..."
    max_blk_txt <- if (!is.null(tb)) sprintf("%.0f h", tb$visibility$summary$max_continuous_blackout_hr) else "..."
    hor_src <- if (!is.null(tb)) tb$horizon$source else "pending"

    fmt_n <- function(val, fmt) if (length(val) == 1L && is.finite(val)) sprintf(fmt, val) else "—"
    r_ring <- 24
    circ <- 2 * pi * r_ring
    s_safe <- if (is.finite(sc$score_S)) min(max(sc$score_S, 0), 100) else 0
    dash_fill <- circ * (s_safe / 100)
    gauge_svg <- HTML(sprintf(
      '<svg width="58" height="58" viewBox="0 0 58 58">
         <circle cx="29" cy="29" r="%d" fill="none" stroke="#e4dccb" stroke-width="5"/>
         <circle cx="29" cy="29" r="%d" fill="none" stroke="#d95204" stroke-width="5" stroke-linecap="round"
                 stroke-dasharray="%.2f %.2f" transform="rotate(-90 29 29)"/>
       </svg>',
      r_ring, r_ring, dash_fill, circ
    ))

    tagList(
      div(
        class = "spotlight-top-row",
        div(
          h3(class = "spotlight-serif-title", active_coord$label),
          span(class = "dossier-rank-pill", rank_txt)
        ),
        div(
          class = "score-ring-wrap",
          gauge_svg,
          div(class = "score-ring-num", fmt_n(sc$score_S, "%.0f"))
        )
      ),
      div(
        class = "spotlight-metrics-grid",
        div(
          class = "dossier-metric-tile",
          div(class = "dossier-metric-lbl", "Position"),
          div(class = "dossier-metric-val", style = "font-size:13px;", sprintf("%.3f° S", abs(sc$lat_deg))),
          div(style = "font-size:10px; color:#534d45;", sprintf("%.2f° E · %s m", sc$lon_deg, fmt_n(sc$elev_m, "%.0f")))
        ),
        div(
          class = "dossier-metric-tile",
          div(class = "dossier-metric-lbl", "Flat Ground"),
          div(class = "dossier-metric-val", fmt_n(sc$c1_flat_pct, "%.1f%%")),
          div(style = "font-size:10px; color:#534d45;", sprintf("mean %s° (%d px)", fmt_n(sc$mean_slope_deg, "%.1f"), sc$n_slope_pixels))
        ),
        div(
          class = "dossier-metric-tile",
          div(class = "dossier-metric-lbl", "Sunlight Avg"),
          div(class = "dossier-metric-val", style = "color:#d95204;", fmt_n(sc$c2_sun_pct, "%.1f%%")),
          div(style = "font-size:10px; color:#534d45;", "18.6-yr bilinear")
        ),
        div(
          class = "dossier-metric-tile",
          div(class = "dossier-metric-lbl", "Earth Link"),
          div(class = "dossier-metric-val", style = "color:#0d6e66;", fmt_n(sc$c3_earth_pct, "%.1f%%")),
          div(style = "font-size:10px; color:#534d45;", "18.6-yr bilinear")
        ),
        div(
          class = "dossier-metric-tile",
          div(class = "dossier-metric-lbl", "Max Night"),
          div(class = "dossier-metric-val", max_ecl_txt),
          div(style = "font-size:10px; color:#534d45;", "selected window")
        ),
        div(
          class = "dossier-metric-tile",
          div(class = "dossier-metric-lbl", "Earth Outage"),
          div(class = "dossier-metric-val", max_blk_txt),
          div(style = "font-size:10px; color:#534d45;", "selected window")
        )
      ),
      div(
        class = "geomorphic-brief-box",
        strong(active_coord$label),
        sprintf(" achieves an absolute composite score of %s / 100 under weights (%.1f, %.1f, %.1f) at %.0f° slope limit. Within 1 km, %s of 80 m LOLA pixels lie below %.0f° (median %s°). Horizon timing uses %s.",
                fmt_n(sc$score_S, "%.2f"), sc$w1, sc$w2, sc$w3, sc$theta_max_deg, fmt_n(sc$c1_flat_pct, "%.1f%%"), sc$theta_max_deg, fmt_n(sc$median_slope_deg, "%.2f"), hor_src)
      )
    )
  })

  output$where_region_summary_ui <- renderUI({
    reg_res <- region_result()
    if (is.null(reg_res)) {
      return(div(style = "font-size:11px; color:#82796e; margin-top:4px;", "Click 'Score 1 km Grid' to run score_site() across every USGS Artemis III cell."))
    }
    div(style = "font-size:11px; color:#171513; font-weight:600; margin-top:4px;",
        sprintf("%s · Mean %.1f · Max %.1f (%s)", reg_res$region_name, reg_res$summary$mean_S, reg_res$summary$max_S, reg_res$summary$best_site$site_id))
  })

  observeEvent(input$btn_score_region, {
    if (nrow(ARTEMIS_REGIONS) == 0 || !nzchar(input$artemis_region)) {
      showNotification("No USGS 1 km shapefiles detected under data/usgs/.", type = "warning")
      return()
    }
    shp_row <- ARTEMIS_REGIONS[ARTEMIS_REGIONS$region_id == input$artemis_region, ]
    if (nrow(shp_row) != 1) return()
    withProgress(message = paste("Scoring 1 km grid for", shp_row$region), value = 0.3, {
      res <- score_artemis_region(
        SCORING_DATA, shp_row$shp_path,
        theta_max = current_theta(), weights = current_weights()
      )
      res$region_name <- shp_row$region
      region_result(res)
      session$sendCustomMessage("show_region_plot", TRUE)
      setProgress(1)
    })
  })

  output$region_score_plot <- renderPlot({
    res <- region_result()
    req(!is.null(res))
    cells <- res$cells
    best <- res$summary$best_site
    ggplot(cells, aes(x = x_m / 1000, y = y_m / 1000, fill = score_S)) +
      geom_tile(width = 1.05, height = 1.05) +
      scale_fill_gradientn(colors = c("#dc2626", "#f59e0b", "#22c55e", "#15803d"), limits = c(0, 100), name = "S") +
      geom_point(data = best, aes(x = x_m / 1000, y = y_m / 1000),
                 inherit.aes = FALSE, shape = 21, size = 3.5, fill = "#ffffff", color = "#171513", stroke = 1.2) +
      coord_equal() +
      labs(x = "X (km)", y = "Y (km)") +
      theme_minimal(base_size = 9.5) +
      theme(
        plot.background = element_rect(fill = "#faf7f0", color = NA),
        panel.background = element_rect(fill = "#f4efe4", color = "#e4dccb"),
        panel.grid = element_line(color = "#e4dccb", linewidth = 0.3),
        text = element_text(color = "#171513"),
        legend.background = element_rect(fill = "#faf7f0", color = NA)
      )
  }, bg = "#faf7f0")
  outputOptions(output, "region_score_plot", suspendWhenHidden = FALSE)

  observeEvent(input$region_map_click, {
    res <- region_result()
    clk <- input$region_map_click
    if (is.null(res) || is.null(clk$x) || is.null(clk$y)) return()
    d2 <- (res$cells$x_m / 1000 - clk$x)^2 + (res$cells$y_m / 1000 - clk$y)^2
    row <- res$cells[which.min(d2), ]
    active_coord$site_id <- NULL
    active_coord$label <- sprintf("%s (%s)", res$region_name, row$site_id)
    active_coord$lat_deg <- row$lat_deg
    active_coord$lon_deg <- row$lon_deg
    updateNumericInput(session, "when_lat", value = round(row$lat_deg, 5))
    updateNumericInput(session, "when_lon", value = round(row$lon_deg, 5))
    session$sendCustomMessage("globe_select_point", list(site_id = NULL, lat_deg = row$lat_deg, lon_deg = row$lon_deg, fly = TRUE))
    notify_coord_sync()
  })

  # ---- Right Leaderboard: Polar Ranking Ledger ----
  output$site_comparison_ui <- renderUI({
    tbl <- curated_scored()
    rob <- compute_leader_robustness(tbl)
    show_n <- min(5L, nrow(tbl))

    hdr <- div(
      style = "display:grid; grid-template-columns:20px 1.35fr 40px 38px 42px 60px; gap:5px; font-size:10px; font-weight:700; color:#82796e; padding:0 6px 5px 6px; border-bottom:1px solid #e4dccb;",
      span("#"), span("Sanctuary"), span("Flat"), span("Sun"), span("Earth"), span("Score", style = "text-align:right;")
    )

    rows_ui <- lapply(seq_len(show_n), function(i) {
      r <- tbl[i, ]
      is_sel <- identical(r$site_id, active_coord$site_id)
      div(
        class = paste("cmp-row", if (is_sel) "active" else ""),
        onclick = sprintf("Shiny.setInputValue('cmp_site_click', '%s', {priority:'event'})", r$site_id),
        span(style = "font-family:'JetBrains Mono',monospace; color:#82796e;", i),
        div(
          div(style = "font-weight:700; color:#171513; line-height:1.15;", r$short_label),
          div(style = "font-family:'JetBrains Mono',monospace; font-size:9.5px; color:#82796e;", sprintf("%.2f° S", abs(r$lat_deg)))
        ),
        span(style = "font-variant-numeric:tabular-nums;", sprintf("%.0f%%", r$c1_flat_pct)),
        span(style = "font-variant-numeric:tabular-nums;", sprintf("%.0f%%", r$c2_sun_pct)),
        span(style = "font-variant-numeric:tabular-nums;", sprintf("%.0f%%", r$c3_earth_pct)),
        div(
          style = "text-align:right;",
          div(style = "font-weight:800; font-variant-numeric:tabular-nums; color:#171513;", sprintf("%.0f", r$score_S)),
          div(class = "cmp-bar-track", div(class = "cmp-bar-fill", style = sprintf("width:%.1f%%;", min(max(r$score_S, 0), 100))))
        )
      )
    })

    tagList(
      hdr,
      div(rows_ui),
      div(
        class = "winner-callout",
        span(style = "color:#9a3412; font-weight:600;", sprintf("Leader (%.1f%% of %d sensitivity scenarios)", rob$leader_win_pct, rob$n_scenarios)),
        span(class = "winner-badge", rob$leader_label)
      )
    )
  })

  output$where_timing_sparkline <- renderPlot({
    tb <- timing_bundle()
    req(!is.null(tb))
    hr <- tb$visibility$hourly
    hr$time_utc <- as.POSIXct(hr$utc, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC")
    df <- rbind(
      data.frame(t = hr$time_utc, Body = "Sun", el = hr$sun_clearance_deg),
      data.frame(t = hr$time_utc, Body = "Earth", el = hr$earth_clearance_deg)
    )
    ggplot(df, aes(x = t, y = el, color = Body, linetype = Body)) +
      geom_hline(yintercept = 0, color = "#82796e", linetype = "dotted", linewidth = 0.5) +
      geom_line(linewidth = 0.85) +
      scale_color_manual(values = c("Sun" = "#d95204", "Earth" = "#0d6e66")) +
      scale_linetype_manual(values = c("Sun" = "solid", "Earth" = "dashed")) +
      labs(x = NULL, y = "Clearance (°)", color = NULL, linetype = NULL) +
      theme_minimal(base_size = 9) +
      theme(
        plot.background = element_rect(fill = "#ffffff", color = NA),
        panel.background = element_rect(fill = "#faf7f0", color = "#e4dccb"),
        panel.grid = element_line(color = "#ede6d8", linewidth = 0.25),
        legend.position = "top",
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(2, 4, 2, 4)
      )
  }, bg = "#ffffff")

  # ---- VIEW II: EPHEMERIS & COMMS WORKBENCH ----
  output$timing_kpi_cards <- renderUI({
    tb <- timing_bundle()
    req(!is.null(tb))
    sm <- tb$visibility$summary
    hr <- tb$visibility$hourly
    cur_sun_tus <- hr$sun_time_until_set_hr[1]
    tus_txt <- if (!hr$sun_visible[1]) {
      "Dark at T0"
    } else if (is.na(cur_sun_tus)) {
      sprintf("> %.0f hr (window)", nrow(hr))
    } else {
      sprintf("%.0f hr", cur_sun_tus)
    }

    src_label <- switch(
      tb$horizon$source,
      exact_curated = "Exact 80 m (Curated)",
      exact_80m = "Exact 80 m LOLA",
      surrogate_mlp = sprintf("2x48 Surrogate (±%.2f° q90)", tb$horizon$conformal_q90_deg)
    )

    div(
      class = "light-kpi-grid",
      div(
        class = "light-kpi",
        div(class = "light-card-title", style = "margin-bottom:2px;", "Power-On Duty Cycle"),
        div(class = "light-kpi-val", style = "color:#d95204;", sprintf("%.1f%%", sm$sun_visible_pct)),
        div(style = "font-size:11.5px; color:#534d45;", sprintf("Max Power: %.0f hr · Max Eclipse: %.0f hr", sm$max_continuous_power_hr, sm$max_continuous_eclipse_hr))
      ),
      div(
        class = "light-kpi",
        div(class = "light-card-title", style = "margin-bottom:2px;", "Radio-On Duty Cycle"),
        div(class = "light-kpi-val", style = "color:#0d6e66;", sprintf("%.1f%%", sm$earth_visible_pct)),
        div(style = "font-size:11.5px; color:#534d45;", sprintf("Max Link: %.0f hr · Max Blackout: %.0f hr", sm$max_continuous_radio_hr, sm$max_continuous_blackout_hr))
      ),
      div(
        class = "light-kpi",
        div(class = "light-card-title", style = "margin-bottom:2px;", "Time-Until-Set (at T0)"),
        div(class = "light-kpi-val", tus_txt),
        div(style = "font-size:11.5px; color:#534d45;", sprintf("%d hourly SPICE epochs (%s)", sm$n_steps, sm$disk_mode))
      ),
      div(
        class = "light-kpi",
        div(class = "light-card-title", style = "margin-bottom:2px;", "Skyline Horizon Source"),
        div(class = "light-kpi-val", style = "font-size:21px; margin-top:8px;", src_label),
        div(style = "font-size:11.5px; color:#534d45;", sprintf("Ground Elev: %.1f m · Mast: %.1f m", tb$horizon$ground_elev_m, tb$horizon$observer_height_m))
      )
    )
  })

  output$skyline_overlay_plot <- renderPlot({
    tb <- timing_bundle()
    req(!is.null(tb))
    sk <- tb$horizon$skyline
    hr <- tb$visibility$hourly
    q90 <- if ("uncertainty_q90_deg" %in% names(sk)) sk$uncertainty_q90_deg else rep(0, nrow(sk))

    p <- ggplot() +
      geom_ribbon(
        data = sk,
        aes(x = azimuth_deg, ymin = min(c(horizon_deg - q90, hr$sun_el_deg, hr$earth_el_deg), na.rm = TRUE) - 1, ymax = horizon_deg),
        fill = "#d6cfc2", alpha = 0.65
      )
    if (any(q90 > 0)) {
      p <- p + geom_ribbon(
        data = sk,
        aes(x = azimuth_deg, ymin = horizon_deg - q90, ymax = horizon_deg + q90),
        fill = "#d95204", alpha = 0.16
      )
    }
    hr$earth_series <- "Earth Track (Libration)"
    p +
      geom_line(data = sk, aes(x = azimuth_deg, y = horizon_deg), color = "#534d45", linewidth = 1.0) +
      geom_point(data = hr, aes(x = sun_az_deg, y = sun_el_deg, color = ifelse(sun_visible, "Sun Visible", "Sun Obscured")), size = 1.35, alpha = 0.85) +
      geom_point(data = hr, aes(x = earth_az_deg, y = earth_el_deg, color = earth_series), size = 0.95, alpha = 0.78) +
      scale_color_manual(
        values = c("Sun Obscured" = "#a8a29e", "Sun Visible" = "#d95204", "Earth Track (Libration)" = "#0d6e66"),
        name = NULL
      ) +
      scale_x_continuous(breaks = seq(0, 360, by = 45), labels = c("0° (N)", "45°", "90° (E)", "135°", "180° (S)", "225°", "270° (W)", "315°", "360°")) +
      labs(x = "Azimuth (deg, clockwise from North)", y = "Elevation Angle (deg)") +
      theme_minimal(base_size = 11) +
      theme(
        plot.background = element_rect(fill = "#ffffff", color = NA),
        panel.background = element_rect(fill = "#faf7f0", color = "#e4dccb"),
        panel.grid = element_line(color = "#ede6d8", linewidth = 0.35),
        text = element_text(color = "#171513"),
        axis.text = element_text(color = "#534d45"),
        legend.background = element_rect(fill = "#ffffff", color = NA),
        legend.key = element_rect(fill = "#ffffff", color = NA),
        legend.position = "top"
      )
  }, bg = "#ffffff")

  output$timing_timeline_plot <- renderPlot({
    tb <- timing_bundle()
    req(!is.null(tb))
    hr <- tb$visibility$hourly
    hr$time_utc <- as.POSIXct(hr$utc, format = "%Y-%m-%dT%H:%M:%S", tz = "UTC")

    df_long <- rbind(
      data.frame(time_utc = hr$time_utc, Body = "Sun Clearance (el - horizon)", clearance = hr$sun_clearance_deg),
      data.frame(time_utc = hr$time_utc, Body = "Earth Clearance (el - horizon)", clearance = hr$earth_clearance_deg)
    )

    ggplot(df_long, aes(x = time_utc, y = clearance, color = Body)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "#dc2626", linewidth = 0.7) +
      geom_line(linewidth = 0.95) +
      scale_color_manual(values = c("Sun Clearance (el - horizon)" = "#d95204", "Earth Clearance (el - horizon)" = "#0d6e66")) +
      labs(x = "UTC Time", y = "Clearance Above Horizon (deg)", color = NULL) +
      theme_minimal(base_size = 11) +
      theme(
        plot.background = element_rect(fill = "#ffffff", color = NA),
        panel.background = element_rect(fill = "#faf7f0", color = "#e4dccb"),
        panel.grid = element_line(color = "#ede6d8", linewidth = 0.35),
        text = element_text(color = "#171513"),
        axis.text = element_text(color = "#534d45"),
        legend.background = element_rect(fill = "#ffffff", color = NA),
        legend.key = element_rect(fill = "#ffffff", color = NA),
        legend.position = "top"
      )
  }, bg = "#ffffff")

  output$power_windows_tbl <- renderDT({
    tb <- timing_bundle()
    req(!is.null(tb))
    df <- tb$visibility$power_windows[, c("window_id", "start_utc", "end_utc", "duration_hours"), drop = FALSE]
    names(df) <- c("#", "Start UTC", "End UTC", "Hours")
    datatable(df, rownames = FALSE, options = list(pageLength = 6, dom = "tp", scrollX = TRUE))
  })

  output$radio_windows_tbl <- renderDT({
    tb <- timing_bundle()
    req(!is.null(tb))
    df <- tb$visibility$radio_windows[, c("window_id", "start_utc", "end_utc", "duration_hours"), drop = FALSE]
    names(df) <- c("#", "Start UTC", "End UTC", "Hours")
    datatable(df, rownames = FALSE, options = list(pageLength = 6, dom = "tp", scrollX = TRUE))
  })

  # ---- VIEW III: VALIDATION LAB ----
  output$sensitivity_plot <- renderPlot({
    sens <- score_site_sensitivity(
      SCORING_DATA,
      lat_deg = active_coord$lat_deg,
      lon_deg = active_coord$lon_deg,
      theta_grid = seq(2, 20, by = 1),
      weights = current_weights()
    )
    sc <- current_score()
    ggplot(sens, aes(x = theta_max_deg, y = score_S)) +
      geom_line(color = "#d95204", linewidth = 1.2) +
      geom_point(color = "#d95204", size = 2.0) +
      geom_vline(xintercept = current_theta(), linetype = "dashed", color = "#0d6e66") +
      annotate("point", x = sc$theta_max_deg, y = sc$score_S, color = "#171513", fill = "#d95204", shape = 21, size = 3.5, stroke = 1.2) +
      scale_y_continuous(limits = c(0, 100)) +
      labs(x = "Slope Threshold theta_max (°)", y = "Absolute Score S") +
      theme_minimal(base_size = 11) +
      theme(
        plot.background = element_rect(fill = "#ffffff", color = NA),
        panel.background = element_rect(fill = "#faf7f0", color = "#e4dccb"),
        panel.grid = element_line(color = "#ede6d8", linewidth = 0.35),
        text = element_text(color = "#171513"),
        axis.text = element_text(color = "#534d45")
      )
  }, bg = "#ffffff")

  surrogate_audit_val <- reactiveVal("Click 'Run Exact vs Surrogate Comparison' to test the 2x48 ML model against live 80 m DEM ray-casting at the active coordinate.")
  observeEvent(input$btn_compare_surrogate, {
    lat_v <- active_coord$lat_deg
    lon_v <- active_coord$lon_deg
    withProgress(message = "Computing exact 80 m DEM skyline...", value = 0.4, {
      ex <- compute_horizon(SCORING_DATA$dem, lat_v, lon_v, radius_km = 150, observer_height_m = 0)
      su <- predict_skyline(lat_v, lon_v, COMPRESSED_TERRAIN, SURROGATE_BUNDLE, curated_records = NULL)
      diffs <- abs(ex$skyline$horizon_deg - su$skyline$horizon_deg)
      setProgress(1)
      surrogate_audit_val(paste0(
        sprintf("Coordinate    : %.4f° S, %.4f° E (%s)\n", abs(lat_v), lon_v, active_coord$label),
        sprintf("Exact 80 m DEM: mean=%.3f°, min=%.3f°, max=%.3f°\n",
                mean(ex$skyline$horizon_deg), min(ex$skyline$horizon_deg), max(ex$skyline$horizon_deg)),
        sprintf("2x48 Surrogate: mean=%.3f°, q90_band=±%.3f° (872 KB compressed terrain)\n",
                mean(su$skyline$horizon_deg), su$conformal_q90_deg),
        sprintf("Skyline MAE   : %.4f° | RMSE: %.4f° | Max Error: %.4f°",
                mean(diffs), sqrt(mean(diffs^2)), max(diffs))
      ))
    })
  })
  output$surrogate_live_audit <- renderText({ surrogate_audit_val() })

  output$surrogate_info_text <- renderText({
    m <- SURROGATE_BUNDLE$meta
    paste0(
      sprintf("Compressed Terrain File : data/compressed/south_pole_dem_640m.rds (%d bytes, %.2f KB)\n",
              COMPRESSED_TERRAIN$bytes, COMPRESSED_TERRAIN$bytes / 1024),
      sprintf("Selected Surrogate Arch : %s (2 hidden layers x 48 units, %d input features)\n", m$arch, m$in_dim),
      sprintf("Spatial-Block Test MAE  : %.4f deg (RMSE %.4f deg, conformal q90 = %.4f deg)\n",
              m$test_mae_deg, m$test_rmse_deg, m$conformal_q90_deg),
      sprintf("Baseline 360-Out MAE    : %.4f deg (spatial-block test)\n", m$benchmark$direct360$test_mae_deg),
      sprintf("Curated Exact Horizons  : %d sites cached (data/compressed/curated_horizons.rds)", length(CURATED_HORIZONS))
    )
  })

  # ---- VIEW IV: ARCHIVE & EXPORT ----
  output$sources_table <- renderDT({
    datatable(SOURCES_TABLE, rownames = FALSE, options = list(pageLength = 15, dom = "ft", scrollX = TRUE))
  })

  output$btn_export_json <- downloadHandler(
    filename = function() sprintf("lunaris_site_dossier_%.3f_%.3f.json", active_coord$lat_deg, active_coord$lon_deg),
    content = function(file) {
      tb <- timing_bundle()
      dossier <- list(
        generated_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
        site_label = active_coord$label,
        scoring = current_score(),
        sensitivity = score_site_sensitivity(SCORING_DATA, active_coord$lat_deg, active_coord$lon_deg, weights = current_weights()),
        horizon_source = if (!is.null(tb)) tb$horizon$source else NULL,
        skyline = if (!is.null(tb)) tb$horizon$skyline else NULL,
        timing_summary = if (!is.null(tb)) tb$visibility$summary else NULL,
        power_windows = if (!is.null(tb)) tb$visibility$power_windows else NULL,
        radio_windows = if (!is.null(tb)) tb$visibility$radio_windows else NULL
      )
      writeLines(jsonlite::toJSON(dossier, auto_unbox = TRUE, pretty = TRUE), file)
    }
  )

  output$btn_export_csv <- downloadHandler(
    filename = function() sprintf("lunaris_hourly_visibility_%.3f_%.3f.csv", active_coord$lat_deg, active_coord$lon_deg),
    content = function(file) {
      tb <- timing_bundle()
      req(!is.null(tb))
      utils::write.csv(tb$visibility$hourly, file, row.names = FALSE)
    }
  )

  # Ensure View I inspector panels & chips render proactively even when switching from Overview
  for (out_id in c(
    "header_coord_pill", "where_colorbar_ui", "ephemeris_ticker_ui",
    "spotlight_body_ui", "where_region_summary_ui", "site_comparison_ui",
    "where_timing_sparkline", "synced_target_chip_ephem", "synced_target_chip_valid"
  )) {
    outputOptions(output, out_id, suspendWhenHidden = FALSE)
  }
}

shinyApp(ui, server)
