<div align="center">

<img src="docs/assets/hero_header.svg" alt="LUNARIS — South-Pole Terrain & DE421 Ephemeris Studio Banner" width="100%"/>

<br/><br/>

[![R](https://img.shields.io/badge/R-4.6%2B-171513?style=for-the-badge&logo=r&logoColor=faf7f0)](https://www.r-project.org/)
[![Three.js](https://img.shields.io/badge/Three.js-r128_WebGL-d95204?style=for-the-badge&logo=threedotjs&logoColor=white)](https://threejs.org/)
[![SPICE](https://img.shields.io/badge/NAIF_SPICE-DE421_CSPICE_N0067-0d6e66?style=for-the-badge)](https://naif.jpl.nasa.gov/)
[![Torch](https://img.shields.io/badge/PyTorch_%2F_torch-2x48_MLP_(0.389%C2%B0_MAE)-b84202?style=for-the-badge)](https://torch.mlverse.org/)
[![Validation](https://img.shields.io/badge/Validation-31_%2F_31_Passed-15803d?style=for-the-badge)](tests/validation.R)
[![License: MIT](https://img.shields.io/badge/License-MIT-534d45?style=for-the-badge)](LICENSE)

<br/>

**[Overview](#-interface-gallery) · [Principles](#%EF%B8%8F-non-negotiable-scientific-principles) · [Architecture](#-system-architecture) · [Formulation & Benchmarks](#-scientific-formulation--verified-benchmarks) · [Field Notes](#-lunar-south-pole-physics-field-notes) · [Quickstart](#-installation--github-setup)**

</div>

<br/>

> **Why the lunar south pole behaves differently:** Because the Moon's spin axis tilts only **1.54°** from the ecliptic normal, sunlight skims horizontally across south-polar craters while Earth traces vertical figure-8 libration ellipses barely `0°–8°` above the northern horizon. Elevated ridges like **Mons Mouton** stay sunlit for days; floors a few kilometers away remain in permanent cold shadow. **LUNARIS** turns raw **80 m LOLA topography**, **120 m Mazarico 18.6-year grids**, and **JPL DE421 SPICE kernels** into verifiable landing scores and hour-by-hour operational power/radio schedules.

<br/>

<div align="center">
  <img src="docs/assets/divider.svg" alt="" width="100%"/>
</div>

<br/>

## 🛰️ Non-Negotiable Scientific Principles

Every computational path in LUNARIS enforces four engineering invariants across the UI, backend scripts, and `testthat` validation harness:

| Invariant | Implementation Guarantee | Enforced Across |
| :--- | :--- | :--- |
| **1 · Strict Timing Isolation** | Long-term composite score $S \in [0, 100]$ is computed solely from static 80 m LOLA slopes and 18.6-year Mazarico averages. Mission start date, duration, horizon source, and mast height in `II · Ephemeris & Comms` can **never** influence site rankings. | `R/score.R`, `app.R`, `tests/validation.R` |
| **2 · Zero Invented Constants** | Every terrain height, slope histogram, visibility percentage, and ephemeris elevation comes directly from a cited NASA GSFC PGDA GeoTIFF, USGS ScienceBase shapefile, or NAIF SPICE kernel. | `data/SOURCES.md`, `R/*.R` |
| **3 · Absolute & View-Invariant Scoring** | Landing scores are strictly independent of which competing sites are selected and produce zero floating-point discrepancy (`0.000e+00`) across the 3D Moon map, Polar Ranking Ledger, Single-Site Dossier, and USGS 1 km Artemis III Grid. | `score_site()`, `score_sites_table()`, `score_artemis_region()` |
| **4 · Display-Only 3D WebGL** | Both Three.js scenes (`www/hero3d.js` on Overview and `www/globe.js` on Terrain & Atlas) handle surface rendering and camera choreography only—zero astrodynamics or terrain calculations occur in JavaScript. | `www/hero3d.js`, `www/globe.js` |

<br/>

<div align="center">
  <img src="docs/assets/divider.svg" alt="" width="100%"/>
</div>

<br/>

## 🖼️ Interface Gallery

<table>
  <tr>
    <td width="50%" valign="top">
      <div align="center">
        <strong>Overview — Full-Width 3D Sun–Earth–Moon Practice Diorama</strong><br/>
        <sub>Editorial <code>Cormorant Garamond</code> typography, falling-star atmosphere, 5-stage exploration ribbon, and live interactive orbital grazing model.</sub>
      </div>
      <br/>
      <img src="docs/assets/view_overview.png" alt="LUNARIS Overview Landing Page with 3D Sun-Earth-Moon Practice Diorama" width="100%"/>
    </td>
    <td width="50%" valign="top">
      <div align="center">
        <strong>I · Terrain &amp; Atlas — Open 3D Moon &amp; Sanctuary Inspector</strong><br/>
        <sub>Parameter synthesizer, HUD-culled floating crater beacons, animated 0–100 circular score ring, and live Right Sanctuary Spotlight.</sub>
      </div>
      <br/>
      <img src="docs/assets/view_atlas_pole.png" alt="LUNARIS Terrain and Atlas South Pole 3D View" width="100%"/>
    </td>
  </tr>
  <tr>
    <td width="50%" valign="top">
      <div align="center">
        <strong>Full-Sphere LROC Camera &amp; Interactive 6-Step Guided Tour</strong><br/>
        <sub>Instant Three.js pole/globe transitions with zero-blocking glass coachmarks and automatic dismissal upon tab switch.</sub>
      </div>
      <br/>
      <img src="docs/assets/view_demo_tour.png" alt="LUNARIS Interactive Guided Demo Tour on Terrain & Atlas" width="100%"/>
    </td>
    <td width="50%" valign="top">
      <div align="center">
        <strong>II · Ephemeris &amp; Comms — 2x48 Surrogate &amp; SPICE Windows</strong><br/>
        <sub>Hour-by-hour <code>DE421 / MOON_ME</code> solar &amp; Earth elevation clearance over 360° 150 km terrain horizons with ±q90 uncertainty bands.</sub>
      </div>
      <br/>
      <img src="docs/assets/view_ephemeris.png" alt="LUNARIS Ephemeris & Communications Timing Windows" width="100%"/>
    </td>
  </tr>
</table>

<br/>

<div align="center">
  <img src="docs/assets/divider.svg" alt="" width="100%"/>
</div>

<br/>

## ⚙️ System Architecture

LUNARIS separates geospatial scoring, astrodynamics ephemeris, neural terrain compression, and display rendering into distinct modules:

```mermaid
flowchart LR
    classDef data fill:#faf7f0,stroke:#e4dccb,stroke-width:1.5px,color:#171513
    classDef core fill:#fffdf9,stroke:#d95204,stroke-width:1.8px,color:#171513
    classDef ephem fill:#fffdf9,stroke:#0d6e66,stroke-width:1.8px,color:#171513
    classDef ui fill:#f4efe4,stroke:#534d45,stroke-width:1.5px,color:#171513

    subgraph SOURCES ["Cited Planetary Archives (SHA-256 Verified)"]
      D1["LOLA 80 m DEM & Slope<br/>LDEM / LDSM GeoTIFF"]:::data
      D2["Mazarico 120 m 18.6-yr<br/>Sun & Earth Grids"]:::data
      D3["NAIF SPICE Kernels<br/>DE421 + MOON_ME + PCK"]:::data
      D4["USGS Artemis III Grids<br/>1 km Candidate Shapefiles"]:::data
    end

    subgraph SCORING ["Decoupled Site Scoring Pipeline"]
      S1["R/terrain.R<br/>1 km Circular Slope Filter"]:::core
      S2["R/score.R<br/>Bilinear Extraction & S (0-100)"]:::core
    end

    subgraph TIMING ["Independent Ephemeris & Skyline Pipeline"]
      T1["R/surrogate.R<br/>872 KB Spatial-Delta 640 m DEM<br/>+ 2x48 Torch Skyline Net"]:::ephem
      T2["R/ephemeris.R<br/>Batched SPICE spkcpo (LT+S)"]:::ephem
      T3["R/visibility.R<br/>Power/Radio Windows & TUS"]:::ephem
    end

    subgraph FRONTEND ["R Shiny Server + Display-Only WebGL (app.R)"]
      U1["www/hero3d.js & stars.js<br/>3D Sun-Earth-Moon Overview + Meteors"]:::ui
      U2["www/globe.js & tour.js<br/>3D LROC Polar Globe + Guided Tour"]:::ui
      U3["Sanctuary Inspector, Ephemeris Charts & Audit Lab"]:::ui
    end

    D1 --> S1 --> S2
    D2 --> S2
    D4 --> S2
    D1 --> T1
    D3 --> T2 --> T3
    T1 --> T3

    S2 -->|"Absolute Score (never reads Timing)"| U3
    S2 --> U2
    T3 -->|"Hourly Clearances Only"| U3
    U1 --- U2
```

<br/>

<div align="center">
  <img src="docs/assets/divider.svg" alt="" width="100%"/>
</div>

<br/>

## 📐 Scientific Formulation & Verified Benchmarks

### 1 · Multi-Criteria Composite Score

At any south-polar coordinate $(\phi, \lambda) \in [-90^\circ, -80^\circ]$:

$$c_1(\phi, \lambda, \theta_{\max}) = 100 \times \frac{\text{count}(\text{slope}_i < \theta_{\max} \mid r_i \le 1000\text{ m})}{N_{\text{valid}}} \qquad (\text{default } \theta_{\max} = 8^\circ)$$

$$c_2(\phi, \lambda) = \text{Bilinear}\!\left(\text{Mazarico Sun}_{120\text{ m}}, \phi, \lambda\right), \qquad c_3(\phi, \lambda) = \text{Bilinear}\!\left(\text{Mazarico Earth}_{120\text{ m}}, \phi, \lambda\right)$$

$$S = \frac{w_1\,c_1 + w_2\,c_2 + w_3\,c_3}{w_1 + w_2 + w_3} \in [0, 100] \qquad (\text{default } w = (4, 3, 3))$$

<br/>

<div align="center">
  <img src="docs/assets/chart_scores.svg" alt="Top Ranked Artemis Lunar South-Pole Sanctuaries Score Benchmark" width="100%"/>
</div>

<br/>

### 2 · Curated Artemis Candidate Scorecards ($w = (4,3,3),\ \theta_{\max} = 8^\circ$)

| Rank | Candidate Sanctuary | Latitude | Longitude | Flat Ground $c_1$ | Long-Term Sun $c_2$ | Long-Term Earth $c_3$ | Composite Score $S$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **#1** | **Mons Mouton Plateau** | `84.375° S` | `+33.15° E` | `100.0%` | `46.5%` | `99.7%` | **`83.85`** |
| **#2** | **Nobile Rim 2** | `83.57° S` | — | `100%` | `47%` | `78%` | **`78.0`** |
| **#3** | **Nobile Rim 1** | `85.03° S` | `+37.14° E` | `83%` | `47%` | `99%` | **`77.0`** |
| **#4** | **Malapert Massif** | `85.998° S` | `+3.09° E` | `78.3%` | `48.4%` | `97.2%` | **`75.00`** |
| **#5** | **Mons Mouton Rim** | `85.25° S` | — | `82%` | `46%` | `89%` | **`73.0`** |
| **#6** | **Haworth** | `86.84° S` | — | `100%` | `43%` | `61%` | **`71.0`** |
| **#7** | **Slater Plain** | `87.81° S` | — | `99%` | `51%` | `44%` | **`68.0`** |

> Under robustness stress-testing across **275 scenarios** (`55` weight triples × `5` slope thresholds $\{5^\circ, 8^\circ, 10^\circ, 12^\circ, 15^\circ\}$), **Mons Mouton** ranks `#1` in **75.3%** of all combinations.

<br/>

### 3 · Independent Validation & `2×48` Torch Surrogate Audit

Every figure below is executed programmatically inside [`tests/validation.R`](tests/validation.R) (`[ FAIL 0 | WARN 0 | SKIP 0 | PASS 31 ]`):

<div align="center">
  <img src="docs/assets/chart_validation.svg" alt="LUNARIS Validation Benchmarks Summary" width="100%"/>
</div>

<br/>

| Validation Check | Requirement / Tolerance | Observed Benchmark Result | Status |
| :--- | :---: | :--- | :---: |
| **IAU 2015 Lunar Rotation Parity** | $\Delta \le 0.005^\circ$ | `0.000000°` (`IAU_MOON` vs R), `0.002955°` max (`MOON_ME` vs IAU 2015) | ✅ Pass |
| **Dual-Path SPICE Visibility Agreement** | $\Delta \le 0.30^\circ$ | `0.0072°` max Sun diff (`spkcpo` vs `J2000 spkpos+pxform`), `0.0001°` Earth clearance | ✅ Pass |
| **18.6-Year Skyline vs. NASA Mazarico Map** | Pearson $r > 0.99$ | **`r = 0.99612`** across 19 south-pole benchmark coordinates | ✅ Pass |
| **Compressed Terrain Storage Budget** | Under `1 MB` | **`893,268` bytes (`872.33 KB`)** spatial-delta quantized `640 m` RDS | ✅ Pass |
| **`2×48` Ray-Conditioned Surrogate Accuracy** | `~1°` held-out MAE | **`0.3894°`** test MAE (`conformal_q90 = 0.9544°`), vs `1.3453°` 360-out baseline | ✅ Pass |
| **Fresh Off-Curated Coordinate Generalization** | Live `80 m` DEM check | **`0.1428°`** MAE at `(-86.25°, -42.0°)` against full 80 m LOLA ray-cast | ✅ Pass |
| **Mons Mouton Benchmark Score** | Reproduces `~81–84` cleanly | **`c1=100.00, c2=46.45, c3=99.73 -> S=83.85`** (bit-identical across map/table/grid) | ✅ Pass |

<br/>

<div align="center">
  <img src="docs/assets/divider.svg" alt="" width="100%"/>
</div>

<br/>

## 📖 Lunar South-Pole Physics Field Notes

<details open>
<summary><strong>1 · Grazing ~1.54° Solar Obliquity & Persistent Sunlight Sanctuaries</strong></summary>
<br/>
Unlike equatorial sites experiencing symmetric ~354-hour days and nights, south-polar illumination depends critically on sub-kilometer horizon obstruction. Over our 30-day winter mission sample starting `2027-01-01`, <strong>Mons Mouton</strong> sustains <strong>46.5%</strong> solar duty (a continuous <code>335 hr</code> power-on window) and <strong>99.7%</strong> long-term Earth visibility, whereas crater floors immediately downslope fall into multi-week shadows.
</details>

<details>
<summary><strong>2 · Topocentric Earth Libration Loops & Direct-to-Earth Outages</strong></summary>
<br/>
In <code>II · Ephemeris &amp; Comms</code>, plotting SPICE <code>DE421</code> topocentric <code>(earth_az_deg, earth_el_deg)</code> over a 30-day draconic cycle reveals Earth tracing an unmistakable inclined optical libration ellipse low along the northern azimuths. Whenever the lower arc of that loop dips behind a ridge in the 360° 150 km DEM horizon curve, direct-to-Earth RF links drop cleanly into predicted <code>radio-off</code> blackout intervals with exact <code>time_until_set_hr</code> countdowns.
</details>

<details>
<summary><strong>3 · Spatial-Delta Compression & Ray-Conditioned <code>2×48</code> Neural Skylines</strong></summary>
<br/>
Ray-casting full <code>80 m</code> LOLA GeoTIFFs out to <code>150 km</code> across all 360 azimuths is ideal for curated rims (cached in <code>data/compressed/curated_horizons.rds</code>), whereas arbitrary map clicks need instant sub-second inference from a compact footprint. Encoding azimuth-directional elevation profiles from our <strong>872.33 KB</strong> quantized 640 m DEM through a <code>2 hidden layers × 48 units</code> PyTorch MLP (<code>models/skyline_net.pt</code>) cuts held-out skyline MAE from <code>1.3453°</code> (direct 360-output) to <strong><code>0.3894°</code></strong> with split-conformal ±q90 bands.
</details>

<br/>

<div align="center">
  <img src="docs/assets/divider.svg" alt="" width="100%"/>
</div>

<br/>

## 🗂️ Repository Structure & Citations

```text
lunar-navigator/
├── app.R                                # Main LUNARIS R Shiny UI & decoupled reactive server
├── Dockerfile                           # Reproducible R 4.4.2 + LibTorch + SPICE cloud image
├── render.yaml                          # Render Blueprint (Docker runtime, Standard >= 2 GB RAM)
├── R/
│   ├── terrain.R                        # Stereographic projection, LOLA 1 km slope, 150 km 360° skyline
│   ├── ephemeris.R                      # Batched spiceypy DE421 topocentric + IAU 2015 rotation check
│   ├── visibility.R                     # Hourly power/radio windows, TUS countdown, dual-path check
│   ├── score.R                          # Absolute c1/c2/c3/S engine, sensitivity sweeps, USGS 1 km grids
│   └── surrogate.R                      # 872 KB delta-compressed 640 m DEM + 2x48 torch skyline trainer
├── www/
│   ├── hero3d.js                        # Interactive 3D Sun–Earth–Moon landing diorama (display-only)
│   ├── globe.js                         # Interactive 3D LROC Moon + curved South Polar cap (display-only)
│   ├── stars.js                         # Falling shooting-star canvas, nav slider & panel morph engine
│   ├── tour.js                          # 6-step guided Demo Tour with automatic tab-switch cleanup
│   ├── styles.css                       # Warm-alabaster luxury theme & Cormorant Garamond typography
│   ├── polar_display_cache.rds          # Pre-gridded -80..-90 S display cache for fast polar tinting
│   ├── hero_south_pole.png              # 80 m LOLA south-pole relief preview asset
│   └── moon_texture.jpg                 # NASA SVS 4720 / LROC WAC global basemap (display-only)
├── data/
│   ├── compressed/
│   │   ├── south_pole_dem_640m.rds      # 872.33 KB spatial-delta quantized lunar south-pole DEM
│   │   └── curated_horizons.rds         # Exact 80 m 360-deg skylines for 11 curated candidate sites
│   ├── SOURCES.md                       # Complete SHA-256 checksums & cited NASA/NAIF/USGS URLs
│   └── usgs/                            # Bundled lightweight USGS Artemis III 1 km shapefiles (~1.2 MB)
├── models/
│   ├── skyline_net.pt                   # Trained 2x48 ray-conditioned torch model + conformal q90
│   └── skyline_net_weights.rds          # 15 KB exported weight matrices (exact GELU parity, zero libtorch RAM)
├── scripts/
│   ├── install_deps.R                   # Installs CRAN geospatial, Shiny, torch & testthat dependencies
│   ├── fetch_data.py                    # Downloads & SHA-256 verifies raw LOLA, Mazarico, SPICE, LROC
│   └── requirements.txt                 # Python dependencies (`spiceypy==8.4.0`, `numpy>=2.0`)
├── tests/
│   ├── validation.R                     # Full 31-check scientific benchmark suite
│   └── test_*_isolated.R                # Module-by-module isolated verification scripts
└── docs/assets/                         # Editorial SVGs, charts & verified UI showcase screenshots
```

<br/>

## 🚀 Installation & GitHub Quickstart

> [!NOTE]
> Large multi-hundred-megabyte raw GeoTIFFs (`LDEM_80S` 189 MB, `LDSM_80S` 241 MB, `AVGVISIB` rasters, NAIF SPICE `.bsp`, and USGS `.zip` grids) are excluded from Git via `.gitignore` and reproduced verbatim with SHA-256 verification using `scripts/fetch_data.py`.

### 1 · Clone & Configure Python SPICE (`spiceypy`)

```bash
git clone https://github.com/GOWTH4M-444/LUNARIS_MOON.git
cd LUNARIS_MOON

python -m venv .venv
# Windows: .venv\Scripts\activate  |  Linux/macOS: source .venv/bin/activate
pip install -r scripts/requirements.txt
```

Copy `.Renviron.example` to `.Renviron` and set `RETICULATE_PYTHON` to your `.venv` Python interpreter path:

```bash
cp .Renviron.example .Renviron
```

### 2 · Install R Dependencies & Fetch Planetary Archives

```bash
Rscript scripts/install_deps.R
python scripts/fetch_data.py
```

*(Lightweight `1 km` USGS Artemis III candidate region shapefiles are already bundled in Git under `data/usgs/`. Optionally retrieve full `100 m` / `10 m` shapefiles from USGS ScienceBase item `671a6fa8d34efed5620f89f8`.)*

### 3 · Run All 31 Scientific Validation Checks & Launch App

```bash
Rscript -e "testthat::test_file('tests/validation.R', reporter = 'progress', stop_on_failure = TRUE)"
Rscript -e "shiny::runApp('.', host = '127.0.0.1', port = 3838, launch.browser = TRUE)"
```

### 4 · Cloud Deployment (`Hugging Face Spaces` / `Docker` / `Render`)

LUNARIS ships with [`Dockerfile`](Dockerfile), [`.dockerignore`](.dockerignore), and [`render.yaml`](render.yaml) on top of `rocker/geospatial:4.4.2` (`R` + `terra` + `torch` + `/opt/venv` `spiceypy`), runs safely as non-root `UID 1000`, and fetches/SHA-256 verifies all NASA/NAIF planetary datasets during container build.

- **Render Blueprint / Web Service**: Connect `GOWTH4M-444/LUNARIS_MOON` (`render.yaml` / `PORT=10000`). At web runtime, [app.R](app.R) uses exported `matrix_gelu` weights (`skyline_net_weights.rds`) so startup avoids `libtorch` overhead (`MALLOC_ARENA_MAX=2`, `GDAL_CACHEMAX=24`, `terraOptions(memmax = 0.05)`); use Render **`Standard` (`2 GB RAM`)** if heavy concurrent SPICE + USGS 1 km grid bursts exceed `512 MiB`.
- **Local Docker Run**: `docker build -t lunaris-moon . && docker run --rm -p 10000:10000 lunaris-moon`
- **Hugging Face Spaces (Docker SDK)**: Push `hf-space` (`git push --force <HF_SPACE_URL> hf-space:main`) with env `PORT=7860` (`CPU basic`: `16 GB RAM`, `2 vCPU` free).

Open **`http://127.0.0.1:3838`** in your browser — click **`Take Guided Atlas Tour`** from the Overview hero or **`Demo Tour`** inside `I · Terrain & Atlas` to walk through the 3D Moon, active sanctuary spotlight, USGS 1 km grid scorer, and DE421 mission window workbench.

<br/>

<div align="center">
  <img src="docs/assets/view_validation.png" alt="LUNARIS Validation Lab & SHA-256 Data Manifest" width="92%"/>
</div>

<br/>

<div align="center">
  <img src="docs/assets/footer_banner.svg" alt="LUNARIS Footer Attribution" width="100%"/>
</div>
