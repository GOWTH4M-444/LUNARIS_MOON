FROM rocker/geospatial:4.4.2

ENV DEBIAN_FRONTEND=noninteractive \
    RETICULATE_PYTHON=/opt/venv/bin/python \
    PORT=10000 \
    GDAL_CACHEMAX=24 \
    OMP_NUM_THREADS=1 \
    OPENBLAS_NUM_THREADS=1 \
    MALLOC_ARENA_MAX=2

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    curl \
    python3 \
    python3-venv \
    python3-pip \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# 1. Python SPICE environment (spiceypy + numpy)
COPY scripts/requirements.txt scripts/requirements.txt
RUN python3 -m venv /opt/venv \
    && /opt/venv/bin/pip install --no-cache-dir --upgrade pip \
    && /opt/venv/bin/pip install --no-cache-dir -r scripts/requirements.txt

# 2. R packages + LibTorch C++ backend
COPY scripts/install_deps.R scripts/install_deps.R
RUN install2.r --error --skipinstalled \
    shiny terra sf reticulate torch ggplot2 DT jsonlite png base64enc testthat scales \
    && Rscript -e "options(timeout = 600); source('scripts/install_deps.R')"

# 3. Copy application code, compressed 640 m DEM, trained model & 1 km USGS grids
COPY . .

# 4. Fetch and SHA-256 verify raw NASA/NAIF SPICE, LOLA, Mazarico & LROC datasets
RUN for attempt in 1 2 3; do \
      /opt/venv/bin/python scripts/fetch_data.py && exit 0 || sleep 5; \
    done; exit 1

# 5. Non-root UID 1000 ownership for Hugging Face Spaces Docker SDK compatibility
RUN USER_NAME=$(getent passwd 1000 | cut -d: -f1); \
    if [ -z "$USER_NAME" ]; then useradd -m -u 1000 appuser; USER_NAME=appuser; fi; \
    HOME_DIR=$(getent passwd 1000 | cut -d: -f6); \
    mkdir -p "$HOME_DIR" /app; \
    chown -R 1000:1000 /app /opt/venv "$HOME_DIR"

USER 1000

EXPOSE 10000

CMD ["Rscript", "-e", "p <- suppressWarnings(as.integer(Sys.getenv('PORT', '10000'))); if (is.na(p) || p <= 0L) p <- 10000L; shiny::runApp('/app', host = '0.0.0.0', port = p)"]
