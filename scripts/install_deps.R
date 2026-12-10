# scripts/install_deps.R
# Install all CRAN dependencies and LibTorch runtime required by LUNARIS.

required_pkgs <- c(
  "shiny", "terra", "reticulate", "torch",
  "ggplot2", "DT", "jsonlite", "png",
  "base64enc", "testthat", "scales", "sf"
)

missing <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  message("Installing missing CRAN packages: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org")
}

if (requireNamespace("torch", quietly = TRUE) && !torch::torch_is_installed()) {
  message("Installing LibTorch backend for 2x48 skyline surrogate...")
  torch::install_torch()
}

message("All R dependencies verified.")
