# =============================================================================
# 00_build_climatologies.R  (optional)
#
# WHAT IT DOES
#   Reduces the raw environmental downloads to one single-layer climatology
#   .nc per predictor. Skip it if you use the deposited climatologies.
#     window_mean : mean of monthly layers in CLIM_MIN..CLIM_MAX
#                   (SST, iron, nitrate, phosphate, pCO2)
#     layer_mean  : mean of all layers: the 12 monthly climatology layers
#                   (salinity, waves) or the 26 ESA OC-CCI yearly composites
#                   (Kd490, 1997-2022)
#
# MANUSCRIPT OUTPUTS
#   none directly (inputs to 01; products listed in Table S1)
#
# INPUTS
#   PRECLIM_* raw products (config.R section 5); writes the CLIM_* files
#   packages: terra
# =============================================================================

source("analysis/_common.R")
suppressPackageStartupMessages(library(terra))

# 1. Helpers -------------------------------------------------------------------
have     <- function(p) length(p) && all(nzchar(basename(p))) && all(file.exists(p))
find_var <- function(r, pats) { for (p in pats) { idx <- grep(p, names(r), ignore.case = TRUE)
if (length(idx)) return(r[[idx]]) }; NULL }

window_mean <- function(r) {                 # monthly layers -> mean over CLIM window
  yr <- suppressWarnings(as.integer(format(time(r), "%Y")))
  keep <- which(!is.na(yr) & yr >= CLIM_MIN & yr <= CLIM_MAX)
  if (!length(keep)) keep <- seq_len(terra::nlyr(r))
  mean(r[[keep]], na.rm = TRUE)
}
layer_mean  <- function(r) if (terra::nlyr(r) > 1) mean(r, na.rm = TRUE) else r  # all layers

# 2. Builder (one per predictor) -----------------------------------------------
# src      : PRECLIM_* path (file, files, or a folder of .nc)
# var_pats : name patterns to pick the variable (NULL = use all layers)
# reduce   : window_mean | layer_mean
# subds    : read only this NetCDF variable from each file (NULL = all)
build <- function(src, var_pats, reduce, varname, out, label, subds = NULL) {
  cat(label, "\n")
  if (!have(src)) { cat("  SKIP: source not found\n"); return(invisible()) }
  files <- if (length(src) == 1 && dir.exists(src))
    list.files(src, pattern = "\\.nc$", full.names = TRUE) else src
  r <- if (is.null(subds)) rast(files) else rast(files, subds = subds)
  NAflag(r) <- -1000                          # undeclared -1000 fill (HadISST)
  r <- classify(r, cbind(1e19, Inf, NA))      # also catch huge positive fills (1e20/1e30)
  v <- if (is.null(var_pats)) r else find_var(r, var_pats)
  if (is.null(v)) { cat("  SKIP: variable not found\n"); return(invisible()) }
  layer <- reduce(v)
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  writeCDF(layer, out, varname = varname, overwrite = TRUE)
  cat(sprintf("  -> %-22s range %.4f .. %.4f\n", basename(out),
              global(layer, min, na.rm=TRUE)[1,1], global(layer, max, na.rm=TRUE)[1,1]))
}

# 3. Build ---------------------------------------------------------------------
cat("Building climatology files (window", CLIM_MIN, "-", CLIM_MAX, ")\n")

#        source            variable pattern        reduction     out-var          out-file        label
build(PRECLIM_SST,      NULL,                   window_mean, "SST_clim",       CLIM_SST,      "SST (HadISST)")
build(PRECLIM_IRON,     c("^fe","iron"),        window_mean, "iron_clim",      CLIM_IRON,     "iron (BIO 001_029)")
build(PRECLIM_NO3,      c("^no3","nitrate"),    window_mean, "nitrate_clim",   CLIM_NO3,      "nitrate (BIO 001_029)")
build(PRECLIM_PO4,      c("^po4","phosphate"),  window_mean, "phosphate_clim", CLIM_PO4,      "phosphate (BIO 001_029)")
build(PRECLIM_SPCO2,    c("^spco2"),            window_mean, "spco2_clim",     CLIM_SPCO2,    "pCO2 (Chau 2024)")
build(PRECLIM_KD490,    NULL,                   layer_mean,  "kd490_clim",     CLIM_KD490,    "Kd490 (ESA OC-CCI v6.0)", subds = "kd_490")
build(PRECLIM_SALINITY, c("^so"),               layer_mean,  "salinity_clim",  CLIM_SALINITY, "salinity (PHY 001_030)")
build(PRECLIM_WAVE,     c("VHM0","wave.?height","swh"), layer_mean, "wave.height", CLIM_WAVE, "waves (WAV 001_032)")

cat("\nDone. Part 1 (01_build_dataset.R) now reads all CLIM_* files.\n")