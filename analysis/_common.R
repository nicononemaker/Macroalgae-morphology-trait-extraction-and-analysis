# =============================================================================
# _common.R  —  shared setup sourced at the top of every analysis script
#
# WHAT IT DOES
#   Sources config.R (paths), creates the output folders, and defines the
#   pieces every script shares: trait/predictor sets, display labels,
#   palettes, data loading, the log-transform rule, the Moran's I / spatial GLS
#   fit, and figure/table writers.
#
# FIGURES / TABLES PRODUCED
#   none
#
# INPUTS
#   config.R at the repo root (run scripts with the repo root as the working
#   directory, which opening Morphometric-Extraction.Rproj does for you)
# =============================================================================

# 1. Config + output folders ---------------------------------------------------
if (file.exists("config.R")) source("config.R") else
  if (file.exists("../config.R")) source("../config.R") else
    stop("config.R not found: open Morphometric-Extraction.Rproj or setwd() to the repo root.")

FIG_DIR   <- file.path(OUT_DIR, "figures")   # manuscript figures, named by figure number (Fig3_..., FigS1_...)
TAB_DIR   <- file.path(OUT_DIR, "tables")    # manuscript tables (Table1_..., TableS4_...); text_* = numbers cited in the text
CACHE_DIR <- file.path(OUT_DIR, "cache")     # .rds results passed from 06 to 07
for (p in c(FIG_DIR, TAB_DIR, CACHE_DIR)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

SAVE_TIFF <- TRUE   # also write LZW TIFFs of every figure (journal submission)

# 2. Variables -----------------------------------------------------------------
TRAITS <- c("length_frond_mm", "max_width_mm", "stipe_to_length_ratio",
            "solidity", "peak_position_frac", "branched_fraction", "circularity")

# the eight environmental predictors, selected a priori (all retained; collinearity
# is reported via pairwise r and VIF, not used to drop predictors)
PREDICTORS <- c("SST_clim", "nitrate_clim", "phosphate_clim", "salinity_clim",
                "wave.height", "kd490_clim", "iron_clim", "spco2_clim")

LAT <- "Latitude"; LON <- "Longitude"
MIN_N        <- 10     # minimum records per region for any region-level test
TROPIC_BOUND <- 23.5   # |latitude| boundary for the tropical / temperate split

# 3. Display labels ------------------------------------------------------------
TRAIT_LAB <- c(length_frond_mm = "Frond length", max_width_mm = "Max width",
               stipe_to_length_ratio = "Stipe width:Length", solidity = "Solidity",
               peak_position_frac = "Peak position", branched_fraction = "Branched fraction",
               circularity = "Circularity")

PRED_LAB <- c(SST_clim = "Sea surface temperature", nitrate_clim = "Nitrate",
              phosphate_clim = "Phosphate", salinity_clim = "Salinity",
              wave.height = "Wave height", kd490_clim = "Turbidity (Kd490)", iron_clim = "Iron",
              spco2_clim = "Surface ocean pCO₂")

# short labels for tables and the predictor correlation heatmap (Fig. S5)
PRED_SHORT <- c(SST_clim = "SST", salinity_clim = "SI", wave.height = "Wave",
                kd490_clim = "Kd490", nitrate_clim = "NO₃",
                phosphate_clim = "PO₄", iron_clim = "Fe", spco2_clim = "pCO₂")

# "Nitrate (log)", "Turbidity (Kd490, log)"
pred_lab <- function(p, logged = character(0)) {
  l <- unname(PRED_LAB[p])
  ifelse(!p %in% logged, l, ifelse(grepl("\\)$", l), sub("\\)$", ", log)", l), paste0(l, " (log)")))
}

# 4. Region columns + palettes -------------------------------------------------
REGION_COLS <- c(realm = "REALM", province = "PROVINC", ecoregion = "ECOREGION")
SCALE_LAB   <- c(realm = "Realm", province = "Province", ecoregion = "Ecoregion")

realm_cols <- c(  # tropical realms -> reds, temperate realms -> blues
  "Atlantic Warm Water" = "#67000d", "Indo-Pacific Warm Water" = "#a50f15",
  "Tropical Atlantic" = "#cb181d", "Tropical Eastern Pacific" = "#ef3b2c",
  "Western Indo-Pacific" = "#fb6a4a", "Central Indo-Pacific" = "#fc9272",
  "Eastern Indo-Pacific" = "#fcbba1",
  "Temperate Northern Atlantic" = "#08306b", "Temperate Northern Pacific" = "#08519c",
  "Temperate South America" = "#2171b5", "Temperate Australasia" = "#4292c6")
RED_RAMP  <- c("#67000d", "#a50f15", "#cb181d", "#ef3b2c", "#fb6a4a", "#fc9272", "#fcbba1")
BLUE_RAMP <- c("#08306b", "#08519c", "#2171b5", "#4292c6", "#6baed6", "#9ecae1")

# 5. Data helpers --------------------------------------------------------------
# record-level table with the region columns resolved and junk region labels set
# to NA. Untransformed; rows are NOT filtered here.
read_records <- function() {
  d <- read.csv(AGG_CSV, stringsAsFactors = FALSE, check.names = FALSE)
  if (!"PROVINC" %in% names(d) && "PROVINCE" %in% names(d)) d$PROVINC <- d$PROVINCE
  for (g in REGION_COLS) if (g %in% names(d)) {
    v <- trimws(as.character(d[[g]]))
    d[[g]] <- ifelse(tolower(v) %in% c("", "na", "other", "unknown"), NA, v)
  }
  d
}

# Log-transform rule (all scripts): a variable is natural-log transformed only
# if logging improves BOTH its |skewness| and its Shapiro-Wilk W. Decided from
# the data every run: traits on trait-complete records, predictors on
# environment-complete records (the regression population). Values <= 0 get an
# offset of 1% of the smallest positive value before logging.
skewness <- function(x) {                 # adjusted Fisher-Pearson G1
  x <- x[is.finite(x)]; n <- length(x); z <- x - mean(x)
  mean(z^3) / mean(z^2)^1.5 * sqrt(n * (n - 1)) / (n - 2)
}
log_offset <- function(x) {
  pos <- x[is.finite(x) & x > 0]
  off <- if (any(x <= 0, na.rm = TRUE) && length(pos)) 0.01 * min(pos) else 0
  log(x + off)
}
transform_check <- function(d, vars, type) do.call(rbind, lapply(vars, function(v) {
  x <- d[[v]][is.finite(d[[v]])]; lx <- log_offset(x)
  s0 <- skewness(x); s1 <- skewness(lx)
  w0 <- shapiro.test(x)$statistic[[1]]; w1 <- shapiro.test(lx)$statistic[[1]]
  data.frame(type, variable = v, n = length(x), skew_raw = round(s0, 3), W_raw = round(w0, 4),
             skew_log = round(s1, 3), W_log = round(w1, 4), log = abs(s1) < abs(s0) & w1 > w0)
}))
choose_transforms <- function() {
  d  <- read_records()
  dt <- d[complete.cases(d[, TRAITS]), ]
  de <- dt[complete.cases(dt[, c(PREDICTORS, LAT, LON)]), ]
  tab <- rbind(transform_check(dt, TRAITS, "trait"), transform_check(de, PREDICTORS, "predictor"))
  tf <- list(traits = tab$variable[tab$type == "trait" & tab$log],
             preds  = tab$variable[tab$type == "predictor" & tab$log], table = tab)
  cat("Log-transformed traits:    ", paste(tf$traits, collapse = ", "), "\n")
  cat("Log-transformed predictors:", paste(tf$preds, collapse = ", "), "\n")
  tf
}
log_vars <- function(d, vars) { for (v in vars) d[[v]] <- log_offset(d[[v]]); d }

# within each region, tropical if > 50% of its records sit below TROPIC_BOUND
zone_by_majority <- function(region, lat) {
  ft <- tapply(abs(lat) < TROPIC_BOUND, region, mean, na.rm = TRUE)
  setNames(ifelse(ft > 0.5, "Tropical", "Temperate"), names(ft))
}

star <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**",
                                                                        ifelse(p < .05, "*", ""))))
fmt_p <- function(p) ifelse(is.na(p), "—", ifelse(p < .001, "<0.001", sprintf("%.3f", p)))

# 6. Spatial models (used by 02, 03, 04 and 05) -----------------------------------
# Distances are straight-line (Euclidean) distances in km between records placed
# on a sphere of Earth's radius (x, y, z from lat/lon). Unlike Euclidean
# distance on raw lon/lat degrees, this does not shrink east-west distances at
# high latitude or break across the +/-180 meridian, and at the scales that
# matter here it is within a fraction of a percent of great-circle distance.
EARTH_R_KM <- 6371
sphere_xyz <- function(lat, lon) {
  la <- lat * pi / 180; lo <- lon * pi / 180
  EARTH_R_KM * cbind(x = cos(la) * cos(lo), y = cos(la) * sin(lo), z = sin(la))
}
dist_km <- function(d) as.matrix(dist(sphere_xyz(d[[LAT]], d[[LON]])))

# Moran's I on model residuals with inverse-distance weights (km); records at
# identical coordinates get weight 0
moran_resid <- function(model, d) {
  dm <- dist_km(d)
  w <- 1 / dm; diag(w) <- 0; w[!is.finite(w)] <- 0
  tryCatch(ape::Moran.I(residuals(model), w),
           error = function(e) list(observed = NA, expected = NA, p.value = NA))
}

# GLS with an exponential spatial correlation structure (corExp + nugget) on
# the same x/y/z (km) coordinates, seeded-jittered by ~10 m so identical
# coordinates don't give a singular correlation matrix. Fit from several
# starting ranges (km) and keep the best-logLik fit whose range did not
# collapse to ~0 (which silently reduces GLS to OLS). Range is reported in km.
# Returns list(fit, range, nugget) or NULL.
fit_gls <- function(formula, d, label = "") {
  set.seed(42)
  xyz <- sphere_xyz(d[[LAT]], d[[LON]]) + matrix(rnorm(3 * nrow(d), 0, 0.01), ncol = 3)
  d$.sx <- xyz[, 1]; d$.sy <- xyz[, 2]; d$.sz <- xyz[, 3]   # not .y: 03 uses .y as the response
  fits <- lapply(c(1, 10, 50, 200, 1000), function(r0) tryCatch(
    nlme::gls(formula, data = d, method = "REML",
              correlation = nlme::corExp(value = c(r0, 0.1), form = ~ .sx + .sy + .sz,
                                         nugget = TRUE)),
    error = function(e) NULL))
  fits <- Filter(Negate(is.null), fits)
  if (!length(fits)) { cat(sprintf("  [GLS %s] no start converged\n", label)); return(NULL) }
  cs_of <- function(g) coef(g$modelStruct$corStruct, unconstrained = FALSE)
  good  <- Filter(function(g) cs_of(g)[["range"]] > 0.1, fits)   # > 100 m
  pick  <- if (length(good)) good else fits
  g  <- pick[[which.max(vapply(pick, logLik, numeric(1)))]]
  cs <- cs_of(g)
  cat(sprintf("  [GLS %s] range = %.4g km, nugget = %.4g%s\n", label, cs[["range"]],
              cs[["nugget"]], if (!length(good)) "  <-- WARNING: range collapsed (= OLS)" else ""))
  list(fit = g, range = cs[["range"]], nugget = cs[["nugget"]])
}

# 7. Writers -------------------------------------------------------------------
save_fig <- function(p, name, w, h) {
  ggplot2::ggsave(file.path(FIG_DIR, paste0(name, ".png")), p, width = w, height = h,
                  dpi = 600, bg = "white", limitsize = FALSE)
  if (SAVE_TIFF)
    ggplot2::ggsave(file.path(FIG_DIR, paste0(name, ".tiff")), p, width = w, height = h,
                    dpi = 600, bg = "white", compression = "lzw", limitsize = FALSE)
  cat(sprintf("[fig] %s\n", name))
}

# A/B panel tags in the manuscript style (bold serif), for multi-panel figures
tag_panels <- function(p) p + patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold", size = 22, family = "serif"))

save_tab <- function(x, name, row.names = FALSE) {
  write.csv(x, file.path(TAB_DIR, paste0(name, ".csv")), row.names = row.names,
            fileEncoding = "UTF-8")
  cat(sprintf("[tab] %s\n", name))
}
