# =============================================================================
# config.R  —  set your paths ONCE here; every analysis script sources this file.
#
# Usage: open Morphometric-Extraction.Rproj in RStudio (sets the working
# directory), edit PROJECT_ROOT below, then run the scripts in order.
#
# The ONLY line you MUST edit is PROJECT_ROOT. Everything else derives from it
# and assumes the folder layout described in the README ("Project folder
# layout"). Adjust the sub-folder names in sections 4-5 only if your downloads
# use different names.
# =============================================================================

# --- 1. THE ONE PATH YOU MUST SET --------------------------------------------
# Absolute path to your PROJECT folder (holds data + outputs; NOT the code repo).
# Use forward slashes even on Windows. Either edit the default below or set the
# environment variable AT_ROOT (e.g. in ~/.Renviron) so this file never changes.
PROJECT_ROOT <- Sys.getenv("AT_ROOT", "C:/path/to/project_root")   # <<< EDIT THIS ONE LINE

# --- 2. inputs (derived from PROJECT_ROOT) -----------------------------------
# MASTER holds the capture-batch bookkeeping and measure.py's output:
#   fronds_raw.csv      raw per-frond measurements (extraction/run_measure_all.py)
#   exclusions.csv      fronds dropped from the analysis (optional)
#   manual_edits.csv    hand corrections, applied in 01 (analysis/_traits.R; optional)
MASTER_DIR       <- file.path(PROJECT_ROOT, "ImageJ_Analysis", "MASTER")
FRONDS_RAW_CSV   <- file.path(MASTER_DIR, "fronds_raw.csv")
EXCLUSIONS_CSV   <- file.path(MASTER_DIR, "exclusions.csv")
MANUAL_EDITS_CSV <- file.path(MASTER_DIR, "manual_edits.csv")
RAW_CSV          <- file.path(PROJECT_ROOT, "datasets", "raw_spec_data.csv")  # cleaned specimen metadata

# --- 3. outputs (created automatically) --------------------------------------
DATASETS_DIR <- file.path(PROJECT_ROOT, "datasets")            # built datasets
OUT_DIR      <- file.path(PROJECT_ROOT, "analysis_out")        # figures + tables
dir.create(DATASETS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT_DIR,      showWarnings = FALSE, recursive = TRUE)

# the record-level dataset 01 builds and 02-07 read (one name, one place)
AGG_CSV <- file.path(DATASETS_DIR, "aggregated_all_fronds_all_traits_w_envr.csv")

# --- 4. CLIMATOLOGY FILES  (Part 1 reads these — the only env input needed) ---
# One single-layer .nc per predictor (eight). If you downloaded the deposited data
# (see README > Data availability), point DATASRC_DIR at that download and these
# resolve automatically. If you rebuild with Part 0 (00_build_climatologies.R),
# it writes the files to exactly these paths. Swap any single path to try a
# different data source for one predictor.
DATASRC_DIR <- file.path(PROJECT_ROOT, "ENVR_DATA_SOURCES")

CLIM_SST       <- file.path(DATASRC_DIR, "climatologies", "sst_climatology.nc")        # SST_clim
CLIM_IRON      <- file.path(DATASRC_DIR, "climatologies", "iron_climatology.nc")       # iron_clim
CLIM_NO3       <- file.path(DATASRC_DIR, "climatologies", "nitrate_climatology.nc")    # nitrate_clim
CLIM_PO4       <- file.path(DATASRC_DIR, "climatologies", "phosphate_climatology.nc")  # phosphate_clim
CLIM_SPCO2     <- file.path(DATASRC_DIR, "climatologies", "spco2_climatology.nc")      # spco2_clim
CLIM_KD490     <- file.path(DATASRC_DIR, "climatologies", "kd490_climatology.nc")      # kd490_clim
CLIM_SALINITY  <- file.path(DATASRC_DIR, "climatologies", "salinity_climatology.nc")   # salinity_clim
CLIM_WAVE      <- file.path(DATASRC_DIR, "climatologies", "wave_climatology.nc")       # wave.height (VHM0)

# biogeographic regions (Marine Ecoregions of the World shapefile)
CLIM_MEOW      <- file.path(DATASRC_DIR, "MEOW_Shapefiles", "WCMC-036-MEOW-PPOW-2007-2012.shp")

# --- 5. RAW SOURCES  (Part 0 only — 00_build_climatologies.R reads these) -----
# Needed ONLY to rebuild a climatology from scratch (see README > full-rebuild
# path + download/download_env_data.sh). Leave any line "" if you use the
# deposited/pre-built climatology for that predictor instead. Part 1 never
# touches these. Folder names below are the templates the README instructs you
# to create; point them at your actual downloads if they differ.
RAW_DIR <- file.path(DATASRC_DIR, "raw_products")

PRECLIM_SST       <- file.path(RAW_DIR, "hadisst",    "HadISST_sst.nc")   # monthly SST
PRECLIM_IRON      <- file.path(RAW_DIR, "cmems_bio")  # folder; var fe  picked by name
PRECLIM_NO3       <- file.path(RAW_DIR, "cmems_bio")  # folder; var no3 picked by name
PRECLIM_PO4       <- file.path(RAW_DIR, "cmems_bio")  # folder; var po4 picked by name
PRECLIM_SPCO2     <- file.path(RAW_DIR, "cmems_carbon")  # folder; monthly spco2 picked by name
PRECLIM_KD490     <- file.path(RAW_DIR, "esacci_kd490")  # folder; ESA OC-CCI v6.0 yearly Kd490 files (1997-2022)
# salinity and waves download AS monthly (12-layer) climatologies; Part 0
# averages each to one layer. Point at the downloads:
PRECLIM_SALINITY  <- file.path(RAW_DIR, "cmems_phy")    # folder; var so picked by name
PRECLIM_WAVE      <- file.path(RAW_DIR, "cmems_wav", "waves.nc")   # var VHM0

# climatology window for the self-computed products (SST, fe, no3, po4, pCO2);
# Kd490 uses every year available (1997-2022)
CLIM_MIN <- 1993
CLIM_MAX <- 2025
