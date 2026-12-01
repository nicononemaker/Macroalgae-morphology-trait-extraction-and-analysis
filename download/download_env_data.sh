#!/usr/bin/env bash
# =============================================================================
# download_env_data.sh — fetch the raw CMEMS products for the FULL-REBUILD path.
#
# Only needed if you are rebuilding the climatologies from scratch (Part 0 /
# 00_build_climatologies.R). Most users should instead download the pre-built
# climatologies from the data deposit — see the repo README > Data availability.
#
# This downloads the four CMEMS products. SST (HadISST), Kd490 (ESA OC-CCI) and
# the MEOW shapefile are NOT on CMEMS — get those from the links at the bottom.
#
# SETUP (once):
#   pip install copernicusmarine
#   copernicusmarine login          # free CMEMS account
#
# USAGE:
#   1. set DEST below to the raw_products/ folder your config.R points at
#      (PROJECT_ROOT/ENVR_DATA_SOURCES/raw_products by default).
#   2. bash download_env_data.sh
#
# These are large (several GB each). Run on a good connection with ample disk. Folder names below match config.R's PRECLIM_*.
#
# NOTE ON DATASET IDs: verify each --dataset-id against the current CMEMS
# catalogue (`copernicusmarine describe --contains <product-number>`) before a
# long download — CMEMS occasionally revises dataset IDs when products are
# reprocessed. IDs below are the ones used for this study.
# =============================================================================
set -euo pipefail

# <<< EDIT: your raw_products folder (matches RAW_DIR in config.R)
DEST="C:/path/to/project_root/ENVR_DATA_SOURCES/raw_products"

# global bounding box + common 1993-2025 climatology window (self-computed vars)
BBOX="--minimum-longitude -180 --maximum-longitude 180 --minimum-latitude -90 --maximum-latitude 90"
START="1993-01-01"
END="2025-12-31"

mkdir -p "$DEST"

# --- BIO 001_029 : iron + nitrate + phosphate (one folder: cmems_bio) --------
echo ">> BIO 001_029 (iron, nitrate, phosphate)"
mkdir -p "$DEST/cmems_bio"
copernicusmarine subset \
  --dataset-id cmems_mod_glo_bgc_my_0.25deg_P1M-m \
  --variable fe --variable no3 --variable po4 \
  $BBOX --start-datetime "$START" --end-datetime "$END" \
  --output-directory "$DEST/cmems_bio"

# --- Carbon (Chau et al. 2024) : surface ocean pCO2 (cmems_carbon) -----------
echo ">> Carbon (pCO2 / spco2)"
mkdir -p "$DEST/cmems_carbon"
copernicusmarine subset \
  --dataset-id cmems_obs-mob_glo_bgc-car_my_irr-i \
  --variable spco2 \
  $BBOX --start-datetime "$START" --end-datetime 2024-12-01 \
  --output-directory "$DEST/cmems_carbon"

# --- PHY 001_030 : salinity monthly climatology (cmems_phy) ------------------
echo ">> PHY 001_030 (salinity)"
mkdir -p "$DEST/cmems_phy"
copernicusmarine subset \
  --dataset-id cmems_mod_glo_phy_my_0.083deg-climatology_P1M-m \
  --variable so \
  $BBOX \
  --output-directory "$DEST/cmems_phy"

# --- WAV 001_032 : significant wave height monthly climatology (cmems_wav) ----
echo ">> WAV 001_032 (wave height)"
mkdir -p "$DEST/cmems_wav"
copernicusmarine subset \
  --dataset-id cmems_mod_glo_wav_my_0.2deg-climatology_P1M-m \
  --variable VHM0 \
  $BBOX \
  --output-directory "$DEST/cmems_wav"

echo ""
echo "CMEMS downloads done. Three sources are NOT on CMEMS — get these manually:"
echo "  SST  : HadISST v1.1  -> $DEST/hadisst/HadISST_sst.nc"
echo "         https://www.metoffice.gov.uk/hadobs/hadisst/"
echo "  Kd490: ESA Ocean Colour CCI v6.0, geographic 4 km, YEARLY Kd490 composites"
echo "         1997-2022 (ESACCI-OC-L3S-K_490-MERGED-1Y_YEARLY_4km_GEO_PML_KD490_Lee-<year>-fv6.0.nc)"
echo "         -> $DEST/esacci_kd490/   https://doi.org/10.5285/5011d22aae5a4671b0cbc7d05c56c4f0"
echo "  MEOW : Marine Ecoregions of the World shapefile -> ../MEOW_Shapefiles/"
echo "         https://data.unep-wcmc.org/datasets/38"
echo ""
echo "Then run 00_build_climatologies.R (Part 0) to build the climatology files."
