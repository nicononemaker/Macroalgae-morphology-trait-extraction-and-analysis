# *Asparagopsis taxiformis* gametophyte morphometrics

Code for Nonemaker, Khen and Smith, *Global variability in gametophyte morphology of* Asparagopsis taxiformis *is related to biogeography and environmental conditions: an herbarium-based analysis* (submitted to *Botanica Marina*).

The study measured seven frond traits on 2,117 fronds from 799 digitized herbarium specimens of *A. taxiformis* gametophytes and related morphology to biogeographic region (Marine Ecoregions of the World) and eight long-term environmental climatologies.

The repository has two parts:

* **`extraction/`**: a semi-automated Fiji/ImageJ + Python pipeline that measures frond traits from herbarium images. See [`extraction/README.md`](extraction/README.md).
* **`analysis/`**: the R scripts that build the analysis dataset and produce the statistical results, figures and tables in the manuscript.

## Trait extraction (`extraction/`)

1. **`capture.ijm`** (Fiji/ImageJ): set the scale from the ruler, then for each frond trace the outline, the main axis and the stipe width, and mark the start and end of each branched region.
2. **`review.py`**: set the tissue mask threshold for each frond (saturation and brightness sliders, initialised by Otsu's method).
3. **`measure.py`**: rebuild each mask and write raw measurements (areas, lengths, widths, positions along the main axis). **`run_measure_all.py`** runs it on every capture batch and writes `fronds_raw.csv`.

All trait indices are computed from the raw measurements in R (`analysis/_traits.R`).

## Analysis (`analysis/`)

**Setup.** Open `Morphometric-Extraction.Rproj` in RStudio (this sets the working directory to the repo root). Set `PROJECT_ROOT` in `config.R`, or set the environment variable `AT_ROOT`, to the folder that holds your data. Outputs are written there too. To run scripts outside RStudio, set the working directory to the repo root first.

**Project folder layout** expected under `PROJECT_ROOT`:

```
PROJECT_ROOT/
├── datasets/
│   └── raw_spec_data.csv            # specimen metadata (coordinates, year, institution, catalogue number)
├── ImageJ_Analysis/MASTER/
│   ├── fronds_raw.csv               # raw per-frond measurements (run_measure_all.py)
│   ├── batch_registry.csv           # capture batches (run_measure_all.py)
│   ├── exclusions.csv               # fronds excluded from analysis (optional)
│   └── manual_edits.csv             # hand corrections (optional)
├── ENVR_DATA_SOURCES/
│   ├── climatologies/               # the eight single-layer climatology .nc files
│   ├── MEOW_Shapefiles/             # WCMC-036-MEOW-PPOW-2007-2012.shp
│   └── raw_products/                # only needed to rebuild the climatologies (script 00)
└── analysis_out/                    # figures/, tables/, cache/ (created automatically)
```

**Scripts.** Run in order. Scripts 00 and 01 can be skipped by downloading the deposited dataset (see *Data availability*).

| Script | What it does | Manuscript outputs |
|-|-|-|
| `00_build_climatologies.R` | (optional) Reduces the raw environmental products to one single-layer climatology per predictor | — |
| `01_build_dataset.R` | Computes trait indices, extracts the climatologies at each record, assigns MEOW regions, averages fronds to one row per record | `aggregated_all_fronds_all_traits_w_envr.csv` |
| `02_predictor_structure.R` | Variation, spatial structure and covariation of the eight predictors | Table S8 |
| `03_trait_regressions.R` | Trait descriptives and distributions; each trait ~ environment, OLS and spatial GLS | Fig 3; Tables S3, S11 |
| `04_pca_and_regression.R` | PCA; PC1/PC2 across regions and climate zones; PC ~ environment OLS and spatial GLS | Figs 4, 5, S1, S2, S3, S5, S6; Tables 1, S4, S5, S6, S9 |
| `05_latitude_gradient.R` | Morphology vs absolute latitude | Fig 7 |
| `06_permanova_analysis.R` | Region PERMANOVA, PERMDISP and pairwise tests; DISTLM; region vs environment variance partitioning (slow: 9,999 permutations) | Tables S7, S10, S12 |
| `07_permanova_figures.R` | Draws the PERMANOVA figures from the results cached by 06 | Figs 6, S4, S7 |

Measurement repeatability (Table S2) is checked in `extraction/measurement_repeatability.R`, since it re-runs the extraction on three repeat captures.

Shared settings and helpers are in `analysis/_common.R` (trait and predictor sets, log-transform rule, spatial GLS) and `analysis/_traits.R` (trait definitions). Output files are named by figure or table number. Files starting with `text_` hold numbers cited in the text. Fig. 1 (specimen images), Fig. 2 (trait diagram) and Table S1 (data products) were made by hand.

`run_pipeline.ps1` (Windows) runs `run_measure_all.py` and then scripts 01–07 unattended.

## Environmental predictors

| Predictor (column) | Variable | Product | Reference period |
|-|-|-|-|
| `SST_clim` | sea surface temperature | HadISST v1.1 (Met Office Hadley Centre) | 1993–2025 (self-computed) |
| `nitrate_clim` | nitrate | CMEMS Global Ocean Biogeochemistry Hindcast (BIO 001_029) | 1993–2025 (self-computed) |
| `phosphate_clim` | phosphate | CMEMS Global Ocean Biogeochemistry Hindcast (BIO 001_029) | 1993–2025 (self-computed) |
| `iron_clim` | iron | CMEMS Global Ocean Biogeochemistry Hindcast (BIO 001_029) | 1993–2025 (self-computed) |
| `spco2_clim` | surface ocean pCO₂ | CMEMS observation-based carbon (Chau et al. 2024) | 1993–2024 (self-computed) |
| `kd490_clim` | turbidity (Kd490) | ESA Ocean Colour CCI v6.0, yearly 4 km composites | 1997–2022 (self-computed) |
| `salinity_clim` | salinity | CMEMS Global Ocean Physics Reanalysis (PHY 001_030) | 1993–2016 (precomputed) |
| `wave.height` | significant wave height | CMEMS Global Ocean Waves Reanalysis (WAV 001_032) | 1993–2020 (precomputed) |

Self-computed climatologies are the mean of the monthly layers over the reference period (Kd490: the mean of the yearly composites). Precomputed monthly climatologies are averaged to a single layer. Records on or next to land are assigned the nearest ocean cell by stepping offshore in 0.05° increments (up to 1°). Biogeographic regions follow the Marine Ecoregions of the World (Spalding et al. 2007), with records outside a polygon matched to the nearest ecoregion within 50 km.

## Data availability

Specimen images and data files are not stored in this repository. A Zenodo deposit provides everything needed to rerun the analysis without the multi-GB raw environmental downloads:

> **Zenodo:** [https://doi.org/10.5281/zenodo.24701416](https://doi.org/10.5281/zenodo.24701416)

* `climatologies/`: the eight single-layer climatology rasters read by script 01
* `aggregated_all_fronds_all_traits_w_envr.csv`: the record-level analysis dataset (one row per herbarium record). Put it in `datasets/` to run scripts 02–07 directly.
* `all_specimens_all_traits.csv`: per-frond trait table
* `raw_spec_data.csv`: specimen metadata

**Rebuilding the climatologies from the raw products (several hours, several hundred GB).** Install the Copernicus Marine toolbox (`pip install copernicusmarine`, then `copernicusmarine login`), run `download/download_env_data.sh` for the CMEMS products, download HadISST, the ESA OC-CCI Kd490 yearly files and the MEOW shapefile from the links the script prints, then run `00_build_climatologies.R`.

Raw environmental data are licensed by their providers (Copernicus Marine Service, Met Office Hadley Centre, ESA Ocean Colour CCI, UNEP-WCMC). Cite the original products (manuscript Table S1) when using either the raw or the derived data.

## Requirements

* **Fiji/ImageJ** for the capture macro
* **Python 3.10+**: `pip install -r extraction/requirements.txt` (numpy, Pillow, scipy, scikit-image, matplotlib)
* **R 4.4+** with: dplyr, terra, raster, ncdf4, sf, ggplot2, patchwork, ggnewscale, car, ape, nlme, rstatix, multcompView, vegan

## Citation

If you use this code, please cite the manuscript. MIT licence (see [`LICENSE`](LICENSE)).
