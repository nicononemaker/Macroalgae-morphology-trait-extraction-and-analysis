# Asparagopsis morphometrics pipeline

A semi-automated pipeline for extracting morphometric traits from suitable digitized macroalgae herbarium specimens via a Fiji/ImageJ macro, requiring manual tracing, and two Python scripts: threshold approval, then automated trait value computation.

The pipeline was built to quantify global morphological diversity in *Asparagopsis taxiformis* gametophytes; however, it is applicable to other taxa.

## Pipeline overview

Run each on a folder of specimen images:

**`capture.ijm`** (Fiji/ImageJ) — set scale via the attached ruler for each herbarium record. For up to three fronds per record: trace the frond outline, trace the length of the main axis, measure basal stipe width, and designate the starts and ends of branched regions. This script saves a crop of each frond and the traced coordinates. Cumulatively writes `manifest.csv`, `*_crop.png`, `*_mainaxis.txt`, `*_stipe.txt`, and `*_branched.txt`.

**`review.py`** — interactive thresholding for each frond crop, showing the cropped frond image with an initial threshold mask estimate overlaid in red and two sliders (saturation min, brightness min). Use the sliders to adjust values until only thallus is masked, then Accept (or Skip, flagging a frond as unusable). Approved cutoffs are written to `thresholds.csv`.

**`measure.py`** — fully automated portion; rebuilds each frond's mask with the approved thresholds and writes its **raw** measurements (areas, lengths, widths, positions along the main axis). Writes `measurements.csv`. Every trait index is computed from these in R (`analysis/_traits.R`), so each definition lives in one place.

**`run_measure_all.py`** — runs `measure.py` on every capture batch listed in a project's `batch_registry.csv` (with each batch's settings), drops the fronds in `exclusions.csv`, and writes one table, `fronds_raw.csv`, for the R analysis.

**`review_subset.py`** — re-opens the threshold review for a list of fronds across batches (for corrections after measuring).

**`select_repeatability_subsample.R`** — draws the stratified random subsample of records (by frond size, collection year and institution) that was measured three times for the repeatability analysis (`measurement_repeatability.R`).

**`measurement_repeatability.R`** — re-measures the three repeat captures with `measure.py` and computes ICCs per trait (manuscript Table S2). Run from the repo root in R: `source("extraction/measurement_repeatability.R")`.

```
images/ ──capture.ijm──▶ manifest.csv + *_crop.png + *_mainaxis.txt
                          (+ *_stipe.txt, *_branched.txt)
        ──review.py────▶ thresholds.csv
        ──measure.py───▶ measurements.csv          (one batch)
  run_measure_all.py ──▶ fronds_raw.csv        (all batches, for R)
```

## Traits measured

`measure.py` writes raw measurements per frond: area, convex-hull area, perimeter, main-axis length, width profile length, max / median / mean width, distance from the base to the widest point, stipe width, branched length and number of branched segments, distance from the base to where branching begins, and the area and convex-hull area of the branched region. `main_axis_direction` records whether the main axis was traced from the base or the tip (the base is the end nearer the stipe-width line); base-referenced measurements are already corrected for it. A `qc_flags` column marks fronds whose measurements look implausible (an outlier max width, a max width exceeding frond length, or a mask fragmented into many pieces) as a visual-check flag, never an auto-reject.

The indices used in the analysis (circularity, solidity, branched-region solidity, perimeter-over-root-area, aspect ratio, width shape factor, peak-width position, branched fraction, stipe length, branching initiation, stipe-to-length and stipe-to-max-width ratios) are computed from these in `analysis/_traits.R`, which lists every definition.

Thresholding is initialized by Otsu's method (Otsu 1979) and refined manually per frond in the review step.

## Requirements

* **Fiji / ImageJ** for the capture macro
* **Python 3.10+** with the packages in `requirements.txt`:

```
pip install -r requirements.txt
```

(numpy, Pillow, scipy, scikit-image, matplotlib)

## Usage

```bash
# 1. In Fiji: Plugins > Macros > Run… > capture.ijm
#    Choose the image folder, then the output folder when prompted.

# 2. Interactive threshold review
python review.py /path/to/output_folder

# 3. Measure one batch
python measure.py /path/to/output_folder

# or every batch in a project at once (reads batch_registry.csv, exclusions.csv)
python run_measure_all.py /path/to/MASTER            # add --overlay for diagnostic images
```

Useful `measure.py` options:

|Option|Default|Purpose|
|-|-|-|
|`--max-gap-mm`|1.5|Max background gap the width march bridges|
|`--max-fill-hole-mm2`|1.0|Fill only interior holes smaller than this (threshold speckle)|
|`--bridge-tape-mm`|0 (off)|Morphological close to reconnect branches severed by tape strips|
|`--overlay`|off|Save a per-frond diagnostic overlay image (branched region outlined)|
|`--out`|`measurements.csv` in the folder|Write results elsewhere (the capture folder is then only read)|

All three scripts support **resume**: re-running on the same folder skips work already completed (`capture.ijm` and `review.py` skip finished fronds; `measure.py` regenerates from what's present).

## Notes

* The `.gitignore` deliberately excludes specimen images, coordinate files, and result CSVs, so only the code is versioned. Point the scripts at a local data folder outside the repo.
* `measure.py` also reads captures made with the earlier file names (`*_midrib.txt`, `*_bushy.txt`).
* `capture.ijm` assumes a 10 mm scale line (`known_mm`) and up to 3 fronds per sheet (`expected_fronds`); both are constants at the top of the macro.

## License

MIT — see [LICENSE](LICENSE).
