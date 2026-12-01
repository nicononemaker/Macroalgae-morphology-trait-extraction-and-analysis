# =============================================================================
# _traits.R  —  frond trait indices, computed from measure.py's raw measurements
#
# WHAT IT DOES
#   Defines every derived frond trait in one place. measure.py writes raw
#   measurements only (areas, lengths, widths, positions along the main axis);
#   compute_trait_indices() turns them into the indices used in the analysis.
#   apply_manual_edits() applies MASTER/manual_edits.csv: edits to raw columns go
#   in BEFORE the indices are computed (so a corrected width or length carries
#   through to every index built from it), edits to index columns go in after.
#
# FIGURES / TABLES PRODUCED
#   none (sourced by 01_build_dataset.R and extraction/measurement_repeatability.R)
#
# INPUTS
#   a data frame read from MASTER/fronds_raw.csv (extraction/run_measure_all.py)
#   MANUAL_EDITS_CSV (config.R)
#
# TRAIT DEFINITIONS (per frond; A = area, P = perimeter, L = main-axis length,
# all along-axis fractions use the full traced length L; profile_length_mm is QC only)
#   circularity              4*pi*A / P^2
#   solidity                 A / convex-hull area  (whole frond, stipe included)
#   branched_solidity        same, for the tissue beside the branched segments only
#   perim_over_sqrt_area     P / sqrt(A)
#   aspect_ratio             L / median width
#   width_shape_factor       mean width / max width
#   peak_position_frac       base-to-widest-point distance / L  (0 = base, 1 = tip)
#   branched_fraction        branched length / L
#   stipe_length_mm          L - branched length
#   branch_initiation_frac   base-to-first-branching distance / L
#   stipe_to_length_ratio    stipe width / L   (01 recomputes it per record from
#                            the record means, as in the manuscript)
#   stipe_to_max_width_ratio stipe width / max width
# =============================================================================

# raw columns written by measure.py (edits to these are applied before the indices)
RAW_TRAIT_COLS <- c("px_per_mm", "area_mm2", "hull_area_mm2", "perimeter_mm",
                    "length_main_axis_mm", "profile_length_mm",
                    "max_width_mm", "median_width_mm", "mean_width_mm", "peak_width_from_base_mm",
                    "stipe_width_mm", "branched_length_mm", "n_branched_segments", "branch_start_mm",
                    "branched_area_mm2", "branched_hull_area_mm2", "n_components")

# 1. Indices -------------------------------------------------------------------
# Indices are rounded to 4 dp and raw size columns to 4 dp, matching the
# manuscript tables (indices are computed from the unrounded raw values).
compute_trait_indices <- function(r) {
  ratio <- function(a, b) ifelse(is.finite(a) & is.finite(b) & b > 0, a / b, NA_real_)
  A  <- r$area_mm2;            P  <- r$perimeter_mm
  L  <- r$length_main_axis_mm
  br <- r$branched_length_mm
  r$circularity              <- ratio(4 * pi * A, P^2)
  r$solidity                 <- pmin(ratio(A, r$hull_area_mm2), 1)
  r$branched_solidity        <- pmin(ratio(r$branched_area_mm2, r$branched_hull_area_mm2), 1)
  r$perim_over_sqrt_area     <- ratio(P, sqrt(A))
  r$aspect_ratio             <- ratio(L, r$median_width_mm)
  r$width_shape_factor       <- ratio(r$mean_width_mm, r$max_width_mm)
  r$peak_position_frac       <- ratio(r$peak_width_from_base_mm, L)
  r$branched_fraction        <- ratio(br, L)
  r$stipe_length_mm          <- ifelse(is.finite(br) & is.finite(L), pmax(L - br, 0), NA_real_)
  r$branch_initiation_frac   <- ratio(r$branch_start_mm, L)
  r$stipe_to_length_ratio    <- ratio(r$stipe_width_mm, L)
  r$stipe_to_max_width_ratio <- ratio(r$stipe_width_mm, r$max_width_mm)
  idx <- c("circularity", "solidity", "branched_solidity", "perim_over_sqrt_area",
           "aspect_ratio", "width_shape_factor", "peak_position_frac", "branched_fraction",
           "stipe_length_mm", "branch_initiation_frac", "stipe_to_length_ratio",
           "stipe_to_max_width_ratio")
  for (c_ in c(idx, setdiff(RAW_TRAIT_COLS, c("px_per_mm", "n_branched_segments", "n_components"))))
    r[[c_]] <- round(r[[c_]], 4)
  r
}

# 2. Hand edits ----------------------------------------------------------------
# manual_edits.csv columns: batch, filename, frond, column, set_to ("(blank)" =
# NA), apply (yes/no), plus notes. stage = "raw" applies edits to raw columns,
# stage = "index" applies the rest.
apply_manual_edits <- function(r, edits_csv, stage = c("raw", "index")) {
  stage <- match.arg(stage)
  if (!nzchar(edits_csv) || !file.exists(edits_csv)) return(r)
  e <- read.csv(edits_csv, stringsAsFactors = FALSE, colClasses = "character")
  e <- e[tolower(trimws(e$apply)) %in% c("yes", "y", "true", "1"), ]
  e <- e[(e$column %in% RAW_TRAIT_COLS) == (stage == "raw"), ]
  key_r <- paste(r$batch, r$filename, r$frond, sep = "|")
  n_done <- 0
  for (i in seq_len(nrow(e))) {
    hit <- which(key_r == paste(e$batch[i], e$filename[i], e$frond[i], sep = "|"))
    if (!length(hit) || !e$column[i] %in% names(r)) {
      warning(sprintf("manual edit not applied (no such frond/column): %s frond %s, %s",
                      e$filename[i], e$frond[i], e$column[i]))
      next
    }
    v <- trimws(e$set_to[i])
    r[[e$column[i]]][hit] <- if (v %in% c("", "(blank)", "NA")) NA else as.numeric(v)
    n_done <- n_done + 1
  }
  cat(sprintf("    %d manual edits applied to %s columns\n", n_done, stage))
  r
}
