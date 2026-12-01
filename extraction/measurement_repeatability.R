# =============================================================================
# measurement_repeatability.R  (needs the three repeatability capture passes)
#
# WHAT IT DOES
#   Measurement repeatability. The repeatability subsample (67 fronds, 24
#   records; drawn with extraction/select_repeatability_subsample.R) was
#   captured three independent times; this script
#     1. re-runs extraction/measure.py on each of the three capture folders
#        (raw measurements only; the capture folders are only read),
#     2. turns the raw measurements into trait indices with compute_trait_indices()
#        (_traits.R), exactly as 01_build_dataset.R does for the main data,
#     3. computes ICCs for the seven analysis traits on the scale they are
#        analysed (same log rule as the analysis), at two levels:
#          frond  - each frond measured three times
#          record - fronds averaged per record within each pass, as in 01
#                   (stipe width:length recomputed as a ratio of means), which
#                   is the unit every analysis uses.
#   ICC(2,1): two-way random, absolute agreement, single measurement. This is
#   the reliability of ONE measurement pass, which is what the main data set
#   has. ICC(2,3) (mean of the three passes) is reported for reference only.
#   95% CIs: 2,000 bootstrap resamples of fronds / records.
#
#   No manual edits are applied (they are keyed to the main batches), so gross
#   capture errors in a single pass stay in. They are listed in the flags table
#   so you can see what drives a low ICC.
#
#   RE-CAPTURED RECORDS: a record whose original capture failed can be captured
#   again three times into REMEASURE_DIR/pass1, pass2, pass3 (same fronds, same
#   order). If those folders exist, every record found in them REPLACES that
#   record in the matching original pass (all of its fronds). The original
#   capture folders are never changed. Replaced records are printed and written
#   to text_icc_remeasured_records.csv.
#
# MANUSCRIPT OUTPUTS (analysis_out/tables)
#   Table S2                       ICC per trait, frond and record level
#   text_icc_flagged_fronds.csv    fronds whose three passes disagree by > 25%
#
# INPUTS
#   the three capture folders (manifest.csv, thresholds.csv, crops, traces)
#   extraction/measure.py in this repo; Python with requirements.txt installed
# =============================================================================

source("analysis/_common.R")
source("analysis/_traits.R")

# 1. Config --------------------------------------------------------------------
IMAGEJ_DIR <- dirname(MASTER_DIR)       # config.R
PASS_DIRS <- file.path(IMAGEJ_DIR, c("test_output_folder",   # pass 1
                                     "test_output_2",        # pass 2
                                     "test_output_3"))       # pass 3
RUN_MEASURE <- FALSE     # TRUE: re-measure the three original passes; FALSE: reuse
                         # their raw CSVs (re-captures in remeasure/ are always measured)
NBOOT       <- 2000
FLAG_SPREAD <- 0.25      # flag fronds whose (max - min) / mean across passes exceeds this
REMEASURE_DIR <- file.path(IMAGEJ_DIR, "remeasure")   # re-captures: pass1/ pass2/ pass3/

ICC_DIR <- file.path(OUT_DIR, "icc_repeatability")
dir.create(ICC_DIR, showWarnings = FALSE, recursive = TRUE)
raw_csv <- file.path(ICC_DIR, sprintf("pass%d_raw.csv", seq_along(PASS_DIRS)))

REM_DIRS <- file.path(REMEASURE_DIR, sprintf("pass%d", seq_along(PASS_DIRS)))
rem_ready <- all(file.exists(file.path(REM_DIRS, "manifest.csv")) &
                 file.exists(file.path(REM_DIRS, "thresholds.csv")))
if (dir.exists(REMEASURE_DIR) && !rem_ready)
  warning("remeasure/ exists but not all three passes have manifest.csv + thresholds.csv; ",
          "re-captures are NOT used this run.")
rem_csv <- file.path(ICC_DIR, sprintf("remeasure_pass%d_raw.csv", seq_along(PASS_DIRS)))

# 2. Re-measure each pass with the current measure.py ---------------------------
py <- if (nzchar(Sys.which("python"))) "python" else "py"
measure_py <- normalizePath(file.path("extraction", "measure.py"), mustWork = TRUE)
run_measure <- function(folder, out, label) {
  if (!dir.exists(folder)) stop("Capture folder not found: ", folder)
  cat(sprintf("[measure] %s: %s\n", label, folder))
  status <- system2(py, c(shQuote(measure_py), shQuote(folder), "--out", shQuote(out)))
  if (!identical(as.integer(status), 0L) || !file.exists(out))
    stop(sprintf("measure.py failed on %s (exit %s)", label, status))
}
if (RUN_MEASURE || !all(file.exists(raw_csv)))
  for (i in seq_along(PASS_DIRS)) run_measure(PASS_DIRS[i], raw_csv[i], sprintf("pass %d", i))
if (rem_ready)
  for (i in seq_along(REM_DIRS)) run_measure(REM_DIRS[i], rem_csv[i], sprintf("re-capture pass %d", i))

# 3. Raw -> trait indices -> one table per pass ---------------------------------
TF <- choose_transforms()                 # same log rule as the analysis
TRAITS_LOGGED <- intersect(TRAITS, TF$traits)

stem_of <- function(x) sub("\\.(tif|tiff|png|jpg|jpeg)$", "", trimws(basename(x)),
                           ignore.case = TRUE)
replaced <- character(0)

read_pass <- function(f, i) {
  r <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (rem_ready && file.exists(rem_csv[i])) {
    rr <- read.csv(rem_csv[i], stringsAsFactors = FALSE, check.names = FALSE)
    swap <- unique(stem_of(rr$filename))
    r <- rbind(r[!stem_of(r$filename) %in% swap, , drop = FALSE], rr[, names(r)])
    replaced <<- union(replaced, swap)
    cat(sprintf("[re-capture] pass %d: replaced %s\n", i, paste(swap, collapse = ", ")))
  }
  r <- compute_trait_indices(r)
  names(r)[names(r) == "length_main_axis_mm"] <- "length_frond_mm"
  r$filename <- sub("\\.(tif|tiff|png|jpg|jpeg)$", "", trimws(basename(r$filename)),
                    ignore.case = TRUE)
  r$pass <- i
  r
}
P <- Map(read_pass, raw_csv, seq_along(raw_csv))
if (length(replaced))
  save_tab(data.frame(record = replaced,
                      note = "original capture failed; re-captured in three new passes"),
           "text_icc_remeasured_records")

# record level, as in 01: mean over fronds, stipe ratio as a ratio of means
to_record <- function(r) {
  cols <- intersect(c(TRAITS, "stipe_width_mm"), names(r))
  a <- aggregate(r[, cols], by = list(filename = r$filename), FUN = mean, na.rm = TRUE)
  for (c_ in cols) a[[c_]][is.nan(a[[c_]])] <- NA
  a$stipe_to_length_ratio <- ifelse(is.finite(a$length_frond_mm) & a$length_frond_mm > 0,
                                    a$stipe_width_mm / a$length_frond_mm, NA)
  a
}

# 4. ICC --------------------------------------------------------------------------
# Y: n units x k passes, complete rows only. Shrout & Fleiss / McGraw & Wong.
icc2 <- function(Y) {
  n <- nrow(Y); k <- ncol(Y); gm <- mean(Y)
  msr <- k * sum((rowMeans(Y) - gm)^2) / (n - 1)
  msc <- n * sum((colMeans(Y) - gm)^2) / (k - 1)
  mse <- sum((Y - outer(rowMeans(Y), rep(1, k)) - outer(rep(1, n), colMeans(Y)) + gm)^2) /
         ((n - 1) * (k - 1))
  c(single = (msr - mse) / (msr + (k - 1) * mse + k * (msc - mse) / n),
    mean   = (msr - mse) / (msr + (msc - mse) / n))
}

wide <- function(tabs, key, trait) {
  m <- Reduce(function(a, b) merge(a, b, by = key),
              lapply(seq_along(tabs), function(i) {
                d <- tabs[[i]][, c(key, trait)]; names(d)[ncol(d)] <- paste0("p", i); d }))
  Y <- as.matrix(m[, paste0("p", seq_along(tabs))])
  ok <- rowSums(!is.finite(Y)) == 0
  if (trait %in% TRAITS_LOGGED) ok <- ok & rowSums(Y <= 0, na.rm = TRUE) == 0
  list(Y = Y[ok, , drop = FALSE], keys = m[ok, key, drop = FALSE])
}

icc_table <- function(tabs, key, level) {
  set.seed(1)
  do.call(rbind, lapply(TRAITS, function(tr) {
    w <- wide(tabs, key, tr); Y <- w$Y
    if (tr %in% TRAITS_LOGGED) Y <- log(Y)
    est  <- icc2(Y)
    boot <- t(replicate(NBOOT, icc2(Y[sample.int(nrow(Y), replace = TRUE), , drop = FALSE])))
    data.frame(Level = level, Trait = TRAIT_LAB[[tr]],
               Scale = if (tr %in% TRAITS_LOGGED) "log" else "raw",
               n = nrow(Y),
               `ICC(2,1)` = round(est[["single"]], 3),
               `95% CI` = sprintf("[%.3f, %.3f]", quantile(boot[, "single"], .025, na.rm = TRUE),
                                  quantile(boot[, "single"], .975, na.rm = TRUE)),
               `ICC(2,3) mean of passes` = round(est[["mean"]], 3),
               check.names = FALSE)
  }))
}

key_f <- c("filename", "frond")
tab_icc <- rbind(icc_table(P, key_f, "Frond"),
                 icc_table(lapply(P, to_record), "filename", "Record"))
save_tab(tab_icc, "TableS2_icc_repeatability")
print(tab_icc, row.names = FALSE)

# 5. Flag fronds whose passes disagree ------------------------------------------
flags <- do.call(rbind, lapply(TRAITS, function(tr) {
  w <- wide(P, key_f, tr); Y <- w$Y
  spread <- (apply(Y, 1, max) - apply(Y, 1, min)) / abs(rowMeans(Y))
  bad <- which(spread > FLAG_SPREAD)
  if (!length(bad)) return(NULL)
  data.frame(w$keys[bad, ], trait = tr, round(Y[bad, , drop = FALSE], 4),
             spread = round(spread[bad], 2), row.names = NULL)
}))
if (!is.null(flags)) {
  flags <- flags[order(-flags$spread), ]
  save_tab(flags, "text_icc_flagged_fronds")
  cat(sprintf("\n%d frond x trait cells disagree by > %.0f%% across passes (see text_icc_flagged_fronds)\n",
              nrow(flags), 100 * FLAG_SPREAD))
}
cat("\nmeasurement_repeatability done.\n")
