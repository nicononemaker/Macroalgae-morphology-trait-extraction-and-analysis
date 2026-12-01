# =============================================================================
# 03_trait_regressions.R
#
# WHAT IT DOES
#   1. Describes the seven traits on every trait-complete record:
#      descriptive statistics and a histogram of each trait.
#   2. Per-trait version of the PC regressions in 04: each trait (z-scored)
#      regressed on the z-scored environmental predictors by OLS (with VIF and
#      Moran's I), refit as a spatial GLS where the OLS residuals are spatially
#      autocorrelated, then assembled into one predictor-grouped table.
#
# MANUSCRIPT OUTPUTS  (analysis_out/figures, analysis_out/tables)
#   Fig 3                   distribution of each trait across records
#   Table S3                descriptive statistics of the seven traits (untransformed)
#   Table S11               trait-predictor OLS + GLS, rows with OLS p < 0.10
#   text_trait_regressions_all  every trait x predictor term, OLS + GLS, R2, Moran p
#
# INPUTS
#   AGG_CSV (from 01)
#   packages: ggplot2, patchwork, car, ape, nlme
# =============================================================================

source("analysis/_common.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(car); library(nlme) })

P_REPORT <- 0.10   # Table S11 keeps a row when OLS p < this; GLS cell shown when GLS p < this

# 1. Trait descriptives (Table S3) and distributions (Fig 3) -------------------
# same log-transform rule as every script (choose_transforms, _common.R)
TF <- choose_transforms()
d <- read_records()
d <- d[complete.cases(d[, TRAITS]), ]
cat(sprintf("Trait-complete records: %d\n", nrow(d)))

# Table S3: descriptive statistics on untransformed record-level values
tab_desc <- do.call(rbind, lapply(TRAITS, function(tr) {
  x <- d[[tr]]; q <- quantile(x, c(0.05, 0.95))
  data.frame(Trait = TRAIT_LAB[[tr]], n = length(x), Mean = signif(mean(x), 3),
             Median = signif(median(x), 3), SD = signif(sd(x), 3),
             `CV (%)` = round(100 * sd(x) / mean(x), 1),
             `5th-95th percentile` = sprintf("%s-%s", signif(q[1], 3), signif(q[2], 3)),
             Range = sprintf("%s-%s", signif(min(x), 3), signif(max(x), 3)), check.names = FALSE)
}))
save_tab(tab_desc, "TableS3_trait_descriptives")

# Fig 3: distribution of each trait across records (untransformed values; traits
# log-transformed in the analysis are shown on a log axis; dashed line = median)
trait_hist <- function(tr) {
  x <- d[[tr]]
  unit <- c(if (tr %in% c("length_frond_mm", "max_width_mm")) "mm", if (tr %in% TF$traits) "log scale")
  lab  <- if (length(unit)) sprintf("%s (%s)", TRAIT_LAB[[tr]], paste(unit, collapse = ", ")) else TRAIT_LAB[[tr]]
  g <- ggplot(data.frame(x = x), aes(x)) +
    geom_histogram(bins = 30, fill = "#4292c6", colour = "grey30", linewidth = 0.25) +
    geom_vline(xintercept = median(x), linetype = "dashed", colour = "#c0392b", linewidth = 0.6) +
    labs(x = lab, y = "Records") + theme_bw(base_size = 11)
  if (tr %in% TF$traits) g <- g + scale_x_log10()
  g
}
save_fig(tag_panels(wrap_plots(lapply(TRAITS, trait_hist), ncol = 4)),
         "Fig3_trait_distributions", 12, 5.6)

# 2. Trait ~ environment regressions --------------------------------------------
d <- log_vars(d, c(TF$traits, TF$preds))
d <- d[complete.cases(d[, PREDICTORS], d[, c(LAT, LON)]), ]
cat(sprintf("Environment-complete records: %d\n", nrow(d)))

kept <- PREDICTORS
for (p in kept) d[[paste0(p, ".z")]] <- as.numeric(scale(d[[p]]))
zp <- paste0(kept, ".z")

# 3. OLS + spatial GLS per trait -----------------------------------------------
fit_trait <- function(tr) {
  d$.y <- as.numeric(scale(d[[tr]]))
  f  <- as.formula(paste(".y ~", paste(zp, collapse = " + ")))
  m  <- lm(f, data = d); s <- summary(m)$coefficients
  mi <- moran_resid(m, d)
  g  <- if (isTRUE(mi$p.value < 0.05)) fit_gls(f, d, tr) else NULL
  gt <- if (!is.null(g)) summary(g$fit)$tTable
  data.frame(Trait = TRAIT_LAB[[tr]], Predictor = PRED_SHORT[kept],
             ols_est = s[zp, 1], ols_p = s[zp, 4], VIF = unname(car::vif(m)[zp]),
             gls_est = if (!is.null(gt)) gt[zp, "Value"] else NA,
             gls_p   = if (!is.null(gt)) gt[zp, "p-value"] else NA,
             R2 = summary(m)$r.squared, moran_p = mi$p.value, n = nrow(d), row.names = NULL)
}
res <- do.call(rbind, lapply(TRAITS, fit_trait))
out <- res
out[c("ols_p", "gls_p", "moran_p")] <- lapply(out[c("ols_p", "gls_p", "moran_p")], signif, 3)
out[c("ols_est", "gls_est", "R2")]  <- lapply(out[c("ols_est", "gls_est", "R2")], round, 3)
out$VIF <- round(out$VIF, 2)
save_tab(out, "text_trait_regressions_all")

# 4. Table S11 ------------------------------------------------------------------
est_p <- function(e, p) ifelse(is.na(p), "", sprintf("%.3f (%s)", e, fmt_p(p)))
s11 <- res[res$ols_p < P_REPORT, ]
s11 <- s11[order(match(s11$Predictor, PRED_SHORT[kept]), match(s11$Trait, TRAIT_LAB)), ]
save_tab(data.frame(Trait = s11$Trait, Predictor = s11$Predictor,
                    `OLS Estimate (p-value)` = est_p(s11$ols_est, s11$ols_p),
                    `GLS Estimate (p-value)` = ifelse(!is.na(s11$gls_p) & s11$gls_p < P_REPORT,
                                                      est_p(s11$gls_est, s11$gls_p), ""),
                    VIF = round(s11$VIF, 2), check.names = FALSE),
         "TableS11_trait_regressions")

cat("\n03 done.\n")
