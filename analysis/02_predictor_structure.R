# =============================================================================
# 02_predictor_structure.R
#
# WHAT IT DOES
#   Describes the eight environmental predictors themselves (Results 3.4):
#     1. Variation: mean, SD, range, CV on untransformed values
#     2. Spatial structure: Moran's I (inverse-distance weights, as for the
#        model residuals) on the values used in the models
#     3. Covariance: mean |r| with the other predictors, strongest partner, VIF
#
# MANUSCRIPT OUTPUTS
#   Table S8                           one row per predictor
#   text_predictor_correlated_pairs    all 28 pairs sorted by |r| (cited in text)
#
# INPUTS
#   AGG_CSV (from 01); packages: ape, car
# =============================================================================

source("analysis/_common.R")


# 1. Same regression population and transforms as 03 and 04 -------------------------
TF <- choose_transforms()
d  <- read_records()
d  <- d[complete.cases(d[, TRAITS]), ]
d  <- d[complete.cases(d[, c(PREDICTORS, LAT, LON)]), ]
raw <- d                                   # untransformed copy for CV
d   <- log_vars(d, TF$preds)
P   <- PREDICTORS
cat(sprintf("Predictor structure: n = %d records, %d unique 0.1-deg locations\n",
            nrow(d), nrow(unique(round(d[, c(LAT, LON)], 1)))))

# 2. Variation (raw units) ------------------------------------------------------
vari <- data.frame(
  key  = P,
  mean = sapply(P, function(p) mean(raw[[p]])),
  sd   = sapply(P, function(p) sd(raw[[p]])),
  min  = sapply(P, function(p) min(raw[[p]])),
  max  = sapply(P, function(p) max(raw[[p]])))
vari$CV_pct <- 100 * vari$sd / abs(vari$mean)

# 3. Spatial structure ----------------------------------------------------------
dm <- dist_km(d)   # km on the sphere, same weights as moran_resid (_common.R)
w  <- 1 / dm; diag(w) <- 0; w[!is.finite(w)] <- 0
mor <- t(sapply(P, function(p) {
  m <- ape::Moran.I(d[[p]], w); c(I = m$observed, p = m$p.value)
}))
lat_rho <- t(sapply(P, function(p) {
  ct <- suppressWarnings(cor.test(d[[p]], abs(d[[LAT]]), method = "spearman"))
  c(rho = unname(ct$estimate), p = ct$p.value)
}))

# 4. Covariance -----------------------------------------------------------------
cm <- cor(d[, P])
diag0 <- cm; diag(diag0) <- NA
mean_abs_r <- apply(abs(diag0), 1, mean, na.rm = TRUE)
max_partner <- sapply(P, function(p) {
  q <- names(which.max(abs(diag0[p, ])))
  sprintf("%s (%.2f)", PRED_SHORT[[q]], cm[p, q])
})
for (p in P) d[[paste0(p, ".z")]] <- as.numeric(scale(d[[p]]))
TFt <- d; TFt <- log_vars(TFt, TF$traits)
pca <- prcomp(scale(TFt[, TRAITS])); d$PC1 <- pca$x[, 1]
vif <- car::vif(lm(as.formula(paste("PC1 ~", paste0(P, ".z", collapse = " + "))), data = d))
names(vif) <- P

pairs <- do.call(rbind, combn(P, 2, function(x)
  data.frame(Predictor_1 = PRED_SHORT[[x[1]]], Predictor_2 = PRED_SHORT[[x[2]]],
             r = round(cm[x[1], x[2]], 3)), simplify = FALSE))
pairs <- pairs[order(-abs(pairs$r)), ]
pairs$strength <- cut(abs(pairs$r), c(-Inf, 0.3, 0.5, 0.7, Inf),
                      labels = c("weak (<0.3)", "moderate (0.3-0.5)",
                                 "strong (0.5-0.7)", "very strong (>=0.7)"), right = FALSE)
save_tab(pairs, "text_predictor_correlated_pairs")   # Fig. S5 shows these

# 5. Assemble Table S8 (supplement-ready) --------------------------------------
tab <- data.frame(
  Predictor          = unname(PRED_LAB[P]),
  Mean               = signif(vari$mean, 3),
  SD                 = signif(vari$sd, 3),
  Range              = sprintf("%s-%s", signif(vari$min, 3), signif(vari$max, 3)),
  `CV (%)`           = round(vari$CV_pct, 1),
  `Moran's I (p)`    = sprintf("%.2f (%s)", mor[, "I"], fmt_p(mor[, "p"])),
  `rho |latitude| (p)` = sprintf("%.2f (%s)", lat_rho[, "rho"], fmt_p(lat_rho[, "p"])),
  `Mean |r|`         = round(mean_abs_r, 2),
  `Strongest correlate (r)` = max_partner,
  VIF                = round(vif, 2),
  check.names = FALSE, row.names = NULL)
tab <- tab[order(-tab$`CV (%)`), ]
save_tab(tab, "TableS8_predictor_structure")
print(tab, row.names = FALSE)
cat("\nPairs with |r| >= 0.5:\n"); print(pairs[abs(pairs$r) >= 0.5, ], row.names = FALSE)
cat("\n02 done.\n")
