# =============================================================================
# 06_permanova_analysis.R
#
# WHAT IT DOES
#   Multivariate (all seven scaled traits, Euclidean distance) tests:
#   1. Region PERMANOVA + PERMDISP + Holm-adjusted pairwise PERMANOVA at the
#      realm / province / ecoregion scales, then pairwise divergence within vs
#      between climate zones.
#   2. Environmental DISTLM: marginal adonis2 per predictor, total model R2,
#      shared fraction, and 95% bootstrap CIs on each marginal R2.
#   3. Variance partitioning of trait variation between region and environment
#      at each scale.
#   Writes .rds caches that 07_permanova_figures.R draws from. Slow (9,999
#   permutations + 999 bootstraps) even across all cores; 07 never permutes.
#   Region and varpart results already cached are reused unless RECOMPUTE = TRUE,
#   so an interrupted run picks up where it stopped.
#
# MANUSCRIPT OUTPUTS  (analysis_out/tables)
#   Table S7   within- vs between-zone pairwise PERMANOVA divergence
#   Table S10  marginal DISTLM (+ bootstrap CIs, shared / total / residual)
#   Table S12  region vs environment variance partitioning (raw and adjusted R2)
#   text_permanova_regions   region PERMANOVA / PERMDISP results cited in text
#   (Fig 6, Fig S4 and Fig S7 are drawn in 07 from analysis_out/cache)
#
# INPUTS
#   AGG_CSV (from 01)
#   packages: dplyr, vegan
# =============================================================================

source("analysis/_common.R")
suppressPackageStartupMessages({ library(dplyr); library(vegan) })

NPERM <- 9999   # needed for pairwise: Holm over ~400 ecoregion pairs needs p < 1e-4
NBOOT <- 999
RECOMPUTE <- TRUE   # FALSE: reuse cached region / varpart results from an earlier run

# one worker per core but one; permutations are generated before they are split
# across workers, so results match a single-core run exactly
NCORES <- max(1, parallel::detectCores() - 1)
CL <- parallel::makeCluster(NCORES)
invisible(parallel::clusterEvalQ(CL, library(vegan)))
cat(sprintf("Running permutations on %d cores\n", NCORES))

# 1. Data ----------------------------------------------------------------------
# same log-transform rule as every script (choose_transforms, _common.R)
TF  <- choose_transforms()
rec <- log_vars(read_records(), c(TF$traits, TF$preds))

# trait-complete records in regions with >= MIN_N records (optionally env-complete)
region_subset <- function(g, need_env = FALSE) {
  ok <- complete.cases(rec[, TRAITS]) & !is.na(rec[[g]])
  if (need_env) ok <- ok & complete.cases(rec[, PREDICTORS])
  d <- rec[ok, ]
  d <- d[d[[g]] %in% names(which(table(d[[g]]) >= MIN_N)), ]
  d[[g]] <- factor(d[[g]])
  d
}
trait_dist <- function(d) dist(scale(d[, TRAITS]), method = "euclidean")

# 2. Region PERMANOVA / PERMDISP / pairwise ------------------------------------
analyze_region <- function(scale) {
  cache <- file.path(CACHE_DIR, sprintf("region_%s.rds", scale))
  if (!RECOMPUTE && file.exists(cache)) { cat(sprintf("[%s] cached\n", scale)); return(readRDS(cache)) }
  g <- REGION_COLS[[scale]]
  d <- region_subset(g); grp <- d[[g]]; D <- trait_dist(d)
  cat(sprintf("\n[%s] %d records, %d regions\n", scale, nrow(d), nlevels(grp)))

  set.seed(1); ad <- adonis2(D ~ grp, permutations = NPERM, parallel = CL)
  set.seed(1); pd <- permutest(betadisper(D, grp, bias.adjust = TRUE), permutations = NPERM,
                                   parallel = CL)

  # pairs run in parallel, each seeded inside its worker (same results as serial)
  M  <- as.matrix(D)
  pair_test <- function(pr, M, grp, NPERM) {
    sel <- grp %in% pr; set.seed(1)
    g2 <- droplevels(grp[sel])
    a <- vegan::adonis2(as.dist(M[sel, sel]) ~ g2, permutations = NPERM)
    data.frame(r1 = pr[1], r2 = pr[2], R2 = round(a$R2[1], 4), P = a$`Pr(>F)`[1])
  }
  environment(pair_test) <- globalenv()   # don't ship this function's locals to workers
  pw <- do.call(rbind, parallel::parLapply(CL, combn(levels(grp), 2, simplify = FALSE),
                                           pair_test, M = M, grp = grp, NPERM = NPERM))
  pw$P_adj <- p.adjust(pw$P, "holm"); pw$sig <- pw$P_adj < 0.05

  # climate zone per region: majority rule, same as 04 (zone_by_majority, _common.R).
  # abslat (median |lat|) only orders regions in the Fig 6 / S4 heatmaps.
  abslat <- tapply(abs(d[[LAT]]), grp, median, na.rm = TRUE)
  zone   <- zone_by_majority(grp, d[[LAT]])[levels(grp)]

  res <- list(scale = scale, levels = levels(grp), pairwise = pw, abslat = abslat, zone = zone,
              summary = data.frame(scale, n = nrow(d), regions = nlevels(grp),
                                   R2 = round(ad$R2[1], 4), F = round(ad$F[1], 2),
                                   p = ad$`Pr(>F)`[1], permdisp_p = round(pd$tab$`Pr(>F)`[1], 4),
                                   pairs_sig = sum(pw$sig), pairs_total = nrow(pw)))
  saveRDS(res, cache)
  res
}
regions <- lapply(setNames(names(REGION_COLS), names(REGION_COLS)), analyze_region)
save_tab(do.call(rbind, lapply(regions, `[[`, "summary")), "text_permanova_regions")

# Table S7: pairwise divergence within vs between climate zones
zone_summary <- function(R) {
  pw <- R$pairwise
  z1 <- R$zone[pw$r1]; z2 <- R$zone[pw$r2]
  pw$bucket <- ifelse(z1 != z2, "Between-zone (all)",
                      ifelse(z1 == "Tropical", "Within-tropical", "Within-temperate"))
  summ <- function(ix, label) data.frame(
    Scale = SCALE_LAB[[R$scale]], `Pair type` = label, `n pairs` = length(ix),
    `n sig.` = sum(pw$sig[ix]), `% sig.` = round(100 * mean(pw$sig[ix]), 1),
    `Mean R2` = round(mean(pw$R2[ix]), 3), `Median R2` = round(median(pw$R2[ix]), 3),
    check.names = FALSE)
  rbind(summ(which(pw$bucket == "Within-temperate"), "Within-temperate"),
        summ(which(pw$bucket == "Within-tropical"), "Within-tropical"),
        summ(which(pw$bucket != "Between-zone (all)"), "Within (all)"),
        summ(which(pw$bucket == "Between-zone (all)"), "Between-zone (all)"))
}
save_tab(do.call(rbind, lapply(regions, zone_summary)), "TableS7_pairwise_zone_divergence")

# 3. Environmental DISTLM (Table S10) -------------------------------------------
dE <- rec[complete.cases(rec[, TRAITS], rec[, PREDICTORS]), ]
keep <- PREDICTORS
DE <- trait_dist(dE)
fE <- as.formula(paste("DE ~", paste(keep, collapse = " + ")))
cat(sprintf("\n[environment] %d records\n", nrow(dE)))

set.seed(1); marg  <- adonis2(fE, data = dE, by = "margin", permutations = NPERM, parallel = CL)
set.seed(1); total <- adonis2(fE, data = dE, permutations = NPERM, parallel = CL)
R2_total <- 1 - total$R2[rownames(total) == "Residual"]
R2_marg  <- sum(marg$R2[rownames(marg) %in% keep])

# bootstrap CIs on marginal R2, computed directly from the Gower-centered
# matrix (adonis2 per resample is far too slow):
#   G = -1/2 J D^2 J ; R2_j = (tr(GH_full) - tr(GH_without_j)) / tr(G)
marg_R2 <- function(D, X) {
  n <- attr(D, "Size"); J <- diag(n) - 1 / n
  G <- -0.5 * J %*% (as.matrix(D)^2) %*% J
  trGH <- function(X) { X <- cbind(1, X); sum(diag(crossprod(X, G %*% X) %*% solve(crossprod(X)))) }
  full <- trGH(X)
  vapply(seq_len(ncol(X)), function(j) (full - trGH(X[, -j, drop = FALSE])) / sum(diag(G)), 0)
}
set.seed(1)
idx <- replicate(NBOOT, sample.int(nrow(dE), replace = TRUE), simplify = FALSE)
parallel::clusterExport(CL, c("marg_R2", "trait_dist", "TRAITS", "dE", "keep"))
boot <- do.call(rbind, parallel::parLapply(CL, idx, function(i) {
  b <- dE[i, ]
  tryCatch(marg_R2(trait_dist(b), as.matrix(b[, keep])), error = function(e) rep(NA, length(keep)))
}))
ci <- apply(boot, 2, quantile, c(0.025, 0.975), na.rm = TRUE)

tab_distlm <- data.frame(Predictor = PRED_SHORT[keep], Df = marg[keep, "Df"],
                    `Pseudo-F` = round(marg[keep, "F"], 3), R2 = round(marg[keep, "R2"], 4),
                    P = fmt_p(marg[keep, "Pr(>F)"]),
                    `95% CI` = sprintf("[%.3f, %.3f]", ci[1, ], ci[2, ]), check.names = FALSE)
tab_distlm <- tab_distlm[order(-tab_distlm$R2), ]
tab_distlm <- rbind(tab_distlm, data.frame(
  Predictor = c("Sum of marginal (unique)", "Shared (collinear)", "Total model", "Total model (adjusted R2)", "Residual"),
  Df = NA, `Pseudo-F` = NA,
  R2 = round(c(R2_marg, R2_total - R2_marg, R2_total,
               1 - (1 - R2_total) * (nrow(dE) - 1) / (nrow(dE) - length(keep) - 1), 1 - R2_total), 4),
  P = "", `95% CI` = "", check.names = FALSE))
save_tab(tab_distlm, "TableS10_distlm_marginal")

# 4. Variance partitioning: region vs environment (Table S12) -------------------
analyze_varpart <- function(scale) {
  cache <- file.path(CACHE_DIR, sprintf("varpart_%s.rds", scale))
  g <- REGION_COLS[[scale]]
  if (!RECOMPUTE && file.exists(cache)) { cat(sprintf("[varpart %s] cached\n", scale)); res <- readRDS(cache) } else {
  d <- region_subset(g, need_env = TRUE)
  kept <- PREDICTORS
  D <- trait_dist(d)
  env <- paste(kept, collapse = " + ")
  fit <- function(rhs, by = "terms") {
    set.seed(1); adonis2(as.formula(paste("D ~", rhs)), data = d, by = by, permutations = NPERM,
                         parallel = CL)
  }
  aE <- fit(env); aR <- fit(g); aER <- fit(paste(env, "+", g)); aRE <- fit(paste(g, "+", env))
  aRE_m <- fit(paste(g, "+", env), by = "margin")

  R2_E   <- sum(aE$R2[rownames(aE) %in% kept])
  R2_R   <- aR$R2[rownames(aR) == g]
  pure_R <- aER$R2[rownames(aER) == g]                   # region | environment
  pure_E <- sum(aRE$R2[rownames(aRE) %in% kept])         # environment | region
  shared <- R2_R - pure_R

  # adjusted R2 (Ezekiel; Peres-Neto et al. 2006), as in vegan::varpart: corrects
  # each model for its number of terms, so region (nlevels - 1 df, growing from
  # realm to ecoregion) is not favored over environment (fixed df) at finer scales
  n  <- nrow(d); kR <- nlevels(d[[g]]) - 1; kE <- length(kept)
  adj <- function(r2, k) 1 - (1 - r2) * (n - 1) / (n - k - 1)
  R2_F     <- R2_R + pure_E                              # full model, unadjusted
  aR2_R    <- adj(R2_R, kR); aR2_E <- adj(R2_E, kE); aR2_F <- adj(R2_F, kR + kE)
  res <- list(scale = scale, n = n, R2_R = R2_R, R2_E = R2_E, shared = shared, pure_R = pure_R,
              pure_E = pure_E, total = pure_E + shared + pure_R,
              adj_R2_R = aR2_R, adj_R2_E = aR2_E, adj_total = aR2_F,
              adj_pure_R = aR2_F - aR2_E, adj_pure_E = aR2_F - aR2_R,
              adj_shared = aR2_R + aR2_E - aR2_F,
              p_R_given_E = aRE_m$`Pr(>F)`[rownames(aRE_m) == g])
  saveRDS(res, cache)
  }
  cat(sprintf("[varpart %s] %.0f%% of region R2 co-explained by environment\n",
              scale, 100 * res$shared / res$R2_R))
  cat(sprintf("[varpart %s] adjusted: %.0f%% of region R2adj co-explained by environment\n",
              scale, 100 * res$adj_shared / res$adj_R2_R))
  with(res, data.frame(Scale = SCALE_LAB[[scale]], n = n,
                       TR = round(R2_R, 3), TE = round(R2_E, 3),
                       Shared = round(shared, 3), UR = round(pure_R, 3), UE = round(pure_E, 3),
                       `Total explained` = round(total, 3),
                       `% region co-explained by environment` = sprintf("%.1f%%", 100 * shared / R2_R),
                       `TR adj` = round(adj_R2_R, 3), `TE adj` = round(adj_R2_E, 3),
                       `Shared adj` = round(adj_shared, 3), `UR adj` = round(adj_pure_R, 3),
                       `UE adj` = round(adj_pure_E, 3), `Total explained adj` = round(adj_total, 3),
                       `% region co-explained by environment (adj)` =
                         sprintf("%.1f%%", 100 * adj_shared / adj_R2_R),
                       `p(region | env)` = fmt_p(p_R_given_E), check.names = FALSE))
}
save_tab(do.call(rbind, lapply(names(REGION_COLS), analyze_varpart)), "TableS12_varpart_region_env")

parallel::stopCluster(CL)
cat("\n06 done. Next: 07_permanova_figures.R\n")
