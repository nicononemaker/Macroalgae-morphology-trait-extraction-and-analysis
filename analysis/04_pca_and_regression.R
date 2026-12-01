# =============================================================================
# 04_pca_and_regression.R
#
# WHAT IT DOES
#   1. PCA of the seven (scaled) traits on every trait-complete record.
#   2. PC1/PC2 differences across MEOW regions at three scales and between
#      tropical vs temperate climate zones. Normal residuals (Shapiro p >= 0.05)
#      -> Welch ANOVA + Games-Howell / Welch t + Cohen's d; otherwise
#      Kruskal-Wallis + Dunn/BH / Mann-Whitney U + rank-biserial r. Levene's
#      test is reported but does not gate (Welch handles unequal variance).
#   3. Environment -> PC1/PC2 on the environment-complete subset: predictor
#      correlations, univariate tests, OLS multiple regression with VIF and
#      Moran's I, and spatial GLS where residuals autocorrelate.
#
# MANUSCRIPT OUTPUTS  (analysis_out/figures, analysis_out/tables)
#   Fig 4   PCA biplot colored by realm
#   Fig 5   PC1/PC2 boxplots across ecoregions (CLD letters)
#   Fig S1  scree plot
#   Fig S2  PC1/PC2 boxplots across provinces (A) and realms (B)
#   Fig S3  PC1 (A) and PC2 (B) by climate zone
#   Fig S5  environmental predictor correlations (Pearson r + significance)
#   Fig S6  PC1 (A) and PC2 (B) vs each predictor
#   Table 1   OLS + GLS coefficients, PC ~ environment
#   Table S4  loadings + variance explained, all PCs
#   Table S5  region + climate-zone omnibus tests
#   Table S6  counts of significant pairwise (post-hoc) region differences
#   Table S9  univariate PC-environment tests (Spearman, R2)
#   text_*    numbers cited in the text: log-transform check, model fit /
#             Moran's I / VIF, zone effect sizes, predictor correlations
#
# INPUTS
#   AGG_CSV (aggregated_all_fronds_all_traits_w_envr.csv, from 01)
#   packages: dplyr, ggplot2, patchwork, car, ape, nlme, rstatix, multcompView
# =============================================================================

source("analysis/_common.R")
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(patchwork)
  library(car); library(nlme); library(rstatix); library(multcompView)
})

# 1. Data ----------------------------------------------------------------------
TF <- choose_transforms()                             # same rule/result in every script
save_tab(TF$table, "text_transform_check")
d <- read_records()
d <- d[complete.cases(d[, TRAITS]), ]                 # full PCA population

d <- log_vars(d, c(TF$traits, TF$preds))
cat(sprintf("Trait-complete records (PCA): %d\n", nrow(d)))

# 2. PCA -----------------------------------------------------------------------
pca <- prcomp(scale(d[, TRAITS]), center = FALSE, scale. = FALSE)
ve  <- 100 * pca$sdev^2 / sum(pca$sdev^2)
d$PC1 <- pca$x[, 1]; d$PC2 <- pca$x[, 2]
cat(sprintf("PC1 %.1f%% | PC2 %.1f%% | cumulative %.1f%%\n", ve[1], ve[2], ve[1] + ve[2]))

tab_load <- rbind(round(pca$rotation, 3), "Variance explained (%)" = round(ve, 1))
colnames(tab_load) <- paste0("PC", seq_len(ncol(tab_load)))
rownames(tab_load)[seq_along(TRAITS)] <- TRAIT_LAB[rownames(pca$rotation)]
save_tab(tab_load, "TableS4_pca_loadings", row.names = TRUE)

# plotting / region pool: drop records without a realm (kept in the PCA fit)
dp <- d[!is.na(d[[REGION_COLS["realm"]]]), ]
dp$realm <- factor(dp[[REGION_COLS["realm"]]])
pal_realm <- realm_cols
pal_realm[setdiff(levels(dp$realm), names(pal_realm))] <- "#BBBBBB"

# environment-complete subset (regressions, Fig S5, Fig S6, Table 1, Table S9)
d_env  <- d[complete.cases(d[, PREDICTORS], d[, c(LAT, LON)]), ]
dp_env <- dp[complete.cases(dp[, PREDICTORS], dp[, c(LAT, LON)]), ]
cat(sprintf("Environment-complete records: %d\n", nrow(d_env)))

# 3. Fig 4: PCA biplot ---------------------------------------------------------
ld <- data.frame(pca$rotation[, 1:2], trait = TRAIT_LAB[rownames(pca$rotation)])
k  <- 0.8 * min(max(abs(dp$PC1)), max(abs(dp$PC2))) / max(sqrt(ld$PC1^2 + ld$PC2^2))
ld <- transform(ld, x = PC1 * k, y = PC2 * k)

fig_biplot <- ggplot(dp, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey80", linewidth = 0.3) +
  geom_point(aes(color = realm), size = 1.6, alpha = 0.8) +
  geom_segment(data = ld, aes(x = 0, y = 0, xend = x, yend = y),
               arrow = arrow(length = unit(0.18, "cm")), linewidth = 0.5) +
  geom_text(data = ld, aes(x * 1.08, y * 1.08, label = trait), size = 3, fontface = "bold") +
  scale_color_manual(values = pal_realm, name = "REALM") +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) +
  coord_equal() + theme_bw(base_size = 11) +
  theme(legend.key.size = unit(0.4, "cm"))
save_fig(fig_biplot, "Fig4_pca_biplot", 8, 6)

# 4. Fig S1: scree -------------------------------------------------------------
scree <- data.frame(PC = factor(colnames(tab_load), levels = colnames(tab_load)),
                    var = ve, cum = cumsum(ve))
fig_scree <- ggplot(scree, aes(PC)) +
  geom_col(aes(y = var), fill = "#4292c6", color = "grey30", width = 0.7) +
  geom_line(aes(y = cum, group = 1), color = "#c0392b", linewidth = 0.8) +
  geom_point(aes(y = cum), color = "#c0392b", size = 2) +
  geom_text(aes(y = var, label = sprintf("%.1f%%", var)), vjust = -0.4, size = 2.8, color = "grey20") +
  geom_text(aes(y = cum, label = sprintf("%.0f%%", cum)), vjust = -0.8, size = 2.8, color = "#c0392b") +
  geom_hline(yintercept = c(70, 90), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  annotate("text", x = length(ve), y = c(71, 91), label = c("70%", "90%"), hjust = 1,
           size = 2.6, color = "grey50") +
  scale_y_continuous(limits = c(0, 105), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Variance explained (%)") + theme_bw(base_size = 11)
save_fig(fig_scree, "FigS1_pca_scree", 7, 5)

# 5. Region tests: PC1/PC2 across MEOW regions (Table S5, S6; Fig 5, S2) --------
region_frame <- function(y, scale) {
  col <- REGION_COLS[[scale]]
  x <- data.frame(y = dp[[y]], region = dp[[col]], lat = dp[[LAT]], stringsAsFactors = FALSE)
  x <- x[is.finite(x$y) & !is.na(x$region), ]
  x <- x[x$region %in% names(which(table(x$region) >= MIN_N)), ]
  x$region <- factor(x$region)
  x
}

# assumption check -> omnibus + post-hoc -> CLD letters
region_test <- function(PC, scale) {
  x <- region_frame(PC, scale)
  shap_p <- shapiro.test(residuals(aov(y ~ region, data = x)))$p.value
  lev_p  <- car::leveneTest(y ~ region, data = x)[1, "Pr(>F)"]
  if (shap_p >= 0.05) {   # Welch tolerates unequal variance; Levene is reported only
    om <- oneway.test(y ~ region, data = x, var.equal = FALSE)
    test <- "Welch ANOVA"; stat <- om$statistic; p <- om$p.value
    ph <- rstatix::games_howell_test(x, y ~ region)
  } else {
    kw <- kruskal.test(y ~ region, data = x)
    test <- "Kruskal-Wallis"; stat <- kw$statistic; p <- kw$p.value
    ph <- rstatix::dunn_test(x, y ~ region, p.adjust.method = "BH")
  }
  lv <- levels(x$region)
  pm <- matrix(1, length(lv), length(lv), dimnames = list(lv, lv))
  pm[cbind(ph$group1, ph$group2)] <- ph$p.adj
  pm[cbind(ph$group2, ph$group1)] <- ph$p.adj
  cld <- multcompView::multcompLetters(pm, threshold = 0.05, compare = "<")$Letters
  list(x = x, cld = cld,
       stats = data.frame(PC, scale, groups = nlevels(x$region), n = nrow(x), test,
                          statistic = round(unname(stat), 3), p = signif(p, 3),
                          shapiro_p = signif(shap_p, 3), levene_p = signif(lev_p, 3)),
       pairs = data.frame(scale, PC, n_pairs = nrow(ph), n_sig = sum(ph$p.adj < 0.05),
                          pct_sig = round(100 * mean(ph$p.adj < 0.05), 1)))
}

# region fill: tropical (majority rule) -> red ramp by |lat|, temperate -> blue ramp
region_fill <- function(x) {
  med_lat <- tapply(abs(x$lat), x$region, median, na.rm = TRUE)
  zone <- zone_by_majority(x$region, x$lat)
  out <- setNames(rep("#BBBBBB", nlevels(x$region)), levels(x$region))
  ramp <- function(members, pal, decreasing) {
    if (!length(members)) return()
    members <- members[order(med_lat[members], decreasing = decreasing)]
    out[members] <<- pal[round(seq(1, length(pal), length.out = length(members)))]
  }
  ramp(names(zone)[zone == "Tropical"], RED_RAMP, FALSE)    # equator -> darkest red
  ramp(names(zone)[zone == "Temperate"], BLUE_RAMP, TRUE)   # poleward -> darkest blue
  out
}

# PC1 (top, CAPITAL letters) over PC2 (bottom, lowercase), regions ordered by
# median |latitude| (equator -> pole)
paired_boxplot <- function(r1, r2) {
  x <- rbind(cbind(r1$x, PC = "PC1"), cbind(r2$x, PC = "PC2"))
  ord <- names(sort(tapply(abs(r1$x$lat), r1$x$region, median, na.rm = TRUE)))
  x$region <- factor(x$region, levels = ord)
  lab <- rbind(data.frame(region = names(r1$cld), cld = toupper(r1$cld), PC = "PC1"),
               data.frame(region = names(r2$cld), cld = tolower(r2$cld), PC = "PC2"))
  top <- aggregate(y ~ region + PC, x, max); top$region <- as.character(top$region)
  rng <- tapply(x$y, x$PC, function(v) diff(range(v)))
  lab <- merge(lab, top, by = c("region", "PC"))
  lab$y <- lab$y + 0.05 * rng[lab$PC]
  lab$n <- as.integer(table(r1$x$region)[lab$region])
  lab$region <- factor(lab$region, levels = ord)
  wide <- length(ord) > 15
  ggplot(x, aes(region, y)) +
    geom_boxplot(aes(fill = region), outlier.size = 0.5, width = 0.65, color = "grey25",
                 linewidth = 0.35, show.legend = FALSE) +
    geom_text(data = lab, aes(label = cld), size = if (wide) 3 else 4, fontface = "bold") +
    geom_text(data = lab, aes(y = -Inf, label = paste0("n=", n)), vjust = -0.6,
              size = if (wide) 3 else 4, color = "grey10") +
    scale_fill_manual(values = region_fill(r1$x)) +
    facet_grid(PC ~ ., scales = "free_y", switch = "y") +
    labs(x = NULL, y = NULL) + theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = if (wide) 9 else 12),
          strip.placement = "outside", strip.text.y = element_text(face = "bold"))
}

reg <- list()
for (sc in names(REGION_COLS)) for (PC in c("PC1", "PC2"))
  reg[[paste(sc, PC)]] <- region_test(PC, sc)

box <- lapply(setNames(names(REGION_COLS), names(REGION_COLS)), function(sc)
  paired_boxplot(reg[[paste(sc, "PC1")]], reg[[paste(sc, "PC2")]]))
n_eco <- nlevels(reg[["ecoregion PC1"]]$x$region)
save_fig(box$ecoregion, "Fig5_ecoregion_boxplots", max(10, n_eco * 0.42), 9)
save_fig(tag_panels(box$province | box$realm), "FigS2_province_realm_boxplots", 16, 9)

save_tab(do.call(rbind, lapply(reg, `[[`, "pairs")), "TableS6_region_pairwise_counts")

# 6. Climate zones: tropical vs temperate (Table S5 rows, Fig S3) --------------
# each region is labeled by majority rule, records pooled by their region's label
zone_test <- function(PC, scale) {
  x <- region_frame(PC, scale)
  x$zone <- factor(zone_by_majority(x$region, x$lat)[as.character(x$region)],
                   levels = c("Tropical", "Temperate"))
  shap_p <- shapiro.test(residuals(aov(y ~ zone, data = x)))$p.value
  lev_p  <- car::leveneTest(y ~ zone, data = x)[1, "Pr(>F)"]
  yt <- x$y[x$zone == "Tropical"]; ye <- x$y[x$zone == "Temperate"]
  if (shap_p >= 0.05) {   # Welch tolerates unequal variance; Levene is reported only
    tt <- t.test(y ~ zone, data = x, var.equal = FALSE)
    test <- "Welch's t-test"; stat <- tt$statistic; p <- tt$p.value
    sp <- sqrt(((length(yt) - 1) * var(yt) + (length(ye) - 1) * var(ye)) / (nrow(x) - 2))
    eff <- (mean(yt) - mean(ye)) / sp; eff_lab <- "Cohen's d"
  } else {
    wt <- suppressWarnings(wilcox.test(y ~ zone, data = x))
    test <- "Mann-Whitney U"; stat <- wt$statistic; p <- wt$p.value
    eff <- 1 - 2 * unname(stat) / (length(yt) * length(ye)); eff_lab <- "rank-biserial r"
  }
  list(x = x, p = p,
       stats = data.frame(PC, scale = paste0("climate (", scale, ")"), groups = 2, n = nrow(x),
                          test, statistic = round(unname(stat), 3), p = signif(p, 3),
                          shapiro_p = signif(shap_p, 3), levene_p = signif(lev_p, 3)),
       effect = data.frame(PC, scale, n_tropical = length(yt), n_temperate = length(ye),
                           median_tropical = round(median(yt), 3),
                           median_temperate = round(median(ye), 3),
                           effect_metric = eff_lab, effect_size = round(eff, 3)))
}

zt <- list()
for (sc in names(REGION_COLS)) for (PC in c("PC1", "PC2"))
  zt[[paste(sc, PC)]] <- zone_test(PC, sc)

save_tab(rbind(do.call(rbind, lapply(reg, `[[`, "stats")),
               do.call(rbind, lapply(zt, `[[`, "stats"))), "TableS5_region_zone_tests")
save_tab(do.call(rbind, lapply(zt, `[[`, "effect")), "text_climate_zone_effects")

zone_box <- function(z, PC) {
  lab <- data.frame(zone = factor(c("Tropical", "Temperate"), levels = c("Tropical", "Temperate")),
                    cld = if (z$p < 0.05) c("a", "b") else c("a", "a"))
  lab$y <- tapply(z$x$y, z$x$zone, max)[as.character(lab$zone)] + 0.05 * diff(range(z$x$y))
  lab$n <- as.integer(table(z$x$zone)[as.character(lab$zone)])
  ggplot(z$x, aes(zone, y)) +
    geom_boxplot(aes(fill = zone), outlier.size = 0.5, width = 0.55, color = "grey25",
                 linewidth = 0.35, show.legend = FALSE) +
    geom_text(data = lab, aes(label = cld), size = 4.5, fontface = "bold") +
    geom_text(data = lab, aes(y = -Inf, label = paste0("n=", n)), vjust = -0.6, size = 3,
              color = "grey40") +
    scale_fill_manual(values = c(Tropical = RED_RAMP[1], Temperate = BLUE_RAMP[1])) +
    labs(x = NULL, y = PC) + theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(size = 11, face = "bold"))
}
save_fig(tag_panels(zone_box(zt[["ecoregion PC1"]], "PC1") | zone_box(zt[["ecoregion PC2"]], "PC2")),
         "FigS3_climate_zone_boxplots", 11, 6)

# 7. Fig S5: predictor correlations --------------------------------------------
# Pearson r on the values used in the regressions (log-adjusted). Lower
# triangle; fill = r, label = r with significance stars from cor.test.
# White text only on the dark-red end (the blue end of the scale stays light).
v  <- c("SST_clim", "salinity_clim", "wave.height", "kd490_clim",
        "nitrate_clim", "phosphate_clim", "iron_clim", "spco2_clim")   # display order
pr <- expand.grid(i = seq_along(v), j = seq_along(v))
pr <- pr[pr$j <= pr$i, ]                                     # lower triangle + diagonal
ct <- Map(function(a, b) cor.test(d_env[[v[a]]], d_env[[v[b]]]), pr$i, pr$j)
pr$r <- vapply(ct, function(z) unname(z$estimate), numeric(1))
pr$p <- vapply(ct, `[[`, numeric(1), "p.value")
pr$row <- factor(PRED_SHORT[v[pr$i]], levels = rev(PRED_SHORT[v]))
pr$col <- factor(PRED_SHORT[v[pr$j]], levels = PRED_SHORT[v])
pr$lab <- ifelse(pr$i == pr$j, "1", sprintf("%.2f\n%s", pr$r, star(pr$p)))

fig_corr <- ggplot(pr, aes(col, row, fill = r)) +
  geom_tile(color = "grey30", linewidth = 0.4) +
  geom_text(aes(label = lab, color = r > 0.6), size = 3, fontface = "bold", lineheight = 0.8) +
  scale_fill_gradient2(low = "powderblue", mid = "white", high = "firebrick1",
                       midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "grey10"), guide = "none") +
  coord_equal() +
  labs(x = NULL, y = NULL, caption = sprintf("n = %d;  * p < 0.05, ** p < 0.01, *** p < 0.001",
                                             nrow(d_env))) +
  theme_minimal(base_size = 11) +
  theme(axis.text = element_text(face = "bold", color = "grey10"), panel.grid = element_blank(),
        plot.caption = element_text(color = "grey30"), legend.key.height = unit(1, "cm"))
save_fig(fig_corr, "FigS5_predictor_correlations", 6.5, 5.5)

cmx <- cor(d_env[, v]); dimnames(cmx) <- list(PRED_SHORT[v], PRED_SHORT[v])
save_tab(round(cmx, 3), "text_predictor_correlation_matrix", row.names = TRUE)

# 8. Univariate PC-environment tests (Table S9, Fig S6) ------------------------
kept <- PREDICTORS
for (p in kept) d_env[[paste0(p, ".z")]] <- as.numeric(scale(d_env[[p]]))
rhs <- paste(paste0(kept, ".z"), collapse = " + ")

uni_test <- function(x, PC, p) {
  dd <- data.frame(x = x[[p]], y = x[[PC]])
  sm <- summary(lm(y ~ x, dd))
  sp <- suppressWarnings(cor.test(dd$x, dd$y, method = "spearman"))
  data.frame(PC, predictor = p, R2 = sm$r.squared, rho = unname(sp$estimate),
             rho_p = sp$p.value, slope_p = sm$coefficients[2, 4], n = nrow(dd))
}
tab_uni <- do.call(rbind, lapply(c("PC1", "PC2"), function(PC)
  do.call(rbind, lapply(kept, function(p) uni_test(d_env, PC, p)))))
save_tab(transform(tab_uni, predictor = PRED_SHORT[predictor], R2 = round(R2, 4),
                   rho = round(rho, 3), rho_p = signif(rho_p, 3), slope_p = signif(slope_p, 3)),
         "TableS9_univariate_pc_env")

scatter_grid <- function(PC) {
  st <- do.call(rbind, lapply(kept, function(p) uni_test(dp_env, PC, p)))
  st <- st[order(-st$R2), ]
  panels <- lapply(seq_len(nrow(st)), function(i) {
    s <- st[i, ]
    lab <- sprintf("R2 = %.3f\nr = %.3f\np = %s\nslope p = %s\nn = %d | %s", s$R2, s$rho,
                   format.pval(s$rho_p, digits = 2, eps = 1e-3),
                   format.pval(s$slope_p, digits = 2, eps = 1e-3), s$n,
                   if (s$slope_p < 0.05) "fit" else "no fit (ns)")
    g <- ggplot(dp_env, aes(.data[[s$predictor]], .data[[PC]])) +
      geom_point(aes(color = realm), size = 1.5, alpha = 0.8, show.legend = FALSE)
    if (s$slope_p < 0.05)
      g <- g + geom_smooth(method = "lm", formula = y ~ x, color = "black", linewidth = 0.7)
    g + scale_color_manual(values = pal_realm) +
      annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.05, size = 2.7, label = lab) +
      labs(x = pred_lab(s$predictor, TF$preds), y = PC) + theme_bw(base_size = 10)
  })
  wrap_plots(panels, ncol = 3)
}
save_fig(tag_panels(wrap_elements(full = scatter_grid("PC1")) /
                      wrap_elements(full = scatter_grid("PC2"))),
         "FigS6_pc_vs_env_scatter", 12.6, 21.6)

# 9. OLS + spatial GLS multiple regression (Table 1) ---------------------------
fit_pc <- function(PC) {
  f  <- as.formula(paste(PC, "~", rhs))
  m  <- lm(f, data = d_env); sm <- summary(m)
  mi <- moran_resid(m, d_env)
  g  <- if (isTRUE(mi$p.value < 0.05)) fit_gls(f, d_env, PC) else NULL
  fs <- sm$fstatistic
  list(ols = sm$coefficients, gls = if (!is.null(g)) summary(g$fit)$tTable,
       fit = data.frame(PC, n = nrow(d_env), R2 = round(sm$r.squared, 3),
                        adj_R2 = round(sm$adj.r.squared, 3), F = round(fs[[1]], 2),
                        df = paste(fs[[2]], fs[[3]], sep = "/"),
                        p = signif(pf(fs[[1]], fs[[2]], fs[[3]], lower.tail = FALSE), 3),
                        max_VIF = round(max(car::vif(m)), 2),
                        moran_I = round(mi$observed, 4), moran_p = signif(mi$p.value, 3),
                        gls_range_km = if (!is.null(g)) signif(g$range, 3) else NA,
                        gls_nugget = if (!is.null(g)) signif(g$nugget, 3) else NA))
}
mods <- list(PC1 = fit_pc("PC1"), PC2 = fit_pc("PC2"))
save_tab(rbind(mods$PC1$fit, mods$PC2$fit), "text_pc_model_fit")

cell <- function(tab, term, b = 1, p = 4) {
  if (is.null(tab) || !term %in% rownames(tab)) return("—")
  s <- sprintf("%.2f (%s)", tab[term, b], fmt_p(tab[term, p]))   # manuscript style
  if (tab[term, p] < 0.05) paste0("**", s, "**") else s   # bold markers for the docx
}
tab1 <- data.frame(Predictor = PRED_SHORT[kept], check.names = FALSE,
                   `PC1 OLS β (p)` = sapply(paste0(kept, ".z"), cell, tab = mods$PC1$ols),
                   `PC1 GLS β (p)` = sapply(paste0(kept, ".z"), cell, tab = mods$PC1$gls),
                   `PC2 OLS β (p)` = sapply(paste0(kept, ".z"), cell, tab = mods$PC2$ols),
                   `PC2 GLS β (p)` = sapply(paste0(kept, ".z"), cell, tab = mods$PC2$gls))
save_tab(tab1, "Table1_pc_env_ols_gls")

cat("\n04 done.\n")
