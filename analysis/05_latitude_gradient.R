# =============================================================================
# 05_latitude_gradient.R
#
# WHAT IT DOES
#   Latitudinal gradient in morphology: PC1, PC2 and each of the seven traits
#   against absolute latitude, on every trait-complete record with coordinates.
#   Same PCA as 04 (same records, same log rule, same scaling), so PC scores
#   match the manuscript.
#   Per response: Spearman rho with |latitude| and a simple OLS slope + R2.
#   Traits are on their analysis scale (logged where 04 logs them). Moran's I of
#   the OLS residuals is reported so the text can note that the gradient test
#   does not account for spatial clustering.
#
# MANUSCRIPT OUTPUTS
#   Fig 7   |latitude| vs PC1, PC2, frond length, max width
#   text_latitude_gradient   Spearman rho / OLS slope per response (cited in text)
#
# INPUTS
#   AGG_CSV (from 01); packages: ggplot2, patchwork, ape
# =============================================================================

source("analysis/_common.R")

TF <- choose_transforms()
d <- read_records()
d <- d[complete.cases(d[, TRAITS]), ]
d <- log_vars(d, TF$traits)
pca <- prcomp(scale(d[, TRAITS]), center = FALSE, scale. = FALSE)
d$PC1 <- pca$x[, 1]; d$PC2 <- pca$x[, 2]

d <- d[complete.cases(d[, c(LAT, LON)]), ]
d$abs_lat <- abs(d[[LAT]])
cat(sprintf("Records with traits + coordinates: %d\n", nrow(d)))

one <- function(y) {
  dd <- data.frame(y = d[[y]], x = d$abs_lat, la = d[[LAT]], lo = d[[LON]])
  dd <- dd[is.finite(dd$y), ]
  sp <- suppressWarnings(cor.test(dd$x, dd$y, method = "spearman"))
  m  <- lm(y ~ x, dd)
  sm <- summary(m)
  names(dd)[3:4] <- c(LAT, LON)
  mi <- moran_resid(m, dd)
  data.frame(response = if (y %in% names(TRAIT_LAB)) TRAIT_LAB[[y]] else y,
             scale = if (y %in% TF$traits) "log" else "raw",
             n = nrow(dd),
             spearman_rho = round(unname(sp$estimate), 3),
             spearman_p = signif(sp$p.value, 3),
             ols_slope_per_deg = signif(coef(m)[["x"]], 3),
             ols_p = signif(sm$coefficients["x", 4], 3),
             R2 = round(sm$r.squared, 3),
             resid_moran_I = round(mi$observed, 3),
             resid_moran_p = signif(mi$p.value, 3))
}

tab <- do.call(rbind, lapply(c("PC1", "PC2", TRAITS), one))
save_tab(tab, "text_latitude_gradient")
print(tab, row.names = FALSE)

# Figure: |latitude| vs PC1, PC2, frond length, max width ------------------------
# points colored by realm (same palette as Fig 4); OLS line; label = equation + R2.
# Logged traits are plotted on their analysis scale (natural log), so the equation
# shown is the fitted one.
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
d$realm <- factor(d[[REGION_COLS["realm"]]])
pal <- realm_cols
pal[setdiff(levels(d$realm), names(pal))] <- "#BBBBBB"

panel <- function(y, ylab) {
  dd <- d[is.finite(d[[y]]), ]
  m  <- lm(dd[[y]] ~ dd$abs_lat)
  b  <- coef(m)
  lhs <- if (y %in% TF$traits) "ln(y)" else "y"
  lab <- sprintf("%s = %.3f %s %.4f x\nR² = %.3f", lhs, b[1],
                 if (b[2] < 0) "−" else "+", abs(b[2]), summary(m)$r.squared)
  ggplot(dd, aes(abs_lat, .data[[y]])) +
    geom_point(aes(color = realm), size = 1.3, alpha = 0.7, show.legend = FALSE) +
    geom_smooth(method = "lm", formula = y ~ x, color = "black", linewidth = 0.7) +
    scale_color_manual(values = pal, na.value = "#BBBBBB") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.2, size = 3.2, label = lab) +
    labs(x = "Absolute latitude (°)", y = ylab) + theme_bw(base_size = 11)
}
lab_tr <- function(tr, unit) if (tr %in% TF$traits) sprintf("ln %s (%s)", TRAIT_LAB[[tr]], unit) else
  sprintf("%s (%s)", TRAIT_LAB[[tr]], unit)
fig <- panel("PC1", "PC1") + panel("PC2", "PC2") +
  panel("length_frond_mm", lab_tr("length_frond_mm", "mm")) +
  panel("max_width_mm", lab_tr("max_width_mm", "mm")) + plot_layout(ncol = 2)
save_fig(tag_panels(fig), "Fig7_latitude_gradient", 9, 8)
cat("\n05 done.\n")
