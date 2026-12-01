# =============================================================================
# 07_permanova_figures.R
#
# WHAT IT DOES
#   Draws the PERMANOVA figures from the caches 06 writes (no permutations, so
#   re-run freely while adjusting aesthetics):
#   - pairwise PERMANOVA R2 heatmaps (lower triangle, diagonal blacked out),
#     regions grouped tropical -> temperate with a climate-zone strip (n.s. pairs blank)
#   - region vs environment variance-partitioning Venns
#
# MANUSCRIPT OUTPUTS  (analysis_out/figures)
#   Fig 6   pairwise PERMANOVA heatmap, ecoregions
#   Fig S4  pairwise PERMANOVA heatmaps, provinces (A) and realms (B)
#   Fig S7  variance partitioning Venns (adjusted R2): realms (A), provinces (B),
#           ecoregions (C)
#
# INPUTS
#   analysis_out/cache/region_<scale>.rds, varpart_<scale>.rds  (from 06)
#   packages: ggplot2, ggnewscale, patchwork
# =============================================================================

source("analysis/_common.R")
suppressPackageStartupMessages({ library(ggplot2); library(ggnewscale); library(patchwork) })

read_cache <- function(kind, scale) readRDS(file.path(CACHE_DIR, sprintf("%s_%s.rds", kind, scale)))
ZONE_COLS <- c(Tropical = "firebrick2", Temperate = "cornflowerblue")

# 1. Pairwise R2 heatmap -------------------------------------------------------
pairwise_heatmap <- function(scale) {
  R  <- read_cache("region", scale)
  zone <- factor(R$zone, levels = c("Tropical", "Temperate"))
  ord  <- R$levels[order(zone, R$abslat)]                # tropical first, then by |lat|
  n_trop <- sum(R$zone == "Tropical"); nL <- length(ord)

  # one triangle only (the matrix is symmetric): rows run bottom-to-top in the
  # same order as the columns, so tropical x tropical sits bottom-left; the
  # diagonal is blacked out
  yl  <- ord
  pw  <- R$pairwise[, c("r1", "r2", "R2", "sig")]
  sym <- rbind(pw, setNames(pw[, c("r2", "r1", "R2", "sig")], names(pw)))
  sym <- sym[match(sym$r1, ord) < match(sym$r2, ord), ]
  sym$r1 <- factor(sym$r1, levels = ord); sym$r2 <- factor(sym$r2, levels = yl)
  sym$fill <- ifelse(sym$sig, sym$R2, NA)
  diag_df <- data.frame(r1 = factor(ord, levels = ord), r2 = factor(ord, levels = yl))
  strip_x <- data.frame(r = factor(ord, levels = ord), zone = R$zone[ord])
  strip_y <- data.frame(r = factor(ord, levels = yl), zone = R$zone[ord])

  g <- ggplot(sym, aes(r1, r2)) +
    geom_tile(aes(fill = fill), colour = "grey55") +
    geom_tile(data = diag_df, fill = "grey10", colour = "grey55") +
    geom_text(aes(label = ifelse(sig, sprintf("%.2f", R2), "n.s."),
                  colour = sig, fontface = ifelse(sig, "bold", "plain")),
              size = 3, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "grey10", `FALSE` = "grey60")) +
    scale_fill_gradient(low = "#E5F5E0", high = "#00441B", na.value = "white",
                        name = expression(R^2), trans = "sqrt") +
    new_scale_fill() +
    geom_tile(data = strip_x, aes(x = r, y = 0.3, fill = zone), height = 0.4, inherit.aes = FALSE) +
    geom_tile(data = strip_y, aes(x = 0.3, y = r, fill = zone), width = 0.4, inherit.aes = FALSE) +
    scale_fill_manual(values = ZONE_COLS, name = "Zone")
  if (n_trop > 0 && n_trop < nL) {   # outline the tropical x temperate block
    yb <- n_trop + 0.5
    g <- g + annotate("segment", x = n_trop + 0.5, xend = n_trop + 0.5, y = yb, yend = nL + 0.5,
                      colour = "grey20", linewidth = 0.8) +
      annotate("segment", x = 0.5, xend = n_trop + 0.5, y = yb, yend = yb,
               colour = "grey20", linewidth = 0.8)
  }
  # explicit limits keep every region in order (ggplot otherwise drops a level
  # that has no cell in the first layer and appends it at the end)
  g + scale_x_discrete(limits = ord) + scale_y_discrete(limits = yl) +
    coord_cartesian(clip = "off", xlim = c(0.1, nL + 0.5), ylim = c(0.1, nL + 0.5)) +
    labs(x = NULL, y = NULL) + theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 11, colour = "grey10"),
          axis.text.y = element_text(size = 11, colour = "grey10"),
          panel.grid = element_blank(), panel.border = element_blank(),
          plot.margin = margin(20, 12, 8, 12))
}
heat_size <- function(scale) max(7.5, 0.6 * length(read_cache("region", scale)$levels))

s <- heat_size("ecoregion")
save_fig(pairwise_heatmap("ecoregion"), "Fig6_pairwise_permanova_ecoregion", s + 2, s + 1)
s <- heat_size("province") + heat_size("realm")
save_fig(tag_panels(pairwise_heatmap("province") | pairwise_heatmap("realm")),
         "FigS4_pairwise_permanova_province_realm", s + 4, heat_size("province") + 1)

# 2. Variance-partitioning Venn ------------------------------------------------
# equal-size overlapping circles (vegan varpart style, not area-proportional),
# showing the adjusted-R2 fractions (Table S12 "adj" columns)
varpart_venn <- function(scale) {
  V  <- read_cache("varpart", scale)
  V$pure_R <- V$adj_pure_R; V$shared <- V$adj_shared; V$pure_E <- V$adj_pure_E
  V$total  <- V$adj_total
  th <- seq(0, 2 * pi, length.out = 200); r <- 1.15; dx <- 0.72
  circ <- function(cx) data.frame(x = cx + r * cos(th), y = r * sin(th))
  fmt  <- function(v) if (v > 0.0005) sprintf("%.3f", v) else "~0"
  vals <- data.frame(x = c(-dx - 0.42, 0, dx + 0.42),
                     head = c("Pure\nregion", "Shared", "Pure\nenv."),
                     val = c(fmt(V$pure_R), fmt(V$shared), fmt(V$pure_E)))
  ggplot() +
    geom_polygon(data = circ(-dx), aes(x, y), fill = "#B2182B", alpha = .55, colour = "grey30") +
    geom_polygon(data = circ(dx), aes(x, y), fill = "#92C5DE", alpha = .55, colour = "grey30") +
    geom_text(data = vals, aes(x, 0.12, label = head), fontface = "bold", size = 3.1) +
    geom_text(data = vals, aes(x, -0.28, label = val), size = 3.4) +
    annotate("text", x = c(-dx, dx), y = r + 0.22, label = c("Region", "Environment"),
             fontface = "bold", size = 3.6, colour = c("#B2182B", "#2166AC")) +
    annotate("text", x = 0, y = -r - 0.35, size = 3, colour = "grey40",
             label = sprintf("Residuals = %s", fmt(max(1 - V$total, 0)))) +
    coord_equal(clip = "off") + theme_void(base_size = 11) +
    theme(plot.margin = margin(10, 30, 10, 30))
}
save_fig(tag_panels(varpart_venn("realm") | varpart_venn("province") | varpart_venn("ecoregion")),
         "FigS7_varpart_all_scales", 21, 5)

cat("\n07 done.\n")
