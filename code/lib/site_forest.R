# =============================================================================
# The pooled forest style: one row per site, the pool as a diamond at the foot
# =============================================================================
# Every pooled forest (Figures 3, S2, S3, S4) is drawn in one style, so a site keeps
# its colour across the paper:
#   one row per site, Site A nearest the pool, each site its own colour, a point with
#   a capped 95% interval; the pooled estimate a black diamond on the bottom row; a
#   dashed line at the null; a light vertical grid, a thin panel border and a bold
#   title per panel.
# site_forest_colours(levels) gives the colours; site_forest_panel() draws one panel;
# site_forest_layers() gives the shared scales and theme to a figure that facets.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })

SITE_FOREST_POOLED <- "Pooled"
# muted, distinct colours for up to 11 sites, Site A first; more sites are interpolated
SITE_FOREST_BASE <- c("#E1A23B", "#9BB7B2", "#5BB0C0", "#4CA477", "#C8D45A", "#8DB37F",
                      "#3E6E8F", "#B5652B", "#D06B5C", "#8A5B80", "#1A1A1A")
site_forest_colours <- function(site_levels) {
  cols <- if (length(site_levels) <= length(SITE_FOREST_BASE)) SITE_FOREST_BASE[seq_along(site_levels)] else
    grDevices::colorRampPalette(SITE_FOREST_BASE)(length(site_levels))
  c(setNames(cols, site_levels), setNames("#000000", SITE_FOREST_POOLED))
}
# rows bottom to top: the pool, then Site A, Site B, ...
site_forest_rows <- function(site_levels) c(SITE_FOREST_POOLED, site_levels)

site_forest_theme <- function(base_size = 12) theme_minimal(base_size = base_size) +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey88"),
        panel.border = element_rect(colour = "grey45", fill = NA, linewidth = 0.5),
        plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"),
        axis.text.y = element_text(colour = "grey15", size = base_size), legend.position = "none")

# Shared layers for a figure that builds its own ggplot (facets, several columns).
# d must hold site (character), estimate, lo, hi; kind is "Site", "Site, not converged"
# or "Pooled" (made here when absent).
site_forest_prepare <- function(d, site_levels) {
  if (!"kind" %in% names(d)) d$kind <- if_else(d$site == SITE_FOREST_POOLED, "Pooled", "Site")
  d %>% mutate(site = factor(site, site_forest_rows(site_levels)))
}
site_forest_layers <- function(site_levels, null = 0) list(
  geom_vline(xintercept = null, linetype = "dashed", colour = "grey45"),
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.3, orientation = "y", linewidth = 0.6),
  geom_point(aes(shape = kind, size = kind)),
  scale_y_discrete(limits = site_forest_rows(site_levels), drop = FALSE),
  scale_colour_manual(values = site_forest_colours(site_levels), guide = "none"),
  scale_shape_manual(values = c(Site = 16, `Site, not converged` = 1, Pooled = 18), guide = "none"),
  scale_size_manual(values = c(Site = 2.6, `Site, not converged` = 2.6, Pooled = 6), guide = "none"))

# One panel: a title (the outcome), the x-axis label, the null (0 or 1), and the rows.
# Sites with no estimate keep their row, empty. A site not converged is drawn hollow.
site_forest_panel <- function(d, site_levels, title, x_label, null = 0, base_size = 12) {
  d <- site_forest_prepare(d, site_levels)
  ggplot(d, aes(estimate, site, colour = site)) +
    site_forest_layers(site_levels, null) +
    labs(title = title, x = x_label, y = NULL) +
    site_forest_theme(base_size)
}
site_forest_height <- function(n_sites, n_rows = 1) 1.1 + n_rows * (0.3 * (n_sites + 1) + 0.6)
