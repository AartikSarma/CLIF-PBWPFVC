# =============================================================================
# A ratio's distribution by sex, race, age and height: site tables and the pooled figure
# =============================================================================
# Figure 2 (PBW:PFVC) and Figure S1 (delivered VT/PFVC) share one layout:
#   top row     violins by sex and by race, each with a cross at the median and IQR,
#               and above each group its mean difference from the reference group
#               (Male; White) with a p-value
#   bottom row  the median and IQR by age band and by height band, with the R^2 and
#               p-value of a quadratic fit in age and a linear fit in height
# Patient rows never leave a site. Each site returns three aggregate tables, written
# here by distribution_tables() and masked by the one rule (lib/masking.R):
#   <prefix>hist_<site>.csv     counts on fixed bins of the ratio, by group (a bin of
#                               1 to 9 patients reads "<10" and counts as 0 when pooled)
#   <prefix>moments_<site>.csv  n, mean and variance by group, and the mean age or
#                               height inside each band (blanked for a group under 10)
#   <prefix>fits_<site>.csv     power sums of age (centred at 60) and height (centred
#                               at 170) and their products with the ratio, so the pooled
#                               least-squares fits and their R^2 are exact
# The pooled medians and IQRs are read off the summed histograms (to within half a
# bin); the means, differences and fits come from the moments and are exact.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })

DIST_AGE_BREAKS    <- c(18, 30, 40, 50, 60, 70, 80, Inf)
DIST_HEIGHT_BREAKS <- c(-Inf, seq(155, 195, by = 5), Inf)
DIST_AGE_CENTRE    <- 60
DIST_HEIGHT_CENTRE <- 170

dist_band_labels <- function(breaks, unit_suffix = "") {
  lo <- head(breaks, -1); hi <- tail(breaks, -1)
  ifelse(is.infinite(lo), paste0("<", hi),
         ifelse(is.infinite(hi), paste0(lo, "+"), paste0(lo, "-", hi - 1)))
}
dist_sex  <- function(x) { x <- tolower(as.character(x)); case_when(x %in% c("female", "f", "1") ~ "Female", x %in% c("male", "m", "0") ~ "Male") }
dist_race <- function(x) { x <- toupper(as.character(x)); case_when(x == "WHITE" ~ "White", x == "BLACK" ~ "Black", x == "OTHER" ~ "Other") }

# ---- site side ----------------------------------------------------------------
# value: the ratio, one per patient; sex, race, age (years), height (cm) alongside.
# Returns list(hist, moments, fits), unmasked: write each with the site's masked writer
# (moments and fits with group_estimates = dist_group_estimates).
dist_group_estimates <- c("mean", "var", "x_mean", paste0("sx", 1:4), "sy", "sxy", "sx2y", "syy")
distribution_tables <- function(value, sex, race, age, height, bin_edges, site) {
  d <- tibble(value = value, sex = dist_sex(sex), race = dist_race(race), age = age, height = height) %>%
    filter(is.finite(value))
  groups <- bind_rows(
    d %>% transmute(group_type = "overall", group_value = "all", value, x = NA_real_),
    d %>% transmute(group_type = "sex", group_value = sex, value, x = NA_real_),
    d %>% transmute(group_type = "race", group_value = race, value, x = NA_real_),
    d %>% transmute(group_type = "age_bin", group_value = as.character(cut(age, DIST_AGE_BREAKS, dist_band_labels(DIST_AGE_BREAKS), right = FALSE)), value, x = age),
    d %>% transmute(group_type = "height_bin", group_value = as.character(cut(height, DIST_HEIGHT_BREAKS, dist_band_labels(DIST_HEIGHT_BREAKS), right = FALSE)), value, x = height)) %>%
    filter(!is.na(group_value))
  hist <- groups %>%
    mutate(v = pmin(pmax(value, min(bin_edges)), max(bin_edges) - 1e-9),
           bin_i = findInterval(v, bin_edges, rightmost.closed = TRUE)) %>%
    count(group_type, group_value, bin_i, name = "count") %>%
    transmute(site = site, group_type, group_value, bin_left = bin_edges[bin_i], bin_right = bin_edges[bin_i + 1], count)
  moments <- groups %>% group_by(group_type, group_value) %>%
    summarise(n = n(), mean = mean(value), var = stats::var(value), x_mean = mean(x), .groups = "drop") %>%
    mutate(site = site, .before = 1)
  power_sums <- function(x, y, predictor, centre) {
    ok <- is.finite(x) & is.finite(y); x <- x[ok] - centre; y <- y[ok]
    tibble(site = site, predictor = predictor, centre = centre, n = length(x),
           sx1 = sum(x), sx2 = sum(x^2), sx3 = sum(x^3), sx4 = sum(x^4),
           sy = sum(y), sxy = sum(x * y), sx2y = sum(x^2 * y), syy = sum(y^2))
  }
  fits <- bind_rows(power_sums(d$age, d$value, "age", DIST_AGE_CENTRE),
                    power_sums(d$height, d$value, "height", DIST_HEIGHT_CENTRE))
  list(hist = hist, moments = moments, fits = fits)
}

# ---- pooling ------------------------------------------------------------------
dist_num <- function(x) suppressWarnings(as.numeric(as.character(x)))   # "<10" -> NA

dist_pool_hist <- function(hist) hist %>%
  mutate(count = coalesce(dist_num(count), 0)) %>%
  group_by(group_type, group_value, bin_left, bin_right) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  mutate(mid = (bin_left + bin_right) / 2)

# quantiles of a binned distribution, linear inside the bin
dist_hist_quantile <- function(lo, hi, count, p) {
  o <- order(lo); lo <- lo[o]; hi <- hi[o]; count <- count[o]
  N <- sum(count); if (N <= 0) return(rep(NA_real_, length(p)))
  cum <- cumsum(count)
  vapply(p, function(q) {
    target <- q * N; i <- which(cum >= target)[1]
    before <- if (i > 1) cum[i - 1] else 0
    lo[i] + (hi[i] - lo[i]) * (target - before) / count[i]
  }, numeric(1))
}
dist_summary <- function(pooled_hist) pooled_hist %>% group_by(group_type, group_value) %>%
  summarise(n_binned = sum(count), q = list(dist_hist_quantile(bin_left, bin_right, count, c(.25, .5, .75))), .groups = "drop") %>%
  mutate(q1 = vapply(q, `[`, 1, FUN.VALUE = numeric(1)), median = vapply(q, `[`, 2, FUN.VALUE = numeric(1)),
         q3 = vapply(q, `[`, 3, FUN.VALUE = numeric(1))) %>% select(-q)

# exact pooled n, mean and variance from each site's group moments; a site group under
# the cell size (n masked, estimates blanked) carries nothing and is left out
dist_pool_moments <- function(moments) moments %>%
  mutate(n = dist_num(n), mean = dist_num(mean), var = dist_num(var), x_mean = dist_num(x_mean)) %>%
  filter(!is.na(n), !is.na(mean), !is.na(var)) %>%
  group_by(group_type, group_value) %>%
  summarise(sites = n(), N = sum(n), grand = sum(n * mean) / N,
            var = (sum((n - 1) * var) + sum(n * (mean - grand)^2)) / (N - 1),
            x_mean = if (all(is.na(x_mean))) NA_real_ else sum(n * x_mean, na.rm = TRUE) / sum(n[!is.na(x_mean)]),
            .groups = "drop") %>% rename(n = N, mean = grand)

# each group against its reference: mean difference, Welch SE, two-sided p
dist_differences <- function(pm, group_type, reference) {
  d <- pm[pm$group_type == group_type, ]; ref <- d[d$group_value == reference, ]
  if (!nrow(ref)) return(NULL)
  d %>% mutate(diff = mean - ref$mean, se = sqrt(var / n + ref$var / ref$n),
               p = if_else(group_value == reference, NA_real_, 2 * stats::pnorm(-abs(diff / se))),
               reference = group_value == reference)
}

# exact pooled least-squares fit of the ratio on a polynomial in the predictor
dist_pooled_fit <- function(fits, predictor, degree) {
  f <- fits %>% filter(.data$predictor == !!predictor) %>%
    mutate(across(c(n, starts_with("sx"), sy, sxy, sx2y, syy), dist_num)) %>% filter(!is.na(n), !is.na(syy))
  if (!nrow(f) || length(unique(f$centre)) != 1) return(NULL)
  S <- c(sum(f$n), sum(f$sx1), sum(f$sx2), sum(f$sx3), sum(f$sx4))
  XtX <- outer(0:degree, 0:degree, function(i, j) S[i + j + 1])
  Xty <- c(sum(f$sy), sum(f$sxy), sum(f$sx2y))[seq_len(degree + 1)]
  beta <- solve(XtX, Xty)
  n <- S[1]; syy <- sum(f$syy)
  rss <- syy - sum(beta * Xty); tss <- syy - sum(f$sy)^2 / n
  r2 <- 1 - rss / tss
  fstat <- ((tss - rss) / degree) / (rss / (n - degree - 1))
  list(r2 = r2, p = stats::pf(fstat, degree, n - degree - 1, lower.tail = FALSE), n = n, sites = nrow(f))
}

dist_p_text <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "f", digits = 3))))
dist_signed <- function(x, digits) paste0(ifelse(x >= 0, "+", "\u2212"), formatC(abs(x), format = "f", digits = digits))

# ---- the figure ---------------------------------------------------------------
# a violin outline from binned counts: a weighted kernel density of the bin midpoints
# (bandwidth one and a half bins), cut at the outermost bins that hold anyone
dist_violin_outline <- function(mid, count, bin_width, x, half_width = 0.375) {
  keep <- count > 0; mid <- mid[keep]; count <- count[keep]
  if (!length(mid)) return(NULL)
  rng <- range(mid) + c(-0.5, 0.5) * bin_width
  den <- stats::density(mid, weights = count / sum(count), bw = 1.5 * bin_width, from = rng[1], to = rng[2], n = 256)
  w <- half_width * den$y / max(den$y)
  tibble(px = c(x - w, rev(x + w)), py = c(den$x, rev(den$x)))
}

DIST_FILLS <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#0072B2", "#D55E00")
# hist, moments, fits: every site's tables bound together (one row per site and group)
# y_label: the ratio and its unit; digits: decimals of the differences
draw_distribution_figure <- function(hist, moments, fits, y_label, digits = 1, title = NULL, subtitle = NULL,
                                     sex_levels = c("Female", "Male"), race_levels = c("Black", "Other", "White"),
                                     references = c(sex = "Male", race = "White")) {
  ph <- dist_pool_hist(hist)
  qs <- dist_summary(ph)
  pm <- dist_pool_moments(moments)
  overall <- ph %>% filter(group_type == "overall")
  y_lim <- dist_hist_quantile(overall$bin_left, overall$bin_right, overall$count, c(0.005, 0.995))
  y_lim <- y_lim + c(-1, 1) * 0.04 * diff(y_lim)
  y_scale <- scale_y_continuous(limits = y_lim, breaks = scales::breaks_pretty(6), oob = scales::oob_squish)
  base_theme <- theme_minimal(base_size = 12) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), legend.position = "none")

  violin_panel <- function(g, levels, x_title, show_y) {
    lv <- intersect(levels, unique(ph$group_value[ph$group_type == g & ph$count > 0]))
    vd <- ph %>% filter(group_type == g, group_value %in% lv, count > 0) %>% mutate(group_value = factor(group_value, lv))
    xd <- qs %>% filter(group_type == g, group_value %in% lv) %>% mutate(group_value = factor(group_value, lv), xn = as.numeric(group_value))
    dd <- dist_differences(pm, g, references[[g]])
    lab <- if (is.null(dd)) xd %>% transmute(group_value, label = "") else
      dd %>% filter(group_value %in% lv) %>%
        transmute(group_value = factor(group_value, lv),
                  label = if_else(reference, "Reference", paste0(dist_signed(diff, digits), "\n", dist_p_text(p))))
    outlines <- bind_rows(lapply(seq_along(lv), function(i) {
      vi <- vd %>% filter(group_value == lv[i])
      o <- dist_violin_outline(vi$mid, vi$count, median(vi$bin_right - vi$bin_left), i)
      if (is.null(o)) NULL else mutate(o, group_value = factor(lv[i], lv))
    }))
    ggplot(outlines, aes(px, py)) +
      geom_polygon(aes(fill = group_value, group = group_value), colour = NA, alpha = 0.65) +
      geom_segment(data = xd, aes(x = xn, xend = xn, y = q1, yend = q3), inherit.aes = FALSE, linewidth = 0.6) +
      geom_segment(data = xd, aes(x = xn - 0.17, xend = xn + 0.17, y = median, yend = median), inherit.aes = FALSE, linewidth = 0.6) +
      geom_text(data = lab %>% mutate(xn = as.numeric(group_value)), aes(xn, Inf, label = label), inherit.aes = FALSE,
                vjust = 1.05, size = 3.6, lineheight = 0.9) +
      scale_x_continuous(breaks = seq_along(lv), labels = lv, expand = expansion(add = 0.5)) +
      scale_fill_manual(values = setNames(DIST_FILLS[seq_along(lv)], lv)) +
      scale_y_continuous(limits = c(y_lim[1], y_lim[2] + 0.22 * diff(y_lim)), breaks = scales::breaks_pretty(6), oob = scales::oob_squish) +
      labs(x = x_title, y = if (show_y) y_label else NULL) + base_theme
  }
  trend_panel <- function(g, predictor, degree, x_title, show_y) {
    td <- qs %>% filter(group_type == g) %>%
      left_join(pm %>% filter(group_type == g) %>% select(group_value, x_mean), by = "group_value") %>%
      filter(is.finite(x_mean), n_binned > 0)
    fit <- dist_pooled_fit(fits, predictor, degree)
    fit_lab <- if (is.null(fit)) "" else
      paste0(if (degree == 2) "Quadratic" else "Linear", " fit: R\u00b2 = ", formatC(fit$r2, format = "f", digits = 2), "\n", dist_p_text(fit$p))
    ggplot(td, aes(x_mean, median)) +
      geom_ribbon(aes(ymin = q1, ymax = q3), fill = "#E8BF96", alpha = 0.45) +
      geom_line(colour = "#2E6DB4", linewidth = 0.8) + geom_point(colour = "#2E6DB4", size = 2) +
      annotate("text", x = min(td$x_mean), y = Inf, label = fit_lab, hjust = 0, vjust = 1.2, size = 3.6, lineheight = 0.9) +
      scale_y_continuous(limits = c(y_lim[1], y_lim[2] + 0.22 * diff(y_lim)), breaks = scales::breaks_pretty(6), oob = scales::oob_squish) +
      labs(x = x_title, y = if (show_y) y_label else NULL) + theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank())
  }
  p <- (violin_panel("sex", sex_levels, "Sex", TRUE) | violin_panel("race", race_levels, "Race", FALSE)) /
    (trend_panel("age_bin", "age", 2, "Age (years)", TRUE) | trend_panel("height_bin", "height", 1, "Height (cm)", FALSE))
  p + plot_annotation(title = title, subtitle = subtitle, theme = theme(plot.title = element_text(face = "bold")))
}

# the pooled summary behind the figure, for estimates/displays/
distribution_summary_table <- function(hist, moments, fits, references = c(sex = "Male", race = "White")) {
  qs <- dist_summary(dist_pool_hist(hist)); pm <- dist_pool_moments(moments)
  diffs <- bind_rows(lapply(names(references), function(g) dist_differences(pm, g, references[[g]])))
  fit_rows <- bind_rows(lapply(list(c("age", 2), c("height", 1)), function(a) {
    f <- dist_pooled_fit(fits, a[[1]], as.integer(a[[2]]))
    if (is.null(f)) NULL else tibble(group_type = paste0(a[[1]], " fit"), group_value = if (a[[2]] == "2") "quadratic" else "linear",
                                     n = f$n, r2 = f$r2, p = f$p, sites = f$sites)
  }))
  bind_rows(qs %>% left_join(pm, by = c("group_type", "group_value")) %>%
              left_join(diffs %>% select(group_type, group_value, diff, se, p), by = c("group_type", "group_value")),
            fit_rows)
}
