# =============================================================================
# The joint-model injury figure, one drawing for a site and for the pool
# =============================================================================
# joint_model/figures.R (one site) and pooling/pooled_biotrauma.R (every site) draw the
# same three-panel figure from their own estimates, so the two read the same way:
#   A  the difference toward injury by day (a level plus a rate times time)
#   B  the summary of A: the difference averaged over days 1 to 7 (the area under A's
#      curve over the trajectory days, divided by their number; jm_mean_gap_ tables),
#      severity only beside + age, + sex and + race (at a site, one column per cohort arm it returned; in
#      the pool, one column per site and the pooled estimate). It replaced the rate per
#      day on Dec 17: a gap that opens by day 1 and then holds is all level and no rate.
#   C  the probability that the difference lies in the injury direction, by day
#      (a site: the posterior; the pool: the normal approximation, pnorm(estimate / SE))
# One row per marker. The marker and its scale sit in the left strip of panel A; the
# row's counts and convergence sit in the right strip of panel C. Every estimate is
# drawn toward injury: above zero = more injury with a smaller predicted lung.
#
# Markers. The primary markers are platelets, creatinine (dialysis a third competing
# cause), vasopressor dose (norepinephrine-equivalent, days on a pressor) and the
# oxygen saturation index (ventilated only). Any vasopressor (on/off, log-odds) is the
# dose's sensitivity and is drawn only when asked for (PBWPFVC_FIG_MARKERS).
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(patchwork) })

JM_FIG_PRIMARY <- c("platelets", "creatinine", "pressor_dose", "osi")
# The adjustment arms the figures and tables show, in order (joint_model/fit.R,
# PBWPFVC_JM_ARMS): severity only, the mortality model's set (non-respiratory SOFA
# less the marker's own SOFA component, and day-0 S/F), then that model with one of
# age, sex or race at a time, as in the mortality analyses, and (PFVC alone only) with
# height, which tests that form's assumption that height has no effect. The older arms
# (unadjusted: daily severity; adjusted: + age, sex and race together) are opt-in and
# not drawn, so a site run before Dec 18 shows no joint-model estimates until it reruns 08.
JM_ARM_LEVELS <- c("severity", "severity_age", "severity_sex", "severity_race", "severity_height")
JM_ARM_SHORT  <- c(severity = "Severity only", severity_age = "Severity + age", severity_sex = "Severity + sex",
                   severity_race = "Severity + race", severity_height = "Severity + height")
JM_ARM_SEVERITY_TEXT <- "non-respiratory SOFA less the marker's own component (coagulation for platelets, renal for creatinine, cardiovascular for vasopressor dose), and day-0 S/F (not for OSI, which is built from S/F)"
# the same, with a line break, for figure subtitles
JM_ARM_SEVERITY_LINES <- "non-respiratory SOFA less the marker's own component\n(coagulation for platelets, renal for creatinine, cardiovascular for vasopressor dose), and day-0 S/F (not for OSI, which is built from S/F)"
JM_FIG_WORSE <- c(creatinine = "higher", platelets = "lower", bilirubin = "higher", sf = "lower", dp = "higher",
                  ne_equiv_peak = "higher", pressor_dose = "higher", any_pressor = "higher",
                  osi = "higher", oi = "higher")
JM_FIG_LABEL <- c(creatinine = "Creatinine", platelets = "Platelets", bilirubin = "Bilirubin",
                  sf = "SF ratio\n(positive control:\nrecruitment, not injury)",
                  dp = "Driving pressure", ne_equiv_peak = "Vasopressor dose\n(NE-equivalents per kg,\nzero days included)",
                  pressor_dose = "Vasopressor dose\n(days on a pressor; conditional)\n(NE-equivalents per kg)",
                  any_pressor = "Any vasopressor\n(on/off; log-odds)",
                  osi = "Oxygen saturation index\n(numerator-driven, flagged)", oi = "Oxygenation index\n(numerator-driven, flagged)")
# the scale each marker's estimates are on, named in its row
JM_FIG_SCALE <- c(creatinine = "log creatinine", platelets = "log platelet count", bilirubin = "log bilirubin",
                  sf = "log SF ratio", dp = "log driving pressure",
                  ne_equiv_peak = "log NE-equivalent dose", pressor_dose = "log NE-equivalent dose\n(mcg/kg/min)",
                  any_pressor = "log-odds of\nany vasopressor", osi = "log OSI", oi = "log OI")
# short names for the left strip of panel A
JM_FIG_SHORT <- c(creatinine = "Creatinine", platelets = "Platelets", bilirubin = "Bilirubin", sf = "SF ratio",
                  dp = "Driving pressure", ne_equiv_peak = "Vasopressor dose", pressor_dose = "Vasopressor dose",
                  any_pressor = "Any vasopressor", osi = "OSI", oi = "Oxygenation index")

# The markers to draw: `requested` (PBWPFVC_FIG_MARKERS, a comma list) in its order,
# else the primary markers then any other marker present; only markers with estimates
# are drawn. Returns list(present, missing): missing = asked for (or primary) but absent.
jm_fig_markers <- function(available, requested = Sys.getenv("PBWPFVC_FIG_MARKERS", "")) {
  asked <- trimws(strsplit(requested, ",")[[1]])
  asked <- asked[nzchar(asked)]
  wanted <- if (length(asked)) asked else unique(c(JM_FIG_PRIMARY, setdiff(intersect(names(JM_FIG_LABEL), available), "any_pressor")))
  list(present = intersect(wanted, available), missing = setdiff(wanted, available))
}

# A count read back from a masked table can be "<10": show it as it stands.
jm_fig_count <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  ifelse(is.na(v), as.character(x), formatC(v, big.mark = ",", format = "d"))
}

# The left strip of panel A: the marker and the scale of its row.
jm_fig_left_label <- function(m) paste0(JM_FIG_SHORT[m], "\n", JM_FIG_SCALE[m])

# Draw the figure.
#   trend  marker, adjustment, day, inj, inj_lo, inj_hi, p_harm, ok (TRUE = converged)
#   rate   panel B's estimates (the mean gap): marker, adjustment, arm (factor, left to
#          right), e, l, h, ok; optional kind ("Site" / "Pooled") to draw a pooled point
#          as a diamond
#   markers      the rows, top to bottom
#   right_label  named character: the right strip of panel C, per marker
#   rate_title, rate_subtitle, rate_y_label, p_subtitle, unit_text, title, subtitle   text
# Unconverged rows (no TRUE in ok) go last; an unconverged estimate is hollow and dashed.
draw_jm_main_figure <- function(trend, rate, markers, right_label, title, subtitle,
                                rate_title, rate_subtitle, p_subtitle, unit_text,
                                rate_y_label = "mean difference toward injury,\ndays 1 to 7 (the row's scale)",
                                x_label = "days from the index") {
  okabe <- setNames(c("#0072B2", "#E69F00", "#009E73", "#CC79A7", "#D55E00"), JM_ARM_LEVELS)
  converged <- markers[vapply(markers, function(m) any(rate$ok[rate$marker == m & rate$adjustment %in% JM_ARM_LEVELS]), logical(1))]
  row_markers <- c(converged, setdiff(markers, converged))
  left  <- factor(jm_fig_left_label(row_markers), jm_fig_left_label(row_markers))
  right <- factor(right_label[row_markers], right_label[row_markers])
  as_rows <- function(d) d %>% filter(marker %in% row_markers, adjustment %in% JM_ARM_LEVELS) %>%
    mutate(adjustment = factor(adjustment, JM_ARM_LEVELS),
           left = factor(jm_fig_left_label(marker), levels(left)),
           right = factor(right_label[marker], levels(right)))
  trend <- as_rows(trend)
  rate <- as_rows(rate)
  if (!"kind" %in% names(rate)) rate$kind <- "Site"
  rate <- rate %>% mutate(shape_key = case_when(!ok ~ "hollow", kind == "Pooled" ~ "pooled", TRUE ~ "solid"))
  shared <- list(scale_colour_manual(values = okabe, labels = JM_ARM_SHORT, name = NULL),
                 scale_fill_manual(values = okabe, guide = "none"),
                 scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "22"), guide = "none"),
                 scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none"),
                 theme_minimal(base_size = 11), theme(plot.title = element_text(face = "bold")))
  day_breaks <- sort(unique(trend$day))
  pm_a <- ggplot(trend, aes(day, inj, colour = adjustment, fill = adjustment)) +
    geom_hline(yintercept = 0, colour = "grey55") +
    geom_ribbon(aes(ymin = inj_lo, ymax = inj_hi), alpha = 0.12, colour = NA) +
    geom_line(aes(linetype = ok), linewidth = 0.9) +
    geom_point(aes(shape = ok), size = 1.6) +
    facet_grid(left ~ ., scales = "free_y", switch = "y", drop = FALSE) +
    scale_x_continuous(breaks = day_breaks) + shared +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold")) +
    labs(title = "Difference toward injury", subtitle = "above zero = more injury\nwith a smaller lung",
         x = x_label, y = paste0("difference toward injury, ", unit_text, "\n(on the row's scale, named at left)"))
  pm_b <- ggplot(rate, aes(arm, e, colour = adjustment)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey55") +
    geom_linerange(aes(ymin = l, ymax = h), linewidth = 0.8, position = position_dodge(width = 0.55)) +
    geom_point(aes(shape = shape_key, size = shape_key), fill = "white", position = position_dodge(width = 0.55)) +
    facet_grid(left ~ ., scales = "free_y", drop = FALSE) +
    scale_colour_manual(values = okabe, labels = JM_ARM_SHORT, name = NULL) +
    scale_shape_manual(values = c(solid = 16, hollow = 21, pooled = 18), guide = "none") +
    scale_size_manual(values = c(solid = 2.2, hollow = 2.2, pooled = 3.6), guide = "none") +
    guides(colour = "none") + theme_minimal(base_size = 11) +
    theme(strip.text.y = element_blank(), plot.title = element_text(face = "bold")) +
    labs(title = rate_title, subtitle = rate_subtitle, x = NULL,
         y = rate_y_label)
  pm_c <- ggplot(trend, aes(day, p_harm, colour = adjustment)) +
    geom_hline(yintercept = 0.5, colour = "grey55") +
    geom_hline(yintercept = c(0.025, 0.975), linetype = 3, colour = "grey70") +
    geom_line(aes(linetype = ok), linewidth = 0.9) +
    geom_point(aes(shape = ok), size = 1.6) +
    facet_grid(right ~ ., drop = FALSE) +
    scale_x_continuous(breaks = day_breaks) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + shared +
    theme(strip.text.y = element_text(angle = 0, hjust = 0)) +
    labs(title = "Probability of more injury", subtitle = p_subtitle,
         x = x_label, y = "P(difference in the injury direction)")
  n_arms <- n_distinct(rate$arm)
  pm_a + pm_b + pm_c +
    plot_layout(widths = c(1.35, 0.35 + 0.25 * n_arms, 1), guides = "collect") +
    plot_annotation(tag_levels = "A", title = title, subtitle = subtitle) &
    theme(legend.position = "top")
}
jm_fig_size <- function(n_markers, n_arms) c(width = 13 + 0.8 * n_arms, height = 2.4 + 2.2 * n_markers)
