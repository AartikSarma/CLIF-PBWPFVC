# =============================================================================
# 05 Mechanics: does respiratory mechanics scale with PBW or with predicted FVC?
# =============================================================================
# Reads analysis_surrogate.parquet (01_build_cohorts.R).
#
# Outputs (final/surrogate/, masked):
#   surrogate_compliance_<site>.csv    T4 log Crs (primary, conditioned on log VT; naive; healthier lungs)
#   surrogate_coupling_<site>.csv      the coefficient on log VT in log Crs (0 = dP follows VT)
#   surrogate_elastance_<site>.csv     T6 demographic gradients of log(Ers x size)
#   surrogate_psv_<site>.csv           T5 pressure-support tidal volume (all; by PS level)
#   surrogate_fig3_*, fig4_*, fig5_*, fig6_*
# =============================================================================

SCRIPT <- "05_mechanics"
source(file.path("code", "lib", "surrogate_setup.R"))

# ---- T4 compliance, T6 elastance -----------------------------------------------------
{
  vm <- vent %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs))
  base_mech <- "peep_set + zlsf + ns(bmi, 3)"
  comp <- bind_rows(
    grid_fit(vm, "log_crs", paste("log_vt +", base_mech), expect_b2 = 1, label = "primary (given log VT)"),
    grid_fit(vm, "log_crs", base_mech, expect_b2 = 1, label = "naive (coupled)"),
    grid_fit(vm %>% filter(peep_set <= 8, sf_ratio >= quantile(sf_ratio, 2 / 3, na.rm = TRUE)), "log_crs",
             paste("log_vt +", base_mech), expect_b2 = 1, adj_set = c("none", "age"),
             label = "healthier lungs (PEEP<=8, SF top third)")) %>% mutate(site = site, .before = 1)
  write_out(comp, "compliance")
  # Coupling diagnostic: the coefficient on log VT in log Crs (primary model, PFVC, no
  # adjustment). 0 = driving pressure follows VT one-for-one, so Crs = VT/dP carries no
  # VT and Ers x PBW = dP/(VT/PBW) is not coupled to the dosing rule; 1 = driving
  # pressure does not respond to VT, and compliance and normalised elastance are
  # coupled to the site's dosing rule by arithmetic.
  cfit <- stats::lm(stats::as.formula(paste("log_crs ~ log_vt + log(pbw) + log(pfvc) +", base_mech)), data = vm)
  write_out(tibble(site = site, log_vt_coef = stats::coef(cfit)[["log_vt"]], se = sqrt(stats::vcov(cfit)["log_vt", "log_vt"]),
                   n = stats::nobs(cfit)), "coupling")
  save_fig(forest(comp, "Compliance: log Crs = b1 log PBW + b2 log alternative (+ covariates). If the alternative is lung size: b1 = 0, b2 = 1", 1),
           "fig3_compliance", 13, 8)
  el <- elastance_gradients(vm, base = "") %>% mutate(site = site, .before = 1)
  write_out(el, "elastance")
  p6 <- el %>% mutate(size = factor(size_label(size), levels = size_label(c("pbw", alts)))) %>%
    ggplot(aes(x = t, y = size, colour = demographic)) + geom_vline(xintercept = 0, colour = "grey50") +
    geom_vline(xintercept = c(-1.96, 1.96), linetype = 2, colour = "grey70") +
    geom_point(position = position_dodge(width = 0.5)) +
    labs(x = "standardised gradient (t) of log(Ers x size) on each input alone", y = NULL, colour = NULL,
         title = "Normalised elastance: the right size leaves the least demographic gradient") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  save_fig(p6, "fig6_elastance_gradients", 9, 5)
  # binned calibration: log Crs (net of log VT and covariates) against each log size
  res <- stats::resid(stats::lm(stats::as.formula(paste("log_crs ~ log_vt +", base_mech)), data = vm, na.action = na.exclude))
  cal <- purrr::map_dfr(c("pbw", alts), function(s) {
    # each size on the patients for whom it is defined (TLC stops at 80): a missing
    # size must not reach mean(), which would empty the whole panel
    tibble(size = s, x = log(vm[[s]]), y = res) %>% filter(is.finite(x), is.finite(y)) %>% mutate(x = x - mean(x)) %>%
      mutate(bin = dplyr::ntile(x, 10)) %>% group_by(size, bin) %>% summarise(x = mean(x), y = mean(y), n = n(), .groups = "drop")
  })
  # the fitted exponent per size (slope of log Crs on log size, on the bins), printed in each panel
  slopes <- cal %>% group_by(size) %>% summarise(slope = if (n() >= 3) stats::coef(stats::lm(y ~ x))[[2]] else NA_real_, .groups = "drop") %>%
    mutate(size = factor(size_label(size), levels = size_label(c("pbw", alts))), lab = sprintf("fitted exponent %.2f", slope))
  p4 <- cal %>% mutate(size = factor(size_label(size), levels = size_label(c("pbw", alts)))) %>%
    ggplot(aes(x, y)) + geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "steelblue", linewidth = 0.5) + geom_point() + geom_line() +
    geom_text(data = slopes, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.5, size = 3, inherit.aes = FALSE) +
    facet_wrap(~size, ncol = 3) +
    labs(x = "log size (centred), decile means", y = "log Crs net of log VT, PEEP, severity, BMI",
         title = "Compliance against each size",
         subtitle = "Blue: fitted line. Dashed: proportionality (exponent 1), shown where it falls inside the y range") +
    theme_bw(base_size = 10)
  save_fig(p4, "fig4_compliance_calibration", 10, 6.5)
}

# ---- T5 pressure support ----------------------------------------------------------
{
  vp <- vent %>% filter(!is.na(psv_vt), psv_vt > 0) %>% mutate(log_psv = log(psv_vt))
  psv <- bind_rows(
    grid_fit(vp, "log_psv", "psv_ps + psv_peep", expect_b2 = 1, label = "all minimal support"),
    grid_fit(vp %>% filter(psv_ps <= 5), "log_psv", "psv_peep", expect_b2 = 1, adj_set = c("none", "age"), label = "PS <= 5"),
    grid_fit(vp %>% filter(psv_ps > 5), "log_psv", "psv_peep", expect_b2 = 1, adj_set = c("none", "age"), label = "PS 6-8")) %>%
    mutate(site = site, .before = 1)
  write_out(psv, "psv")
  save_fig(forest(psv, "Pressure-support tidal volume: if the alternative is lung size, b1 = 0, b2 = 1", 1), "fig5_psv", 13, 7)
}
message(SCRIPT, " [", site, "]: done -> ", out_dir)
