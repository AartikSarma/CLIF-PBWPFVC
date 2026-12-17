# =============================================================================
# 05 Mechanics: is PBW's error against predicted FVC associated with respiratory mechanics?
# =============================================================================
# Reads analysis_surrogate.parquet (01_build_cohorts.R).
#
# Outputs (final/surrogate/, masked):
#   surrogate_compliance_<site>.csv    T4 log Crs (primary, conditioned on log VT; naive; healthier lungs)
#   surrogate_coupling_<site>.csv      the coefficient on log VT in log Crs (0 = dP follows VT)
#   surrogate_psv_<site>.csv           T5 pressure-support tidal volume (all; by PS level)
#   surrogate_fig3_*, fig4_*, fig5_*
# =============================================================================

SCRIPT <- "05_mechanics"
source(file.path("code", "lib", "surrogate_setup.R"))

# ---- T4 compliance -------------------------------------------------------------------
{
  vm <- vent %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs))
  base_mech <- "peep_set + zlsf + ns(bmi, 3)"
  comp <- bind_rows(
    grid_fit(vm, "log_crs", paste("log_vt +", base_mech), label = "primary (given log VT)"),
    grid_fit(vm, "log_crs", base_mech, label = "naive (coupled)"),
    grid_fit(vm %>% filter(peep_set <= 8, sf_ratio >= quantile(sf_ratio, 2 / 3, na.rm = TRUE)), "log_crs",
             paste("log_vt +", base_mech), adj_set = c("none", "age"),
             label = "healthier lungs (PEEP<=8, SF top third)")) %>% mutate(site = site, .before = 1)
  write_out(comp, "compliance")
  # Coupling diagnostic: the coefficient on log VT in log Crs (primary model, PFVC, no
  # adjustment). 0 = driving pressure follows VT one-for-one, so Crs = VT/dP carries no
  # VT and Ers x PBW = dP/(VT/PBW) is not coupled to the dosing rule; 1 = driving
  # pressure does not respond to VT, and compliance is coupled to the site's dosing
  # rule by arithmetic.
  cfit <- stats::lm(stats::as.formula(paste("log_crs ~ log_vt + log(pbw) + log(pfvc) +", base_mech)), data = vm)
  write_out(tibble(site = site, log_vt_coef = stats::coef(cfit)[["log_vt"]], se = sqrt(stats::vcov(cfit)["log_vt", "log_vt"]),
                   n = stats::nobs(cfit)), "coupling")
  save_fig(forest(comp, "Compliance: log Crs = b1 log PBW + b2 log alternative (+ covariates); gamma = -b2 is PBW's error at a fixed PBW"),
           "fig3_compliance", 13, 8)
  # binned calibration: log Crs (net of log VT and covariates) against each log size
  res <- stats::resid(stats::lm(stats::as.formula(paste("log_crs ~ log_vt +", base_mech)), data = vm, na.action = na.exclude))
  cal <- purrr::map_dfr(c("pbw", alts), function(s) {
    # each size on the patients for whom it is defined (TLC stops at 80): a missing
    # size must not reach mean(), which would empty the whole panel
    tibble(size = s, x = log(vm[[s]]), y = res) %>% filter(is.finite(x), is.finite(y)) %>% mutate(x = x - mean(x)) %>%
      mutate(bin = dplyr::ntile(x, 10)) %>% group_by(size, bin) %>% summarise(x = mean(x), y = mean(y), n = n(), .groups = "drop")
  })
  p4 <- cal %>% mutate(size = factor(size_label(size), levels = size_label(c("pbw", alts)))) %>%
    ggplot(aes(x, y)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "steelblue", linewidth = 0.5) + geom_point() + geom_line() +
    facet_wrap(~size, ncol = 3) +
    labs(x = "log size (centred), decile means", y = "log Crs net of log VT, PEEP, severity, BMI",
         title = "Compliance against each size",
         subtitle = "Blue: fitted line") +
    theme_bw(base_size = 10)
  save_fig(p4, "fig4_compliance_calibration", 10, 6.5)
}

# ---- T5 pressure support ----------------------------------------------------------
{
  vp <- vent %>% filter(!is.na(psv_vt), psv_vt > 0) %>% mutate(log_psv = log(psv_vt))
  psv <- bind_rows(
    grid_fit(vp, "log_psv", "psv_ps + psv_peep", label = "all minimal support"),
    grid_fit(vp %>% filter(psv_ps <= 5), "log_psv", "psv_peep", adj_set = c("none", "age"), label = "PS <= 5"),
    grid_fit(vp %>% filter(psv_ps > 5), "log_psv", "psv_peep", adj_set = c("none", "age"), label = "PS 6-8")) %>%
    mutate(site = site, .before = 1)
  write_out(psv, "psv")
  save_fig(forest(psv, "Pressure-support tidal volume: log VT = b1 log PBW + b2 log alternative (+ covariates)"), "fig5_psv", 13, 7)
}
message(SCRIPT, " [", site, "]: done -> ", out_dir)
