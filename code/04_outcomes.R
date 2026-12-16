# =============================================================================
# 04 Outcomes: does PBW's error against predicted FVC predict death?
# =============================================================================
# Reads analysis_surrogate.parquet (01_build_cohorts.R). Ventilated patients only.
#
# Outputs (final/surrogate/, masked):
#   surrogate_mortality_<site>.csv     T7 death, with the SD of lambda left after each adjustment
#   surrogate_benchmark_<site>.csv     T7b the observed demographic RRs on death and compliance
#   surrogate_fig7_mortality_<site>.png
#   surrogate_headtohead_<site>.csv    T7c every pair of sizes in one model (sensitivity: PBWPFVC_SIZES)
# =============================================================================

SCRIPT <- "04_outcomes"
source(file.path("code", "lib", "surrogate_setup.R"))

# ---- T7 mortality ------------------------------------------------------------------
{
  base_mort <- "log_vt + zlsf"
  # Demographics enter one at a time (grid_fit). Joint adjustment for age and race is left out
  # of the core on purpose (decided 2026-12-16): it removes most of the PBW/PFVC contrast, and
  # in the synthetic test it cut small-effect detection from 80% to 11% (code/dev/SYNTHETIC_VALIDATION.md).
  mv <- grid_fit(vent, "deceased", base_mort, family = "binomial", label = "ventilated only")
  # The ventilated vs control difference-in-differences death model was dropped
  # (2026-12-12): death is read in the ventilated cohort only, as supporting evidence.
  mort <- mv %>% mutate(site = site, .before = 1)
  write_out(mort, "mortality")
  bench <- bind_rows(demographic_benchmark(vent, "deceased", base_mort, "binomial") %>% mutate(model = "ventilated only"),
                     demographic_benchmark(vm_or_vent <- vent %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs)),
                                           "log_crs", "log_vt + peep_set + zlsf", "gaussian") %>% mutate(model = "compliance")) %>%
    mutate(site = site, .before = 1)
  write_out(bench, "benchmark")
  p5 <- mort %>% filter(!is.na(gamma)) %>%
    mutate(alt = factor(size_label(alt), levels = size_label(alts)), adjustment = factor(adjustment, levels = rev(adjs)),
           or01 = exp(0.1 * gamma), lo = exp(0.1 * (gamma - 1.96 * se_gamma)), hi = exp(0.1 * (gamma + 1.96 * se_gamma)),
           lab = sprintf("SD lambda %.3f (%.0f%% left)", lambda_resid_sd, 100 * share_lambda_left),
           identifiable = lambda_resid_sd >= IDENTIFIABLE_SD) %>%
    ggplot(aes(x = or01, y = adjustment, xmin = lo, xmax = hi, alpha = identifiable)) +
    geom_vline(xintercept = 1, colour = "grey50") + geom_pointrange(size = 0.25) +
    geom_text(aes(label = lab), vjust = -0.8, size = 2.3) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
    facet_grid(model ~ alt) + scale_x_log10() +
    labs(x = "odds ratio of death per 0.1 log units of lambda at a fixed PBW (95% CI)", y = "adjustment",
         title = "Mortality (ventilated only; supporting): does PBW's error against each size predict death?",
         subtitle = paste0("Label: residual SD of lambda given log PBW and the adjustment (log units), and the share of its unadjusted SD left. ",
                           "Lambda is a fixed function of age, sex, height and race, so no E-value; greyed below ", IDENTIFIABLE_SD, ".")) +
    theme_bw(base_size = 9)
  save_fig(p5, "fig7_mortality", 14, 4.5)
}

# ---- T7c head-to-head between the sizes (sensitivity only: it needs two or more) ----
if (sensitivity_sizes_on() && length(alts) >= 2) {
  vm2 <- vent %>% filter(!is.na(crs), crs > 0) %>% mutate(log_crs = log(crs))
  vp2 <- vent %>% filter(!is.na(psv_vt), psv_vt > 0) %>% mutate(log_psv = log(psv_vt))
  specs <- list(
    list(model = "compliance (given log VT)", d = vm2, y = "log_crs", base = "log_vt + peep_set + zlsf + ns(bmi, 3)", fam = "gaussian"),
    list(model = "pressure-support VT", d = vp2, y = "log_psv", base = "psv_ps + psv_peep", fam = "gaussian"),
    list(model = "mortality, ventilated", d = vent, y = "deceased", base = "log_vt + zlsf", fam = "binomial"))
  h2h <- purrr::map_dfr(specs, function(sp) purrr::map_dfr(Filter(function(pr) all(pr %in% alts), alt_pairs()), function(pr) purrr::map_dfr(c("none", "age"), function(j)
    fit_head_to_head(sp$d, sp$y, pr[1], pr[2], j, sp$base, sp$fam) %>% mutate(model = sp$model, .before = 1)))) %>%
    mutate(site = site, .before = 1)
  write_out(h2h, "headtohead")
}
message(SCRIPT, " [", site, "]: done -> ", out_dir)
