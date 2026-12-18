# =============================================================================
# Mock site tables, for testing the whole pooling run without site data
# =============================================================================
# Writes, for each named site, the aggregate tables the pooling steps read that
# jm_figure_mock.R does not: the cohort table, the VT/PFVC and VT/PBW outcome models
# and E-values (03), the dose tables (03), the surrogate tables (02, 04, 05) and the
# injury slope and day-by-day tables (06, 07), with some counts masked ("<10") as a
# site returns them. The numbers are made up: this tests the reading, pooling and
# drawing, not the models. Run jm_figure_mock.R first for the joint-model tables.
#
# Usage (from the repository root):
#   Rscript code/dev/jm_figure_mock.R <results_root> SITE_A,SITE_B,SITE_C
#   Rscript code/dev/pooling_mock.R  <results_root> SITE_A,SITE_B,SITE_C
#   PBWPFVC_RESULTS_ROOT=<results_root> Rscript code/pooling/run_pooling.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(purrr) })
source(file.path("code", "lib", "masking.R"))
source(file.path("code", "lib", "distribution_figure.R"))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript code/dev/pooling_mock.R <results_root> SITE_A,SITE_B")
root <- args[[1]]
sites <- strsplit(args[[2]], ",")[[1]]
set.seed(20261218)
r <- function(x, d = 3) round(x, d)

for (i in seq_along(sites)) {
  site <- sites[[i]]
  n_cohort <- c(7000, 3500, 1200)[min(i, 3)]
  xs <- file.path(root, site, "cross_sectional"); sg <- file.path(root, site, "surrogate")
  ug <- file.path(root, site, "ungated", "cross_sectional")
  for (d in c(xs, sg, ug)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  out <- function(x, dir, prefix) write_masked_csv(x, file.path(dir, paste0(prefix, site, ".csv")))
  write_csv(tibble(site = site, step_order = 1:2, step = c("all", "analytic"), n_remaining = c(n_cohort * 2, n_cohort)),
            file.path(xs, paste0("attrition_log_", site, ".csv")))

  # --- 03 cohort table (gated, and the ungated cohort a little larger)
  table1 <- function(n) {
    cont <- tribble(~characteristic, ~median, ~spread,
      "Age", 62, 15, "Height", 170, 10, "PBW", 66, 11, "PFVC", 3.6, 0.8, "PBW/PFVC", 18.5, 1.5,
      "VT/PBW", 7.1, 0.8, "VT/PFVC", 13.1, 1.8, "SOFA", 8, 3, "SF ratio", 210, 60, "Compliance", 32, 9,
      "Elastance", 31, 9, "28-day VFDs", 18, 9) %>%
      mutate(median = median * (1 + rnorm(n(), 0, 0.02)), q1 = median - spread * 0.7, q3 = median + spread * 0.7,
             level = NA_character_, n_patients = NA_real_, percent = NA_real_, n = round(n * runif(n(), 0.85, 1)))
    cat_rows <- tribble(~characteristic, ~level, ~share,
      "Sex", "Female", 0.42, "Sex", "Male", 0.58,
      "Race", "White", 0.62, "Race", "Black", 0.18, "Race", "Asian", 0.12, "Race", "Other", 0.08 * (i < 3),
      "Race", "Unknown", if (i < 3) 0.0 else 0.08,
      "In-hospital death", "Yes", 0.27, "Death by day 60", "Yes", 0.30) %>%
      mutate(n_patients = round(n * share), percent = 100 * n_patients / n, median = NA, q1 = NA, q3 = NA, n = n)
    # a small cell, masked on the way out, at the smallest site
    if (i == 3) cat_rows$n_patients[cat_rows$level == "Other"] <- 6
    bind_rows(tibble(characteristic = "Patients", level = NA, n_patients = n, percent = 100, n = n),
              cont %>% select(-spread), cat_rows %>% select(-share)) %>%
      mutate(site = site, across(c(median, q1, q3, percent), ~ r(.x, 2)), .before = 1) %>%
      select(site, characteristic, level, n_patients, percent, median, q1, q3, n)
  }
  out(table1(n_cohort), xs, "table1_")
  out(table1(round(n_cohort * 1.3)), ug, "table1_")

  # --- 03 outcome models: VT/PFVC, VT/PBW and both, mortality and VFDs
  specs <- tribble(~model_spec, ~term, ~b,
    "VT/PFVC", "vtpfvc", 0.035, "VT/PBW", "vtpbw", 0.05,
    "VT/PFVC + VT/PBW", "vtpfvc", 0.04, "VT/PFVC + VT/PBW", "vtpbw", -0.01)
  reg <- expand_grid(analysis = c("Mortality", "28-day VFDs"), adjustment = c("adjusted", "unadjusted"), specs) %>%
    mutate(b = if_else(analysis == "Mortality", b, -8 * b) * (1 + rnorm(n(), 0, 0.3)),
           se = abs(b) * 0.4 + 0.005,
           mort = analysis == "Mortality",
           estimate = if_else(mort, exp(b), b), conf_low = if_else(mort, exp(b - 1.96 * se), b - 1.96 * se),
           conf_high = if_else(mort, exp(b + 1.96 * se), b + 1.96 * se), std_error = se, statistic = b / se,
           p_value = 2 * pnorm(-abs(b / se)), estimate_type = if_else(mort, "OR", "difference"),
           model_family = if_else(mort, "logistic", "linear"), formula = paste("outcome ~", term),
           n_obs = n_cohort, n_events = if_else(mort, round(0.27 * n_cohort), NA_real_),
           outcome_scale = if_else(mort, "odds ratio per unit", "days per unit"), site = site) %>%
    select(term, estimate, conf_low, conf_high, std_error, statistic, p_value, estimate_type, analysis,
           model_spec, model_family, adjustment, formula, n_obs, n_events, outcome_scale, site)
  reg <- bind_rows(reg, reg %>% filter(term == "vtpfvc") %>% mutate(term = "sofa_total", estimate = 1.15))
  out(reg, xs, "regression_results_long_")
  ev <- reg %>% filter(analysis == "Mortality", adjustment == "adjusted", term %in% c("vtpfvc", "vtpbw")) %>%
    transmute(site, analysis, model_spec, term, term_label = if_else(term == "vtpfvc", "VT/PFVC (per 1%)", "VT/PBW (per 1 mL/kg)"),
              estimate_type = "OR", exposure_sd = if_else(term == "vtpfvc", 1.8, 0.8),
              est_linage = estimate, lo_linage = conf_low, hi_linage = conf_high,
              est_splineage = estimate * 0.99, lo_splineage = conf_low * 0.99, hi_splineage = conf_high * 0.99,
              evalue_point = r(estimate + sqrt(estimate * (estimate - 1 + 1e-9)), 2), evalue_ci = r(pmax(1, conf_low), 2))
  out(ev, xs, "evalues_")

  # --- 03 dose tables
  groups <- bind_rows(tibble(group_type = "overall", group_value = "All"),
                      tibble(group_type = "sex", group_value = c("Female", "Male")),
                      tibble(group_type = "race", group_value = c("White", "Black")),
                      tibble(group_type = "age_bin", group_value = c("<50", "50-70", ">70")),
                      tibble(group_type = "height_bin", group_value = c("<165", ">=165")))
  # Figure 2 and S1 tables from simulated patients, through the sites' own writer
  pts <- tibble(sex = sample(c("Female", "Male"), n_cohort, TRUE, c(0.42, 0.58)),
                race = sample(c("WHITE", "BLACK", "OTHER"), n_cohort, TRUE, c(0.65, 0.2, 0.15)),
                age = pmin(pmax(round(rnorm(n_cohort, 62, 15)), 18), 90),
                height = rnorm(n_cohort, if_else(sex == "Male", 177, 163), 7)) %>%
    mutate(pbw = if_else(sex == "Male", 50, 45.5) + 2.3 * (height / 2.54 - 60),
           pfvc = rspiro::pred_GLI(age = age, height = height / 100, gender = if_else(sex == "Male", 1, 2),
                                   ethnicity = case_when(race == "BLACK" ~ 2, race == "OTHER" ~ 5, TRUE ~ 1), param = "FVC"),
           vtpbw = pmin(pmax(rnorm(n_cohort, 6.8, 0.5), 6), 8), vtpfvc = 100 * vtpbw * pbw / (1000 * pfvc))
  ratio_tabs <- distribution_tables(pts$pbw / pts$pfvc, pts$sex, pts$race, pts$age, pts$height, seq(8, 40, by = 0.25), site)
  dose_tabs <- distribution_tables(pts$vtpfvc, pts$sex, pts$race, pts$age, pts$height, seq(4, 25, by = 0.5), site)
  out(ratio_tabs$hist, sg, "surrogate_ratio_dist_hist_")
  write_masked_csv(ratio_tabs$moments, file.path(sg, paste0("surrogate_ratio_dist_moments_", site, ".csv")), group_estimates = dist_group_estimates)
  write_masked_csv(ratio_tabs$fits, file.path(sg, paste0("surrogate_ratio_dist_fits_", site, ".csv")), group_estimates = dist_group_estimates)
  out(dose_tabs$hist, xs, "dose_vtpfvc_dist_hist_")
  write_masked_csv(dose_tabs$moments, file.path(xs, paste0("dose_vtpfvc_dist_moments_", site, ".csv")), group_estimates = dist_group_estimates)
  write_masked_csv(dose_tabs$fits, file.path(xs, paste0("dose_vtpfvc_dist_fits_", site, ".csv")), group_estimates = dist_group_estimates)
  dec <- groups %>% mutate(site = site, n = round(n_cohort * if_else(group_type == "overall", 0.5, 0.25)),
                           mean_log_vtpbw = log(6.8), mean_log_ratio = log(1.85) + rnorm(n(), 0, 0.03),
                           var_log_vtpbw = 0.006, var_log_ratio = 0.009, cov_log_vtpbw_ratio = -0.001) %>%
    mutate(var_log_vtpfvc = var_log_vtpbw + var_log_ratio + 2 * cov_log_vtpbw_ratio,
           share_clinician = var_log_vtpbw / var_log_vtpfvc, share_missizing = var_log_ratio / var_log_vtpfvc,
           share_covariance = 2 * cov_log_vtpbw_ratio / var_log_vtpfvc) %>%
    select(site, group_type, group_value, n, everything())
  out(dec, xs, "dose_variance_decomposition_")

  # --- surrogate tables (02, 04, 05)
  out(tibble(site = site, cohort = c("ventilated", "minimal support"), n = c(n_cohort, round(n_cohort * 0.4)),
             age_mean = 61, female_n = round(c(n_cohort, n_cohort * 0.4) * 0.42), black_n = round(c(n_cohort, n_cohort * 0.4) * 0.18),
             other_race_n = round(c(n_cohort, n_cohort * 0.4) * 0.2), height_mean = 170, pbw_mean = 66, pfvc_mean = 3.6,
             pfvc_age25_mean = 4.4, pva_mean = NA, ptlc_mean = NA, age_over_80_n = round(c(n_cohort, n_cohort * 0.4) * 0.08),
             with_tlc_n = NA, vt_mean = 470, vtpbw_mean = 7.1, with_compliance_n = round(n_cohort * 0.7),
             with_psv_n = round(n_cohort * 0.4), deaths_n = round(c(n_cohort, n_cohort * 0.4) * 0.27)), sg, "surrogate_cohort_")
  sub <- tribble(~grouping, ~subgroup, ~lambda_centred_pct,
    "all", "All", 0, "sex_height", "Female, < 160 cm", 9, "sex_height", "Female, >= 160 cm", 3,
    "sex_height", "Male, < 175 cm", -1, "sex_height", "Male, >= 175 cm", -4,
    "age", "< 50", -12, "age", "50-69", 1, "age", ">= 70", 11,
    "race", "White", -1, "race", "Black", 6, "race", "Asian", 2)
  dist <- sub %>% mutate(site = site, alt = "pfvc",
                         n = round(n_cohort * c(1, .1, .3, .3, .3, .25, .45, .3, .62, .18, .12)),
                         lambda_centred_pct = r(lambda_centred_pct + rnorm(n(), 0, 1), 2),
                         lambda_mean = r(log(18.5) + lambda_centred_pct / 100, 4), lambda_sd = 0.12,
                         lambda_centred_sd = 12, pct_predicted_at_6 = r(11 * (1 + lambda_centred_pct / 100), 2),
                         pct_p10 = pct_predicted_at_6 - 1.5, pct_p90 = pct_predicted_at_6 + 1.5) %>%
    select(site, grouping, subgroup, alt, n, lambda_mean, lambda_sd, lambda_centred_pct, lambda_centred_sd,
           pct_predicted_at_6, pct_p10, pct_p90)
  out(dist, sg, "surrogate_distribution_")
  adjs <- c("none", "age", "sex", "height", "race")
  out(tibble(site = site, alt = "pfvc", adjustment = adjs, n = n_cohort,
             sd_lambda = 0.12, share_lambda_left = c(1, 0.45, 0.9, 0.85, 0.95), sd_log_alt = 0.2, sd_log_pbw = 0.16,
             cor_pbw_alt = 0.8, identifiable = TRUE), sg, "surrogate_identifiability_")
  two_size <- function(model, outcome, gamma, n) expand_grid(model = model, adjustment = adjs) %>%
    mutate(site = site, outcome = outcome, alt = "pfvc", n = n,
           b2 = -gamma * (1 + rnorm(n(), 0, 0.25)) * c(1, 0.6, 1, 0.9, 1)[match(adjustment, adjs)],
           se_b2 = abs(gamma) * 0.35 * sqrt(3000 / n), b1 = 0.5 + rnorm(n(), 0, 0.05), se_b1 = 0.1,
           cov_b1b2 = -0.004, p_b1_zero = 0.01, p_b2_zero = 0.02, p_ratio_only = 0.3, sum_b = b1 + b2,
           gamma = -b2, se_gamma = se_b2, lambda_sd = 0.12, lambda_resid_sd = 0.12 * c(1, .45, .9, .85, .95)[match(adjustment, adjs)],
           share_lambda_left = lambda_resid_sd / 0.12, sigma = 0.3) %>%
    select(site, model, outcome, alt, adjustment, n, b1, se_b1, b2, se_b2, cov_b1b2, p_b1_zero, p_b2_zero,
           p_ratio_only, sum_b, gamma, se_gamma, lambda_sd, lambda_resid_sd, share_lambda_left, sigma)
  out(two_size(c("primary (given log VT)", "naive (coupled)"), "log compliance", -0.35, round(n_cohort * 0.7)), sg, "surrogate_compliance_")
  out(two_size(c("all minimal support", "PS <= 5"), "log VT on minimal support", -0.3, round(n_cohort * 0.4)), sg, "surrogate_psv_")
  out(two_size("ventilated only", "death", 2, n_cohort) %>% mutate(n_events = round(n * 0.27)), sg, "surrogate_mortality_")
  out(tibble(site = site, log_vt_coef = 0.6, se = 0.03, n = round(n_cohort * 0.7)), sg, "surrogate_coupling_")
  out(tibble(outcome = c("death", "log compliance"), demographic = "age per decade", rr = c(1.2, 0.95), model = "unadjusted",
             site = site), sg, "surrogate_benchmark_")

  # --- 06 injury slopes and 07 day by day
  arms <- c("ventilated", "ventilated (ICU clock, control index within 6 h)",
            "no-support control (ICU clock, control index within 6 h)")
  mk <- c(platelets = 0.03, creatinine = 0.02, pressor_dose = 0.05, pressor_any = 0.01, osi = 0.02)
  quick <- expand_grid(marker = names(mk), arm = arms, adjustment = adjs) %>%
    filter(!(marker %in% c("osi", "pressor_dose", "pressor_any") & grepl("control", arm))) %>%
    mutate(site = site, alt = "pfvc", n = if_else(grepl("control", arm), round(n_cohort * 0.3), n_cohort),
           gamma = mk[marker] * (1 + rnorm(n(), 0, 0.3)) * if_else(grepl("control", arm), 0.2, 1),
           se_gamma = mk[marker] * 0.4 * sqrt(3000 / n), b2 = -gamma, se_b2 = se_gamma, b1 = 0.01, se_b1 = 0.01,
           scale = if_else(marker == "pressor_any", "probability per day", "log units per day"), sigma = 0.2,
           lambda_sd = 0.12, lambda_resid_sd = 0.1, share_lambda_left = 0.8) %>%
    select(site, marker, arm, alt, adjustment, n, b1, se_b1, b2, se_b2, gamma, se_gamma, scale, sigma,
           lambda_sd, lambda_resid_sd, share_lambda_left)
  out(quick, sg, "injury_quick_")
  lag <- expand_grid(marker = c("platelets", "creatinine", "pressor_dose"), lag = 1:3,
                     model = c("main", "no VT/PBW"), adjustment = c("none", "age"), term = c("s", "lambda", "s:lambda")) %>%
    mutate(site = site, alt = "pfvc", est = rnorm(n(), if_else(term == "s:lambda", 0.02, 0), 0.01), se = 0.008,
           n = n_cohort * 3, n_patients = n_cohort, lo = est - 1.96 * se, hi = est + 1.96 * se,
           p = 2 * pnorm(-abs(est / se)), units = "log units per day") %>%
    select(site, marker, alt, lag, model, adjustment, term, est, se, n, n_patients, lo, hi, p, units)
  out(lag, sg, "injury_lag_")

  # --- 08 horizon panels (24, 72, 168 h), derived from jm_figure_mock.R's daily panel,
  #     so the contrast-by-horizon figure (Figure S1) is drawn too
  inj <- file.path(root, site, "injury")
  daily <- file.path(inj, paste0("jm_level_contrast_pfvc_7d_", site, ".csv"))
  if (file.exists(daily)) for (h in c(24, 72, 168)) {
    read_csv(daily, show_col_types = FALSE, col_types = cols(n_patients = "c", n_deaths = "c")) %>%
      filter(horizon_h == h) %>% mutate(grid = "horizon") %>%
      write_csv(file.path(inj, paste0("jm_level_contrast_pfvc_", h, "h_", site, ".csv")))
    sc <- file.path(inj, paste0("jm_scale_7d_", site, ".csv"))
    if (file.exists(sc)) read_csv(sc, show_col_types = FALSE) %>% mutate(horizon_days = h / 24) %>%
      write_csv(file.path(inj, paste0("jm_scale_", h, "h_", site, ".csv")))
  }
}
message("mock site tables -> ", root)
