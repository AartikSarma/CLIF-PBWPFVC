# =============================================================================
# Mock joint-model tables, for testing the joint-model figures without JMbayes2
# =============================================================================
# Writes, for each named site, the aggregate tables 08_injury_joint_model.R returns
# (jm_level_contrast_, jm_mean_gap_, jm_estimates_, jm_lme_check_, jm_scale_, and creatinine's rrtcause_ twins) on
# the daily 7-day grid, for both exposure forms 08 fits (pfvc: log PFVC alone;
# twoterm_pfvc: log PBW/PFVC beside log PBW), plus the attrition log the pooling needs to
# find and anonymise a site. The numbers are made up: this tests the drawing, not the models.
# Site 3 (if there is one) gets an OSI fit whose lung-size terms did not converge, and
# masked death counts ("<10"), so the hollow and masked paths are drawn too. Each site gets
# the arms 08 fits by default: severity, severity_age, severity_sex, severity_race, and
# severity_height for PFVC alone.
#
# Usage (from the repository root):
#   Rscript code/dev/jm_figure_mock.R <results_root> SITE_A,SITE_B,SITE_C
# then, for one site:
#   PBWPFVC_SITE_NAME=SITE_A PBWPFVC_FIG_DIR=<results_root>/SITE_A/injury PBWPFVC_JM_WITH_RRT=1 \
#     Rscript code/joint_model/figures.R
# and for the pool:
#   PBWPFVC_RESULTS_ROOT=<results_root> PBWPFVC_POOL_STEPS=biotrauma Rscript code/pooling/run_pooling.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(readr); library(purrr) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript code/dev/jm_figure_mock.R <results_root> SITE_A,SITE_B")
root <- args[[1]]
sites <- strsplit(args[[2]], ",")[[1]]
# sites named in PBWPFVC_MOCK_OLD_SITES get the arms of runs before December 18, 2026
# (adjusted, unadjusted), so the note on sites with no severity-only fits is drawn too
old_sites <- strsplit(Sys.getenv("PBWPFVC_MOCK_OLD_SITES", ""), ",")[[1]]
set.seed(20261217)
markers <- c(platelets = 0.004, creatinine = -0.0015, pressor_dose = -0.006, osi = -0.003)   # rate per SD higher log PFVC
days <- 0:7
for (i in seq_along(sites)) {
  site <- sites[[i]]
  inj <- file.path(root, site, "injury"); xs <- file.path(root, site, "cross_sectional")
  dir.create(inj, recursive = TRUE, showWarnings = FALSE); dir.create(xs, recursive = TRUE, showWarnings = FALSE)
  n_cohort <- c(7000, 3500, 1200)[min(i, 3)]
  write_csv(tibble(site = site, step_order = 1:2, step = c("all", "analytic"), n_remaining = c(n_cohort * 2, n_cohort)),
            file.path(xs, paste0("attrition_log_", site, ".csv")))
  write_csv(tibble(cohort = "imv", horizon_days = 7, sd_log_pfvc = 0.18 + 0.02 * i, sd_ldisc = 0.12 + 0.01 * i),
            file.path(inj, paste0("jm_scale_7d_", site, ".csv")))
  for (form in c("pfvc", "twoterm_pfvc")) {
  # ldisc_sd rises as the lung gets smaller at a fixed PBW: its effects run opposite to log PFVC's
  ex <- if (form == "pfvc") "log_pfvc_sd" else "ldisc_sd"; flip <- if (form == "pfvc") 1 else -0.8
  arms <- if (site %in% old_sites) c("adjusted", "unadjusted") else
    c("severity", "severity_age", "severity_sex", "severity_race", if (form == "pfvc") "severity_height")
  fits <- expand_grid(marker = names(markers), adjustment = arms) %>%
    mutate(level = flip * (rnorm(n(), 0, 0.005) + if_else(adjustment %in% c("severity", "unadjusted"), 0.006, 0)),
           rate = flip * markers[marker] * (1 + rnorm(n(), 0, 0.3)), rate_sd = abs(markers[marker]) * 0.6 + 0.001,
           size_rhat = if_else(i == 3 & marker == "osi", 1.31, 1.01), hazard_rhat = 1.05,
           n_patients = round(n_cohort * c(platelets = 0.9, creatinine = 0.6, pressor_dose = 0.5, osi = 0.7)[marker]),
           n_deaths = if (i == 3) "<10" else as.character(round(n_patients * 0.12)))
  level <- fits %>% crossing(day = days) %>%
    mutate(model = "main", exposure = ex, horizon_h = day * 24,
           estimate = level + rate * day, sd = sqrt(0.004^2 + (rate_sd * day)^2),
           lo = estimate - 1.96 * sd, hi = estimate + 1.96 * sd, p_gt0 = pnorm(estimate / sd),
           per_sd_marker = NA_real_, unit = "per SD of the exposure", p_equal = NA_real_, scale = "log marker",
           rhat_gate = size_rhat <= 1.1, size_terms_rhat = size_rhat, association_rhat = hazard_rhat,
           grid = "daily", horizon_days = 7, baseline_form = "outcome", site = site) %>%
    select(marker, model, adjustment, exposure, horizon_h, estimate, lo, hi, p_gt0, per_sd_marker, unit, p_equal, scale,
           n_patients, n_deaths, rhat_gate, size_terms_rhat, hazard_rhat, association_rhat, grid, horizon_days, baseline_form, site)
  # the injury summary, as joint_model/report.R writes it: the contrast averaged over
  # days 1 to 7 (the level plus 4 times the rate, on this linear mock)
  gap <- fits %>%
    mutate(model = "main", exposure = ex, summary = "mean gap days 1-7", from_day = 1L, to_day = 7L,
           estimate = level + 4 * rate, sd = sqrt(0.004^2 + (rate_sd * 4)^2),
           lo = estimate - 1.96 * sd, hi = estimate + 1.96 * sd, p_gt0 = pnorm(estimate / sd),
           per_sd_marker = NA_real_, unit = "per SD of the exposure", scale = "log marker",
           rhat_gate = size_rhat <= 1.1, size_terms_rhat = size_rhat, association_rhat = hazard_rhat,
           grid = "daily", horizon_days = 7, baseline_form = "outcome", site = site) %>%
    select(marker, model, adjustment, exposure, summary, from_day, to_day, estimate, lo, hi, p_gt0, per_sd_marker, unit,
           scale, n_patients, n_deaths, rhat_gate, size_terms_rhat, hazard_rhat, association_rhat, grid, horizon_days,
           baseline_form, site)
  est <- fits %>% rowwise() %>% reframe(
    marker, adjustment, model = "main",
    block = c("longitudinal", "longitudinal", if (form == "twoterm_pfvc") c("longitudinal", "longitudinal"), "survival"),
    term = c(ex, paste0(ex, ":vent_day"), if (form == "twoterm_pfvc") c("lpbw_sd", "lpbw_sd:vent_day"), "np_sofa_z"),
    estimate = c(level, rate, if (form == "twoterm_pfvc") c(0.001, 0.0005), 0.02),
    sd = c(0.004, rate_sd, if (form == "twoterm_pfvc") c(0.004, 0.001), 0.05),
    rhat = c(size_rhat, size_rhat, if (form == "twoterm_pfvc") c(size_rhat, size_rhat), hazard_rhat), n_patients, n_deaths) %>%
    mutate(lo = estimate - 1.96 * sd, hi = estimate + 1.96 * sd, grid = "daily", site = site)
  # the longitudinal submodel fitted alone, as joint_model/report.R writes it: the level
  # and the divergence per day, a little off the joint model's
  lme <- fits %>% rowwise() %>% reframe(
    marker, model = "main", adjustment, exposure = ex,
    term = c("level", "divergence per day", "mean gap days 1-7"),
    jm_estimate = c(level, rate, level + 4 * rate),
    lme_estimate = c(level, rate, level + 4 * rate) * (1 + rnorm(3, 0, 0.1)),
    lme_se = c(0.004, rate_sd * 0.9, sqrt(0.004^2 + (rate_sd * 3.6)^2)), scale = "log marker",
    size_terms_rhat = size_rhat, hazard_rhat, size_gate = size_rhat <= 1.1) %>%
    mutate(jm_lo = jm_estimate - 1.96 * lme_se, jm_hi = jm_estimate + 1.96 * lme_se,
           lme_lo = lme_estimate - 1.96 * lme_se, lme_hi = lme_estimate + 1.96 * lme_se,
           jm_minus_lme = jm_estimate - lme_estimate, jm_minus_lme_in_lme_se = jm_minus_lme / lme_se,
           grid = "daily", horizon_days = 7, site = site)
  write_tag <- function(d, family, rrt) write_csv(d, file.path(inj, paste0("jm_", family, "_", if (rrt) "rrtcause_" else "", form, "_7d_", site, ".csv")))
  write_tag(level %>% filter(marker != "creatinine"), "level_contrast", FALSE)
  write_tag(level %>% filter(marker == "creatinine"), "level_contrast", TRUE)
  write_tag(gap %>% filter(marker != "creatinine"), "mean_gap", FALSE)
  write_tag(gap %>% filter(marker == "creatinine"), "mean_gap", TRUE)
  write_tag(est %>% filter(marker != "creatinine"), "estimates", FALSE)
  write_tag(est %>% filter(marker == "creatinine"), "estimates", TRUE)
  write_tag(lme %>% filter(marker != "creatinine"), "lme_check", FALSE)
  write_tag(lme %>% filter(marker == "creatinine"), "lme_check", TRUE)
  }
}
message("mock joint-model tables for ", paste(sites, collapse = ", "), " -> ", root)
