# =============================================================================
# Synthetic sites for the surrogate analysis (sourced; no file access)
# =============================================================================
# Used by code/tools/make_synthetic_sites.R, surrogate_recovery.R and surrogate_tests.R.
# The plan is SURROGATE_PLAN.md, section 4.
#
# A site is a weighted resample, with replacement and new ids, of the synthetic CLIF
# per-patient table (analysis_surrogate.parquet; ages 18-89, PBW and PFVC defined).
# The sites differ in case mix and tidal-volume dosing, not in biology.
#
# Two worlds per site:
#   native   nothing replaced: compliance, pressure-support VT and death are synthetic
#            CLIF's own (driving pressure is kept, so compliance follows the site's VT)
#   planted  a latent true lung size L = size[truth] * exp(N(0, sd_lung)) sets
#            compliance, pressure-support VT and (through strain VT / L) death
# =============================================================================

# This script reads every size, not just the core PFVC (lib/sizes.R).
if (!nzchar(Sys.getenv("PBWPFVC_SIZES"))) Sys.setenv(PBWPFVC_SIZES = "all")
SITE_SPECS <- list(
  synth_A = list(label = "Site A: native case mix, 6-8 mL/kg PBW", n_vent = 4000, n_ctrl = 3000,
                 weight = function(d) rep(1, nrow(d)), dosing = "native", ps_titration = 0),
  synth_B = list(label = "Site B: older, more Black, shorter; VT from a fixed menu", n_vent = 4000, n_ctrl = 3000,
                 weight = function(d) exp(0.03 * (d$age - 62)) * (1 + 1.5 * (d$race3 == "Black")) * exp(-0.04 * (d$height_cm - 170)),
                 dosing = "menu", ps_titration = 0),
  synth_C = list(label = "Site C: younger; 6 mL/kg PBW drifting with severity; PS titrated to PBW", n_vent = 4000, n_ctrl = 3000,
                 weight = function(d) exp(-0.03 * (d$age - 62)), dosing = "six_drift", ps_titration = 0.4)
)

PLANT_DEFAULTS <- list(sd_lung = 0.13, crs_median = 33, crs_sev = 0.15, crs_bmi = 0.10, crs_noise = 0.20,
                       psv_noise = 0.15, psv_target_ml_per_kg = 7,
                       death_age = 0.04, death_sev = 0.5, death_strain = 1.5)

round10 <- function(x) 10 * round(x / 10)

# The site's set tidal volume (mL), from its dosing rule.
dose_vt <- function(d, rule) {
  if (rule == "native") return(d$tidal_volume_set)
  if (rule == "menu") return(dplyr::case_when(
    d$female == 0 & d$height_cm >= 175 ~ 500, d$female == 0 ~ 450,
    d$female == 1 & d$height_cm >= 165 ~ 450, TRUE ~ 400))
  if (rule == "six_drift") {
    ml <- pmin(pmax(6 + 0.4 * d$zlsf, 5), 8)
    return(round10(d$pbw * ml))
  }
  stop("unknown dosing rule ", rule)
}

# Build a site's native world from the base table (prepared, common sample).
make_site <- function(base, site, seed) {
  spec <- SITE_SPECS[[site]]
  if (is.null(spec)) stop("unknown site ", site)
  set.seed(seed)
  pick <- function(d, n) { w <- spec$weight(d); d[sample.int(nrow(d), n, replace = TRUE, prob = w / sum(w)), , drop = FALSE] }
  v <- pick(base[base$cohort == "vent", ], spec$n_vent)
  c <- pick(base[base$cohort == "control", ], spec$n_ctrl)
  v$hospitalization_id <- sprintf("%s-V%05d", site, seq_len(nrow(v)))
  c$hospitalization_id <- sprintf("%s-C%05d", site, seq_len(nrow(c)))
  d <- add_severity(bind_rows(v, c))
  isv <- d$cohort == "vent"
  d$tidal_volume_set[isv] <- dose_vt(d[isv, ], spec$dosing)
  d$vtpbw <- d$tidal_volume_set / d$pbw
  # native world: compliance is the patient's own; driving pressure follows the site's VT.
  # (Synthetic CLIF's driving pressure scales about 1:1 with its own set VT, so keeping
  # it while changing VT would build a spurious PBW gradient into compliance.)
  d$dp <- ifelse(isv & !is.na(d$crs) & d$crs > 0, d$tidal_volume_set / d$crs, NA_real_)
  d$plateau_pressure_obs <- ifelse(isv, d$peep_set + d$dp, d$plateau_pressure_obs)
  d$ers <- ifelse(!is.na(d$crs), 1000 / d$crs, NA_real_)
  d$site <- site
  d
}

# Plant a truth on a site's native world. truth: one of SURROGATE_SIZES.
# noise = FALSE and round = FALSE give exact relations (unit tests).
# PBW is never a planted truth: the question is which alternative is better, and PBW is
# the biased surrogate in every world. allow_pbw = TRUE exists only for the unit tests'
# negative control (surrogate_tests.R), never for a site or the recovery grid.
plant <- function(d, site, truth, seed, params = PLANT_DEFAULTS, noise = TRUE, round = TRUE, allow_pbw = FALSE) {
  if (truth == "pbw" && !allow_pbw) stop("PBW is never a planted truth; plant one of ", paste(names(SURROGATE_SIZES), collapse = ", "))
  if (!truth %in% c("pbw", names(SURROGATE_SIZES))) stop("unknown truth ", truth)
  spec <- SITE_SPECS[[site]]
  # A patient for whom the true size is undefined (outside its reference equation's
  # range: TLC stops at 80) is not part of this world (amendment 1).
  n_out <- sum(!size_ok(d, truth)); d <- d[size_ok(d, truth), , drop = FALSE]
  set.seed(seed)
  n <- nrow(d); isv <- d$cohort == "vent"
  e <- function(s) if (noise) stats::rnorm(n, 0, s) else rep(0, n)
  logL <- log(d[[truth]]) + e(params$sd_lung)
  logL_c <- logL - mean(logL[isv])
  # compliance (ventilated with a native plateau only: the native missing pattern is kept)
  zb <- { b <- d$bmi; b[is.na(b)] <- mean(b, na.rm = TRUE); z(b) }
  log_crs <- log(params$crs_median) + logL_c - params$crs_sev * d$zlsf - params$crs_bmi * zb + e(params$crs_noise)
  has_pl <- isv & !is.na(d$dp)
  plat <- d$peep_set + d$tidal_volume_set / exp(log_crs)
  if (round) plat <- round(plat)
  plat[!has_pl | plat > 100] <- NA
  dp <- plat - d$peep_set; dp[!is.na(dp) & dp <= 0] <- NA
  d$plateau_pressure_obs <- ifelse(isv, plat, d$plateau_pressure_obs)
  d$dp <- ifelse(isv, dp, d$dp)
  d$crs <- ifelse(isv & !is.na(dp), d$tidal_volume_set / dp, NA_real_)
  d$ers <- ifelse(!is.na(d$crs), 1000 / d$crs, NA_real_)
  # pressure-support VT (patients who had pressure-support rows natively)
  has_ps <- isv & !is.na(d$psv_vt)
  k <- if (any(has_ps)) mean(log(d$psv_vt[has_ps])) - mean(logL_c[has_ps]) else log(450)
  lpsv <- k + logL_c + e(params$psv_noise)
  if (spec$ps_titration > 0) lpsv <- (1 - spec$ps_titration) * lpsv + spec$ps_titration * log(params$psv_target_ml_per_kg * d$pbw)
  psv <- exp(lpsv); if (round) psv <- round10(psv)
  d$psv_vt <- ifelse(has_ps, psv, NA_real_)
  # death: age and severity in both cohorts; strain log(VT / L) on the ventilator only
  strain <- ifelse(isv, log(d$tidal_volume_set) - logL, 0)
  strain <- ifelse(isv, strain - mean(strain[isv]), 0)
  lin <- params$death_age * (d$age - 60) - params$death_sev * d$zlsf + params$death_strain * strain
  intercept <- numeric(n)
  for (coh in unique(d$cohort)) {
    i <- d$cohort == coh
    target <- mean(d$deceased[i], na.rm = TRUE)
    a <- stats::uniroot(function(a) mean(stats::plogis(a + lin[i])) - target, c(-20, 20))$root
    intercept[i] <- a
  }
  p <- stats::plogis(intercept + lin)
  d$deceased <- if (noise) stats::rbinom(n, 1, p) else p
  d$death_prob_true <- p
  attr(d, "truth") <- list(site = site, world = "planted", truth = truth, seed = seed, params = params,
                           patients_outside_truth_range = n_out,
                           ps_titration = spec$ps_titration, dosing = spec$dosing,
                           expected = list(compliance = c(b1 = if (truth == "pbw") 1 else 0, b2_true_alt = 1),
                                           psv = c(b1 = 0, b2_true_alt = 1),
                                           mortality_strain_per_log_unit = params$death_strain))
  d
}
