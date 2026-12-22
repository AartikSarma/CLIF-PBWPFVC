# =============================================================================
# Script 22 (fit): Biotrauma joint models -- one shared-random-effects JM per marker
# PBW vs PFVC Replication Using CLIF Data
# =============================================================================
#
# For each organ-injury marker, fits a joint model (JMbayes2). The defaults are
# figure 4's (PBWPFVC_JM_MODIFIER=pfvc, PBWPFVC_JM_GRID=daily, 7 days, main model),
# which 08_injury_joint_model.R also sets:
#   longitudinal submodel   log marker on day t ~ ns(day, 3)
#                           + log PFVC (per SD of this cohort) + log PFVC x day
#                           + (previous-day VT/PBW minus the index VT/PBW)
#                           + the index VT/PBW + log baseline marker (its day-0
#                           value) + the arm's severity terms:
#                           severity arm    non-respiratory SOFA less the marker's
#                                           own component + day-0 log SF (not for
#                                           the SF-based markers); the severity_age,
#                                           _sex and _race arms add ns(age, 4), sex
#                                           or race, one at a time
#                           unadjusted arm  non-respiratory SOFA + previous-day log
#                                           SF and pressor flag (not the marker's
#                                           own; none with PBWPFVC_JM_NO_LAGS=1)
#                           adjusted arm    the unadjusted arm's + ns(age, 4) + sex
#                                           + race (opt-in, PBWPFVC_JM_ARMS)
#                           [+ BMI, driving pressure only]
#                           random intercept per patient, and a random slope in
#                           day for the markers whose `random` entry below has one.
#                           The control cohort has no VT/PBW terms.
#                           log PFVC x day is the divergence: the change in the
#                           log marker per day per SD of log PFVC.
#   survival submodel       cause-specific Cox stratified by cause (death;
#                           extubation, or escalation in the control), on
#                           standardised non-respiratory SOFA, baseline log SF,
#                           BMI, age, sex and race. No size or dose term: this
#                           submodel corrects for who leaves the panel. Time is
#                           continuous days from t0 (the clock, below), and each patient
#                           enters at their first trajectory day (delayed entry,
#                           Surv(entry_day, event_time, status)): nobody is at
#                           risk in the model before their first modelled value.
#   association             the current value of the log marker on each
#                           cause-specific hazard (PBWPFVC_JM_ASSOC=value_slope
#                           adds the current slope)
#
#   Markers: creatinine, platelets, bilirubin, sf, osi, pressor_dose, and others
#   that the paper does not use.
#
# Model set per marker: the main model on the full cohort, in the arms that
# PBWPFVC_JM_ARMS names (default severity, severity_age, severity_sex, severity_race,
# and severity_height in the pfvc form only;
# unadjusted and adjusted are opt-in). Each
# marker's model excludes its OWN lag (the SF model drops lagged SF, the
# NE-equivalent model drops the lagged pressor flag) and, in the severity arm, its
# own SOFA component.
# Random-effects structure is
# fixed per marker in advance; a fit that fails is reported as failed, never
# refit with a smaller model.
#
# Inputs:  jm_long_{H}d.parquet, jm_surv_{H}d.parquet (joint_model/panel.R, in the
#          site's row-level output folder); on the icu clock jm_long_{H}d_icu.parquet
#          and jm_surv_{H}d_icu.parquet
# Clock (PBWPFVC_JM_CLOCK, lib/biotrauma_grid.R): t0 is the index on the "index" clock
# (the full ventilated arm, the arm without the lags, the channels form) and the first
# ICU admission on the "icu" clock (the ventilated arm on IMV at ICU admission and the
# no-support control, the two sides of every comparison). PBWPFVC_JM_ICU_DAY0=1 and a
# control cohort require the icu clock, so the ventilated mean anchor that the
# ICU_DAY0 anchor run writes comes from the icu-clock panel. Each fit's model_spec
# records its clock. A saved fit is reused by file name alone, and the clock is not in
# the name: a fit made on the other clock is refitted only when its files are deleted.
# Outputs: final/jm_estimates_{tag}.csv   every coefficient of every fit (poolable)
#          final/jm_manifest_{tag}.csv    per fit: status, counts at each entry step
#                                         (n_rows_after_*, n_patients_after_*), the
#                                         fitted formulas, the size-term and hazard R-hat
#
# Convergence: the figure's estimates are gated on the lung-size terms (the size
# level and divergence, size_terms_rhat <= 1.1, lib/biotrauma_grid.R); the hazard-link
# convergence is reported (hazard_rhat) and read with the longitudinal-only
# comparison (jm_lme_check_*, joint_model/report.R).
#          final/jm_severity_anchor_*, jm_severity_anchor_mean_*, jm_scale_*
#          jm_fit_*.rds and jm_result_*.rds beside the inputs: fit bundles with
#          patient-level rows inside, so never in final/
#
# Environment knobs (default first):
#   PBWPFVC_JM_MODIFIER     pfvc | channels | disc | saturated | none | disc_level |
#                           vtpfvc | pfvc_dose | twoterm_{pfvc,pfvc25,va,tlc}   form of the
#                           size term (twoterm: log PBW beside one candidate, INJURY_SURROGATE_PLAN.md); figure 4 is pfvc,
#                           the others are not in the paper
#   PBWPFVC_JM_GRID         daily | 6h; PBWPFVC_JM_HORIZON (7 days, daily grid) or
#                           PBWPFVC_JM_HORIZON_H (48 hours, 6h grid) -- lib/biotrauma_grid.R
#   PBWPFVC_JM_MARKERS      unset (all) | comma list of marker names (see 22e)
#   PBWPFVC_JM_ASSOC        value | value_slope   association on the hazards
#   PBWPFVC_JM_MALA         0 | 1   gradient-based (MALA) update for the fixed effects
#   PBWPFVC_JM_CUM          none | mean | days   cumulative-strain term
#   PBWPFVC_JM_BASELINE     outcome | free | offset   outcome (default): day 0 is the first
#                           outcome row; free: day 0 is a covariate (files get a free_
#                           prefix); offset fixes the baseline coefficient at 1
#                           (log percent change; files get an offset_ prefix)
#   PBWPFVC_JM_HAZARD_AGE   spline | linear   age in the survival submodel (spline by
#                           default since 2026-09-29; see HAZARD_AGE below)
#   PBWPFVC_JM_RRT_EVENT    0 | 1   renal replacement as a third cause (creatinine only)
#   PBWPFVC_JM_SEV_CENTER   unset | "marker=value,..."   severity-standardised control
#   PBWPFVC_JM_SF_BAND      unset | "lo,hi"   index SF band, lo <= SF < hi
#   PBWPFVC_JM_CLOCK        index | icu   the panel's time zero (above)
#   PBWPFVC_JM_ICU_DAY0     0 | 1   icu_day0 patients only (the comparison arm; icu clock)
#   PBWPFVC_JM_ARMS         severity,severity_age,severity_sex,severity_race,severity_height   the arms
#                           fitted; also unadjusted, adjusted (see SEVERITY_ARM_DEMO)
#   PBWPFVC_JM_NO_LAGS      0 | 1   no previous-day SF and pressor terms (sensitivity)
#   PBWPFVC_JM_ANCHOR_ONLY  0 | 1   write the severity-anchor tables and stop
#   PBWPFVC_JM_SHAPE_ONLY   0 | 1   no joint models: the longitudinal shape check
#                           (pfvc form, daily grid; section 22f0) -> final/jm_shape_{tag}
#   PBWPFVC_JM_PLACEBO_N    0 | n   with the shape check, the unadjusted model refitted for
#                           GLI's other indices and n placebo formulas (section 22f0b)
#                           -> final/jm_placebo_{tag}
#   PBWPFVC_JM_LME_ONLY     0 | 1   no joint models: the longitudinal submodel alone, by
#                           maximum likelihood, on the same patients and formula;
#                           its tables are tagged lmeonly_ (jm_estimates_{..}{form}_lmeonly_{h}_{site})
#   PBWPFVC_JM_DEMO_TREND   0 | 1   the adjusted fit also lets age (the spline), sex and race
#                           each have their own trend in day, so the size divergence is
#                           identified only by what the demographic trends leave; adjusted
#                           fits only, tagged demotrend_ (before lmeonly_)
#   PBWPFVC_JM_ITER / _BURNIN / _CHAINS   3500 / 500 / 3 (lower only for plumbing runs;
#                           08_injury_joint_model.R passes 5000 / 1000 / 3)
#   PBWPFVC_JM_THIN         5   thinning of the stored draws
#   PBWPFVC_JM_PAR          1   joint-model fits run at once
#   PBWPFVC_CORES           detected cores - 2
#   PBWPFVC_JM_PILOT        1 | 0   timing pilot before each fit
#   PBWPFVC_JM_HEARTBEAT    60   seconds between progress lines (0 off)
#   PBWPFVC_JM_FRESH        0 | 1   ignore cached fits and existing tables
#
# Usage: uvr run code/joint_model/fit.R
# =============================================================================

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1", MKL_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(tidyverse)
  library(arrow)
  library(here)
  library(splines)
  library(nlme)
  library(survival)
  library(JMbayes2)
  library(parallel)
})
rm(list = ls())
source("utils/config.R")

site_name  <- config$site_name
output_dir <- config$output_dir
final_dir  <- final_dir_for("injury")
dir.create(final_dir, recursive = TRUE, showWarnings = FALSE)

source(here("code", "lib", "biotrauma_grid.R"))
source(here("code", "lib", "masking.R"))   # every exported table is masked
write_csv <- function(x, file, ...) write_masked_csv(x, file, site_min_cell(config), extra_counts = JM_EXTRA_COUNTS)
JM_EXTRA_COUNTS <- c("patient_days", "nonpositive_set_missing", "esrd_censored_day0", "rrt_before_index", "rrt_within_horizon",
                     "creatinine_days_removed_rrt", "lag_missing_rows", "plateau_subset_ge2")   # JM_GRID, STEP, JM_HORIZON, N_PERIODS, h_suffix
N_ITER     <- as.integer(Sys.getenv("PBWPFVC_JM_ITER",   "3500"))
N_BURNIN   <- as.integer(Sys.getenv("PBWPFVC_JM_BURNIN", "500"))
N_CHAINS   <- as.integer(Sys.getenv("PBWPFVC_JM_CHAINS", "3"))
N_CORES    <- suppressWarnings(as.integer(Sys.getenv("PBWPFVC_CORES", unset = NA)))
if (is.na(N_CORES)) N_CORES <- max(1L, detectCores() - 2L)
JM_CORES   <- min(N_CHAINS, N_CORES)
# How the baseline (the marker's first observed value in the window) enters the
# longitudinal submodel.
#   outcome (primary since Dec 22): the day-0 value is the first row of the trajectory,
#          not a covariate. The lung-size terms are a difference on day 0 (their own
#          level) and a rate, and the injury summary is the CHANGE in the difference
#          since day 0, so a marker whose usual level goes with age, sex or race is not
#          read as injury. The day-0 value's noise stays in the residual, as any other
#          day's does. Every covariate also gets its own slope (tr_*:vent_day below):
#          the estimate is a rate, so a main effect alone would not adjust it.
#          Same patients as the free form, plus their day-0 rows.
#   free   (primary until Dec 22): log y_t ~ ... + b * log y_0, b estimated. It conditions
#          on one noisy value, so what that value misses of a patient's usual level
#          stays in the lung-size terms (code/dev/RIGOR_REVIEW.md, 3.3).
#   offset (sensitivity): b fixed at 1, so the outcome is log(y_t / y_0), the
#          log percent change from baseline exactly.
BASELINE_FORM <- Sys.getenv("PBWPFVC_JM_BASELINE", "outcome")
stopifnot(BASELINE_FORM %in% c("outcome", "free", "offset"))
DAY0_OUTCOME <- BASELINE_FORM == "outcome"
# Association structure and sampler. ASSOC = "value" (current value on each
# cause-specific hazard; the default) or "value_slope" (adds the current slope).
# Over 7 days a control patient's marker barely moves, so its slope carries almost
# no information and the slope associations do not converge. MALA = 1 uses
# JMbayes2's gradient-based (MALA) update for the fixed effects, which mixes
# better on the beta-random-effect ridge that random intercepts create.
ASSOC_FORM <- Sys.getenv("PBWPFVC_JM_ASSOC", "value")
stopifnot(ASSOC_FORM %in% c("value", "value_slope"))
USE_MALA   <- identical(Sys.getenv("PBWPFVC_JM_MALA", "0"), "1")
# With the within-between decomposition the patient mean already carries the
# dose level, so the default adds no further cumulative term; "mean" adds the
# running mean VT/PFVC through the previous day, "days" the count of prior days
# above 11% (which grows with time and fights the day spline).
CUM_FORM <- Sys.getenv("PBWPFVC_JM_CUM", "none")
stopifnot(CUM_FORM %in% c("none", "mean", "days"))
CUM_TERM <- switch(CUM_FORM, none = NULL, mean = "mean_prior_vtpfvc", days = "cum_days_above")
# The form of the lung-size term. Figure 4 (the default) is "pfvc", described below.
# "disc" (not in the paper): the within-patient VT/PBW
# change interacts with centred log PBW/PFVC discordance and, in the adjusted
# model, with the age spline (the within-demographic adjudicator: discordance is 99%
# demographics, so a discordance interaction only means something if it survives
# an age interaction). "saturated" interacts the dose change with log PBW and log
# PFVC separately (as the saturated model of 03_vt_pfvc_vs_vt_pbw.R, section 4k). "none"
# fits the dose change alone.
# "pfvc" (the PFVC-level question): is a lower PFVC, at a given
# VT/PBW, associated with a worse marker at the horizon? log PFVC (per SD) enters
# as a between-patient level term and as a divergence over time, beside the
# clinician's dose (patient mean and within-patient change); the read is the
# marker difference per SD of log PFVC at H from the joint posterior, which the
# shared random effects correct for death before H. "disc_level" is its
# companion with log PBW/PFVC. Log PBW and log PFVC are never entered together.
# "channels": the pfvc form with log PFVC replaced by its four GLI
# pieces (height, age, sex, race; lib/biotrauma_grid.R), each with a level and a
# divergence term, in BOTH submodels, in place of the demographic covariates.
# One arm only (the pieces are the demographics). The report tests whether the
# four horizon contrasts are equal: if lung size is the operative quantity they
# are, and the form collapses to the pfvc form unadjusted.
MOD_FORM <- Sys.getenv("PBWPFVC_JM_MODIFIER", "pfvc")
# "vtpfvc": the pfvc form told the reader's way round. VT/PFVC in
# percent of predicted FVC (the patient's mean over the window, centred, per point)
# enters beside the clinician's dose, so the contrast is "patients at the same
# VT/PBW with a different VT/PFVC"; at a given VT/PBW it is the PBW/PFVC
# discordance contrast scaled by the dose. The hazard carries the index VT/PFVC
# (percent) in place of log PFVC.
# "pfvc25" and "disc25_level": the pfvc and disc_level forms with GLI evaluated at
# age 25 (script 03's pfvc_age25): the structural lung size and the strain error
# with GLI's age decline removed (height, sex and race only). Both run in a control.
# At a given VT/PBW, log PBW/PFVC at age 25 is log VT/PFVC at age 25 less a
# constant, so disc25_level is also the VT/PFVC-at-age-25 contrast.
# "disc_tlc" and "disc_va": the disc_level form with PBW over another predicted lung
# volume (script 03: TLC, GLI 2021; alveolar volume, GLI 2017). FRC is not used (dropped
# 2026-12-10: it rises with age while lung function falls). These equations have no race
# term and TLC stops at age 80, so these forms
# run only inside a reference-volume stratum (PBWPFVC_JM_REF_STRATUM, lib/biotrauma_grid.R).
REFVOL_FORMS <- c(disc_tlc = "ptlc", disc_va = "pva")
# "lambda<NNN>" (lambda000 to lambda100): the strain error against a denominator that
# keeps the share lambda = NNN/100 of GLI's age decline in FVC,
#   log V(lambda) = log PFVC at age 25 + lambda (log PFVC - log PFVC at age 25),
# so lambda = 0 is disc25_level and lambda = 1 is disc_level; TLC and alveolar volume
# sit near 0.1-0.25. The lambda sweep reads one strain error along that axis.
LAMBDA_FORM <- grepl("^lambda[0-9]{3}$", MOD_FORM)
LAMBDA <- if (LAMBDA_FORM) as.numeric(substring(MOD_FORM, 7)) / 100 else NA_real_
if (LAMBDA_FORM && LAMBDA > 1) stop("lambda forms run from lambda000 to lambda100; got ", MOD_FORM)
# "agedose": does the age part of the strain error injure more at a larger dose? The
# strain error split into its age-free part (log PBW/PFVC at age 25, ldisc25_sd) and
# its age part (log PFVC at 25 / PFVC, agecomp_sd, the share of GLI's age decline in
# FVC), each with its divergence, and each divergence modified by the index VT/PBW
# (centred, vtpbw_c). Strain is volume over volume, so a strain effect predicts that
# agecomp_sd:vtpbw_c:vent_day (and ldisc25_sd:vtpbw_c:vent_day) are non-zero, with the
# same sign as the divergence; a non-strain effect of age predicts no dose modification.
# Ventilated cohort only (a control has no tidal volume).
TWOTERM_FORM <- MOD_FORM %in% names(TWOTERM_FORMS)        # lib/biotrauma_grid.R
stopifnot(LAMBDA_FORM || TWOTERM_FORM || MOD_FORM %in% c("disc", "saturated", "none", "pfvc", "disc_level", "channels", "vtpfvc", "pfvc_dose",
                                         "pfvc25", "disc25_level", "agedose", names(REFVOL_FORMS)))
if (MOD_FORM %in% names(REFVOL_FORMS) && !nzchar(REF_STRATUM))
  stop("the ", MOD_FORM, " form needs a reference-volume stratum: set PBWPFVC_JM_REF_STRATUM=white or notwhite")
# The control cohorts receive no set tidal volume, so every dose term is dropped
# and the joint model becomes the PFVC trajectory alone. That is the point of
# them: if smaller lungs still diverge where no ventilator is acting, the
# divergence is the patient rather than the breath.
# PBWPFVC_JM_NO_DOSE=1 (lib/biotrauma_grid.R) drops them from the ventilated model too,
# but keeps the rows: DOSE_ROWS still requires the dose observed, so the sensitivity
# fit has the main fit's patients and days and differs only in its terms.
HAS_DOSE  <- config$cohort == "imv" && !NO_DOSE
DOSE_ROWS <- config$cohort == "imv"
# disc_level runs in a control too: log PBW/PFVC exists without a ventilator, and the
# ventilated-minus-control difference of its divergence is the strain-error
# companion of the PFVC difference (the former 27_control_comparison.R)
if (!HAS_DOSE && MOD_FORM %in% c("disc", "saturated", "none", "vtpfvc", "pfvc_dose", "agedose"))
  stop("modifier form '", MOD_FORM, "' needs a ventilator dose; use pfvc, disc_level or channels for the ", config$cohort, " cohort")
# the form's size exposure: the column whose level and divergence the form reads, and
# the one the severity anchor modifies in a severity-standardised control
SIZE_EXPOSURE <- switch(MOD_FORM, disc_level = "ldisc_sd", vtpfvc = "vtpfvc_c", pfvc25 = "log_pfvc25_sd",
                        disc25_level = "ldisc25_sd", disc_tlc = "ldisc_tlc_sd", disc_va = "ldisc_va_sd",
                        agedose = "agecomp_sd",
                        if (LAMBDA_FORM) "ldisc_lambda_sd" else if (TWOTERM_FORM) TWOTERM_FORMS[[MOD_FORM]] else "log_pfvc_sd")
# The arm's label: "adjusted", "unadjusted" or "severity" (a logical TRUE/FALSE still
# means adjusted/unadjusted, as before the severity arm existed)
adj_label <- function(arm) if (MOD_FORM == "channels") "channels" else
  if (is.logical(arm)) (if (arm) "adjusted" else "unadjusted") else arm
# The arms each marker is fitted in (PBWPFVC_JM_ARMS, comma-separated). Since Dec 18
# the default is the severity-only model and one demographic at a time, as in the
# mortality analyses; the two older arms are opt-in and their cached fits are kept.
#   severity       severity only, the mortality model's set: non-respiratory SOFA less
#                  the marker's own SOFA component (coagulation for platelets, renal for
#                  creatinine, cardiovascular for the pressor markers; ANCHOR_DROP,
#                  lib/biotrauma_grid.R) and day-0 log S/F; no previous-day S/F or
#                  pressor terms; no demographics
#   severity_age   severity + ns(age, 4)
#   severity_sex   severity + sex
#   severity_race  severity + race (left out inside the White reference-volume stratum)
#   unadjusted     daily severity: non-respiratory SOFA, previous-day log S/F and
#                  pressor flag (less the marker's own); no demographics (opt-in)
#   adjusted       the unadjusted arm plus ns(age, 4), sex and race (opt-in)
# Age, sex and race stay in the hazard in every arm: it is the dropout model, the same
# nuisance model throughout (see HAZARD_SPEC), and carries no lung-size term.
#   severity_height severity + ns(height, 3): PFVC alone only. It asks whether log PFVC's
#                  read changes once height is held, the test of the PFVC-alone model's
#                  assumption that height has no effect of its own. The PBW/PFVC form
#                  (twoterm_pfvc) has no height arm: log PBW is in that model, and PBW
#                  is height and sex, so holding height as well leaves log PBW/PFVC
#                  little to vary on.
SEVERITY_ARM_DEMO <- c(severity = "", severity_age = "ns(age10, 4)", severity_sex = "sex_category",
                       severity_race = "race_category", severity_height = "ns(height_cm, 3)")
HEIGHT_ARM_FORMS <- "pfvc"
JM_ARMS_ALL <- c(names(SEVERITY_ARM_DEMO), "unadjusted", "adjusted")
JM_ARMS <- trimws(strsplit(Sys.getenv("PBWPFVC_JM_ARMS", paste(names(SEVERITY_ARM_DEMO), collapse = ",")), ",")[[1]])
JM_ARMS <- JM_ARMS[nzchar(JM_ARMS)]
if (!length(JM_ARMS) || !all(JM_ARMS %in% JM_ARMS_ALL))
  stop("PBWPFVC_JM_ARMS must name one or more of ", paste(JM_ARMS_ALL, collapse = ", "),
       "; got '", Sys.getenv("PBWPFVC_JM_ARMS"), "'")
if (DAY0_OUTCOME && any(JM_ARMS %in% c("unadjusted", "adjusted")))
  stop("the unadjusted and adjusted arms use the previous day's S/F and pressors, which day 0 does not have; ",
       "set PBWPFVC_JM_BASELINE=free for them")
# The survival submodel. Its job is the correction for who leaves the
# panel (death, extubation, escalation), not the size effect, which the mortality
# analyses estimate. It carries the severity covariates (non-respiratory SOFA,
# baseline log SF, BMI) and age, sex and race, standardised, in every fit, adjusted
# or not: adjustment is a property of the longitudinal size term, and the dropout
# model is the same nuisance model throughout. Log PFVC and VT/PBW are left out. Log
# PFVC is a fixed function of height, age, sex and race, so beside the demographics
# it is identified only by height and the curvature of GLI's age term, and its
# hazard coefficients do not converge at any practical chain length. HAZARD_SPEC and
# MODEL_SPEC, and the hazard's age form, are stored with each fit in the manifest,
# so a fit says what it was made under. They do NOT trigger a refit: a saved fit is
# reused whenever its files exist (below), so a change of specification takes
# effect only with PBWPFVC_JM_FRESH=1 or after the old fit's files are deleted.
CLOCK_SPEC <- if (JM_CLOCK == "icu") "icu (t0 = icu_admission_dttm, the first ICU admission)" else
  "index (t0 = index_dttm, the first qualifying ventilator row)"
HAZARD_SPEC <- paste0("Surv(entry_day, event_time): delayed entry at the first trajectory day, continuous days from t0; ",
                      "severity + demographics, standardised, no size or dose terms; association ", ASSOC_FORM)
MODEL_SPEC <- paste0(if (HAS_DOSE) "dose: between = index VT/PBW (vtpbw_idx), within = previous-day VT/PBW minus vtpbw_idx; "
                     else "dose: none; ",
                     "cohort: ", if (UNGATED) "ungated (no VT/PBW 6-8 gate)" else "VT/PBW 6-8 gate", "; ",
                     if (DAY0_OUTCOME) "baseline: day 0 is the first outcome row, every covariate has its own slope; " else
                       "baseline: the marker's day-0 value only; ",
                     "entry: first trajectory day, event_time > entry_day; ",
                     "clock: ", CLOCK_SPEC, ", continuous days from t0, no measurement after the event time; ",
                     "lags: ", if (NO_LAGS) "none (previous-day SF and pressor dropped)" else "previous-day log SF and pressor flag")
# the time trend is part of each marker's specification: a 3-df natural spline in day
# on the daily grid, linear for the binary on/off marker (its spline did not mix)
time_term_for <- function(mk) if (JM_GRID == "6h" || isTRUE(mk$binary) || !is.null(mk$model)) "vent_day" else "ns(vent_day, 3)"
model_spec_for <- function(mk) paste0(MODEL_SPEC, "; time: ", time_term_for(mk))
# Renal replacement as a third competing cause, for creatinine only. Off by
# default because it redefines the other two: with RRT in, the death hazard is
# the hazard of death BEFORE dialysis, on a risk set that empties faster.
RRT_EVENT  <- identical(Sys.getenv("PBWPFVC_JM_RRT_EVENT", "0"), "1")
# Age in the HAZARD: the 4-df spline (default), as in the longitudinal submodel and
# every adjusted model in 04 and 05, or linear. It was made linear on 2026-09-14
# because log PFVC was then in the hazard beside sex, race and the age spline, of
# which it is nearly a linear combination, and the sampler stalled on that ridge
# (R-hat 3.2). Log PFVC has since left the hazard (HAZARD_SPEC: no size or dose
# terms), so that ridge cannot form, and linear age had not bought convergence in
# its place: the hazard blocks of the linear-age fits still ran to R-hat 1.3-2.1 at
# MIMIC and UCSF. PBWPFVC_JM_HAZARD_AGE=linear restores it.
HAZARD_AGE <- Sys.getenv("PBWPFVC_JM_HAZARD_AGE", "spline")
stopifnot(HAZARD_AGE %in% c("linear", "spline"))
# Every finished fit leaves a small result file (jm_result_*.rds) and a slim
# bundle (jm_fit_*.rds: the posterior draws the report needs, not the model
# object). A fit whose two files exist is reused as it is, whatever the settings or
# the panel it was fitted on: to refit a fit, delete its files. The manifest records
# each fit's own chain settings and model specification, so a reused fit is labelled
# with what it was fitted under.
#   PBWPFVC_JM_FRESH=1   ignore the saved fits and refit everything
USE_FRESH  <- identical(Sys.getenv("PBWPFVC_JM_FRESH", "0"), "1")
# A fit whose lung-size R-hat is above RHAT_GATE is refitted once with chains this many
# times longer (iterations, burn-in and thinning together, so the stored draws stay the
# same in number), and so is a saved fit that failed the gate and was not already run
# that long. PBWPFVC_JM_RETRY_FACTOR=1 turns the retry off.
RETRY_FACTOR <- max(1L, as.integer(Sys.getenv("PBWPFVC_JM_RETRY_FACTOR", "4")))
# Memory: each fit runs its chains as separate processes, and a 7,000-patient
# joint model is large, so fits at a time is capped (PBWPFVC_JM_PAR, default 1)
# below the core budget, and the stored draws are thinned (PBWPFVC_JM_THIN).
N_FITS_MAX <- max(1L, as.integer(Sys.getenv("PBWPFVC_JM_PAR", "1")))
N_THIN     <- max(1L, as.integer(Sys.getenv("PBWPFVC_JM_THIN", "5")))
# Progress reporting (see the MCMC block in fit_one). The pilot costs about
# PILOT_ITER / N_ITER of one chain's time.
USE_PILOT     <- !identical(Sys.getenv("PBWPFVC_JM_PILOT", "1"), "0")
PILOT_ITER    <- 300L   # burn-in 100: shorter pilots fail the adaptive-covariance Cholesky
HEARTBEAT_SEC <- as.integer(Sys.getenv("PBWPFVC_JM_HEARTBEAT", "60"))
# Heartbeat: a detached shell loop that prints elapsed time (and the pilot's
# expected finish) to this process's stderr every HEARTBEAT_SEC while the MCMC
# runs, and exits when the R process ends or stop_heartbeat() kills it.
start_heartbeat <- function(tag, t0, eta_txt) {
  if (HEARTBEAT_SEC <= 0L) return(NULL)
  pidfile <- tempfile("jm_heartbeat_")
  cmd <- sprintf(
    "echo $$ > %s; while kill -0 %d 2>/dev/null; do sleep %d; now=$(date +%%s); el=$(( now - %d )); printf '  [%%s] %s: MCMC %%d:%%02d elapsed%s\\n' \"$(date +%%H:%%M:%%S)\" $(( el / 60 )) $(( el %% 60 )) >&2; done",
    shQuote(pidfile), Sys.getpid(), HEARTBEAT_SEC, as.integer(as.numeric(t0)), tag,
    if (nzchar(eta_txt)) paste0(" (", eta_txt, ")") else "")
  system(paste("bash -c", shQuote(cmd)), wait = FALSE)   # R appends the & itself
  Sys.sleep(0.2)
  pid <- if (file.exists(pidfile)) suppressWarnings(as.integer(readLines(pidfile, n = 1))) else NA_integer_
  list(pid = pid, pidfile = pidfile)
}
stop_heartbeat <- function(hb) {
  if (is.null(hb)) return(invisible(NULL))
  if (is.finite(hb$pid)) suppressWarnings(system2("kill", as.character(hb$pid), stderr = FALSE, stdout = FALSE))
  unlink(hb$pidfile)
  invisible(NULL)
}
# Minimum counts for a fit, and for a marker's severity-anchor tables: the CLIF
# minimum-count standard
MIN_PATIENTS        <- 20L
MIN_DEATHS          <- 5L
MIN_ANCHOR_PATIENTS <- 10L
# A logistic mixed-model coefficient beyond this (log-odds) is flagged as near separation
SEPARATION_COEF <- 15
# per-fit result file (aggregates only; beside the bundles, with the row-level inputs)
result_file <- function(marker, model, adj_lab)
  file.path(output_dir, paste0("jm_result_", marker, "_", model, "_", adj_lab, "_", BASELINE_FORM,
                               if (MOD_FORM != "disc") paste0("_", MOD_FORM) else "",
                               if (DEMO_TREND) "_demotrend" else "",
                               if (RRT_EVENT && marker == "creatinine") "_rrtcause" else "",
                               restrict_sfx_for(marker), "_", h_suffix, ".rds"))
# Shape check (section 22f0): PBWPFVC_JM_SHAPE_ONLY=1 fits the longitudinal submodel
# alone, with the size effect as a line and as a spline in time, and no joint model.
SHAPE_ONLY <- identical(Sys.getenv("PBWPFVC_JM_SHAPE_ONLY", "0"), "1")
SHAPE_SPLIT_DAY <- 3   # early and late divergence meet here: creatinine lags, platelets bottom out about now
if (SHAPE_ONLY && (MOD_FORM != "pfvc" || JM_GRID != "daily"))
  stop("the shape check reads the pfvc form on the daily grid: set PBWPFVC_JM_MODIFIER=pfvc PBWPFVC_JM_GRID=daily")
# Placebo formulas (section 22f0b): PBWPFVC_JM_PLACEBO_N > 0, with the shape check,
# refits each UNADJUSTED longitudinal model with log PFVC replaced by GLI's other
# indices and by that many random weightings of the same inputs (placebo_formulas(),
# lib/biotrauma_grid.R), and writes final/jm_placebo_{tag}.csv. 0 (the default) leaves
# the shape check as figure 4 runs it.
PLACEBO_N <- as.integer(Sys.getenv("PBWPFVC_JM_PLACEBO_N", "0"))
if (is.na(PLACEBO_N) || PLACEBO_N < 0L) stop("PBWPFVC_JM_PLACEBO_N must be a whole number >= 0")
if (PLACEBO_N > 0L && !SHAPE_ONLY) stop("PBWPFVC_JM_PLACEBO_N needs PBWPFVC_JM_SHAPE_ONLY=1")
# The longitudinal submodel alone (PBWPFVC_JM_LME_ONLY=1): the model the joint model
# starts from, fitted by maximum likelihood without the correction for patients who
# leave the panel. A first read of a form before its MCMC, and the comparison that
# jm_lme_check_* makes after it. Its fits are never cached as joint-model results.
LME_ONLY <- identical(Sys.getenv("PBWPFVC_JM_LME_ONLY", "0"), "1")
if (LME_ONLY && SHAPE_ONLY) stop("PBWPFVC_JM_LME_ONLY and PBWPFVC_JM_SHAPE_ONLY are separate runs: set one")
# Demographic trends (PBWPFVC_JM_DEMO_TREND=1). The adjusted model's age, sex and race
# are levels only, so the size divergence (size x day) is still estimated in part from
# how the demographics shape the trajectory. With their own day terms, that part is
# removed: log PBW/PFVC's divergence then rests on the ratio's variation within age,
# sex and race (height's small share and GLI's age curve beyond the spline), and
# log PFVC's mostly on height.
DEMO_TREND <- identical(Sys.getenv("PBWPFVC_JM_DEMO_TREND", "0"), "1")
DEMO_TREND_RHS <- "ns(age10, 4):vent_day + sex_category:vent_day + race_category:vent_day"
if (DEMO_TREND && MOD_FORM == "channels") stop("PBWPFVC_JM_DEMO_TREND needs demographic covariates; the channels form has none")
message("=== joint_model/fit: horizon ", JM_HORIZON, "d, site ", site_name,
        ", MCMC ", N_ITER, "/", N_BURNIN, " x ", N_CHAINS, " chains on ", JM_CORES, " cores ===")
if (N_ITER < 3000L) message("*** PLUMBING setting: N_ITER < 3000; raise PBWPFVC_JM_ITER for any reported fit ***")

# this clock's panel (PBWPFVC_JM_CLOCK, lib/biotrauma_grid.R)
long_all <- read_parquet(panel_path("long"))
surv_all <- read_parquet(panel_path("surv"))
# the ordinal cardiovascular score (cv_score, 22e): daily median MAP and peak
# NE-equivalent dose; the day-0 score is its baseline
CV_DOSE_CUT <- 0.1   # mcg/kg/min NE-equivalent, the cardiovascular SOFA's dose tier
CV_MAP_CUT  <- 70    # mmHg
long_all <- long_all %>%
  mutate(cv_score = case_when(ne_equiv_peak > CV_DOSE_CUT ~ 3, ne_equiv_peak > 0 ~ 2,
                              !is.na(map) & map < CV_MAP_CUT ~ 1, !is.na(map) ~ 0, TRUE ~ NA_real_))
surv_all <- surv_all %>%
  left_join(long_all %>% filter(period == 0L) %>% distinct(hospitalization_id, .keep_all = TRUE) %>%
              transmute(hospitalization_id, cv_score_0 = cv_score), by = "hospitalization_id")
meta     <- readRDS(panel_path("meta"))
# The age-25 exposures (the pfvc25 and disc25_level forms), built here from the
# panel's pfvc_age25 and pbw. They are standardised over this panel's patients, not
# the whole cohort's baseline as log_pfvc_sd is (the panel meta file carries no
# age-25 scale), so their unit is this panel's SD; jm_scale_* records it, and 27
# rescales the control onto the ventilated unit with it as for the other forms.
if (anyNA(surv_all$pfvc_age25) || any(surv_all$pfvc_age25 <= 0))
  stop("the panel has patients without a positive pfvc_age25: rebuild it with joint_model/panel.R")
AGE25_SCALE <- list(log_pfvc25_mean = mean(log(surv_all$pfvc_age25)), log_pfvc25_sd = sd(log(surv_all$pfvc_age25)),
                    ldisc25_mean = mean(log(surv_all$pbw / surv_all$pfvc_age25)), ldisc25_sd = sd(log(surv_all$pbw / surv_all$pfvc_age25)))
surv_all <- surv_all %>%
  mutate(log_pfvc25_sd = (log(pfvc_age25) - AGE25_SCALE$log_pfvc25_mean) / AGE25_SCALE$log_pfvc25_sd,
         ldisc25_sd    = (log(pbw / pfvc_age25) - AGE25_SCALE$ldisc25_mean) / AGE25_SCALE$ldisc25_sd)
# The reference-volume exposures, log PBW over each volume, standardised the same way
# over this panel's patients with the volume (it is NA outside the equation's ages)
REFVOL_SCALE <- map(REFVOL_FORMS, function(volume) {
  x <- log(surv_all$pbw / surv_all[[volume]]); list(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE)) })
for (form in names(REFVOL_FORMS))
  surv_all[[paste0("l", form, "_sd")]] <- (log(surv_all$pbw / surv_all[[REFVOL_FORMS[[form]]]]) - REFVOL_SCALE[[form]]$mean) /
    REFVOL_SCALE[[form]]$sd
# log PBW, standardised over this panel's patients, for the two-term forms
LPBW_SCALE <- list(mean = mean(log(surv_all$pbw)), sd = sd(log(surv_all$pbw)))
surv_all$lpbw_sd <- (log(surv_all$pbw) - LPBW_SCALE$mean) / LPBW_SCALE$sd
# the lambda form's exposure, standardised the same way (NA in every other form)
lambda_raw <- log(surv_all$pbw / surv_all$pfvc_age25) - LAMBDA * (log(surv_all$pfvc_gli) - log(surv_all$pfvc_age25))
LAMBDA_SCALE <- list(mean = mean(lambda_raw), sd = sd(lambda_raw))
surv_all$ldisc_lambda_sd <- (lambda_raw - LAMBDA_SCALE$mean) / LAMBDA_SCALE$sd
# the agedose form's age part, log PFVC at 25 / PFVC (positive, rising with age), standardised
agecomp_raw <- log(surv_all$pfvc_age25 / surv_all$pfvc_gli)
AGECOMP_SCALE <- list(mean = mean(agecomp_raw), sd = sd(agecomp_raw))
surv_all$agecomp_sd <- (agecomp_raw - AGECOMP_SCALE$mean) / AGECOMP_SCALE$sd
if (!identical(meta$clock, JM_CLOCK) || is.null(meta$cohort_scale))
  stop(basename(panel_path("meta")), " was not built on the ", JM_CLOCK, " clock by the current joint_model/panel.R: rebuild the panel")
message("Loaded ", nrow(long_all), " patient-days, ", nrow(surv_all), " patients (", JM_CLOCK, " clock)")

# =============================================================================
# 22e. Marker specification
# =============================================================================
# y      : the daily column;  y0 : its baseline in the surv table, the marker's day-0
#          value (joint_model/panel.R); a patient without one leaves the fit
# own_lag: the lagged confounder that IS this marker's own lag, dropped from its model
# random : pdDiag for the sparse plateau-measured mechanics marker, unstructured otherwise.
#          On the 6h grid the labs (creatinine, platelets, bilirubin) carry one or
#          two values in 48 hours; JMbayes2 refuses a random intercept alone for a
#          single outcome, so they get the pdDiag structure (independent intercept
#          and slope variances, the slope variance shrinking toward zero where the
#          data cannot support it), as the sparse plateau marker already does.
# offset : added before the log for markers with true zeros (NE-equivalent dose)
markers <- list(
  creatinine    = list(y = "creatinine",    y0 = "creatinine_0", own_lag = NULL,       random = if (JM_GRID == "6h") "pddiag" else "unstructured", offset = 0,    label = "Creatinine"),
  platelets     = list(y = "platelets",     y0 = "platelet_0",   own_lag = NULL,       random = if (JM_GRID == "6h") "pddiag" else "unstructured", offset = 0,    label = "Platelets"),
  bilirubin     = list(y = "bilirubin",     y0 = "bilirubin_0",  own_lag = NULL,       random = if (JM_GRID == "6h") "pddiag" else "unstructured", offset = 0,    label = "Bilirubin"),
  sf            = list(y = "sf",            y0 = "sf_0",         own_lag = "l_log_sf", random = "unstructured", offset = 0,    label = "SF ratio"),
  dp            = list(y = "dp",            y0 = "dp_0",         own_lag = NULL,       random = "pddiag",       offset = 0,    label = "Driving pressure"),
  ne_equiv_peak = list(y = "ne_equiv_peak", y0 = "ne_equiv_0",   own_lag = "l_pressor",random = "unstructured", offset = 0.01, label = "NE-equivalent dose"),
  # The oxygenation indices, 100 x mean airway pressure / ratio (SF for OSI, P/F
  # for OI), rising with worse oxygenation. SF is a component of both, so the
  # lagged SF covariate is dropped for them as it is for SF itself (own_lag).
  # Read them beside their numerator, the daily mean airway pressure (map_aw in
  # the panel): an index effect can be the support the patient needed rather than
  # the lung.
  osi           = list(y = "osi",           y0 = "osi_0",        own_lag = "l_log_sf", random = "unstructured", offset = 0,    label = "Oxygen saturation index"),
  oi            = list(y = "oi",            y0 = "oi_0",         own_lag = "l_log_sf", random = "unstructured", offset = 0,    label = "Oxygenation index"),
  # The hurdle's binary part: any vasoactive running in the period (NE-equivalent
  # dose > 0), a logistic mixed model (GLMMadaptive) linked to the hazards through
  # its logit. Unit-invariant, so free of the per-kg height artefact that makes
  # the dose part (ne_equiv_peak) uninterpretable against PFVC. The two together
  # are the hurdle model, fitted as two joint models on the same cohort.
  any_pressor   = list(y = "ne_equiv_peak", y0 = "ne_equiv_0",   own_lag = "l_pressor",random = "pddiag",       offset = 0,    label = "Any vasopressor", binary = TRUE),
  # The hurdle's dose part: log NE-equivalent dose (per kg, the clinician's dosing
  # scale) on the days a pressor runs, with no offset. Zero days are not in this
  # model; going on and off is the binary part's job (any_pressor), so the two
  # together are the two-part model. The day-0 baseline can be zero for a patient
  # who starts later, so it enters as two terms: on_y0 (a pressor running at day 0)
  # and log_y0 (log day-0 dose when on, 0 when off). A patient needs two or more
  # pressor days in the window to enter, as for every marker. Patients leave the
  # dose part as they are weaned; the joint model corrects only for death and
  # extubation, so the dose trajectory is that of patients still on pressors.
  pressor_dose  = list(y = "ne_equiv_peak", y0 = "ne_equiv_0",   own_lag = "l_pressor",random = "unstructured", offset = 0,    label = "Vasopressor dose, days on a pressor", positive = TRUE),
  # Two vasopressor outcomes that do not condition on being on a pressor, so each has
  # a control comparison (the no-support controls also receive pressors). Both are
  # fitted only as longitudinal models (PBWPFVC_JM_LME_ONLY=1), with a random intercept
  # and a linear day term.
  #   pressor_marginal  the daily peak NE-equivalent dose with its zeros, a Tweedie
  #                     mixed model with a log link (glmmTMB): the expected dose
  #                     across on and off days, the hurdle's two parts in one
  #   cv_score          an ordinal cardiovascular score per day: 0 = off pressors
  #                     with median MAP >= 70; 1 = off pressors, MAP < 70; 2 = on a
  #                     pressor at <= 0.1 mcg/kg/min NE-equivalent; 3 = above 0.1. A
  #                     cumulative-logit mixed model (ordinal::clmm); it counts a low
  #                     MAP off pressors, where dose alone is 0
  # The day-0 baseline is coded as for the dose part (on_y0 and log_y0) for the
  # marginal dose, and as the day-0 score for the ordinal score.
  pressor_marginal = list(y = "ne_equiv_peak", y0 = "ne_equiv_0", own_lag = "l_pressor", random = "intercept", offset = 0,
                          label = "Vasopressor dose, every day (Tweedie)", model = "tweedie", zero_baseline = TRUE),
  cv_score      = list(y = "cv_score", y0 = "cv_score_0", own_lag = "l_pressor", random = "intercept", offset = 0,
                       label = "Cardiovascular score (MAP and NE-equivalent dose, ordinal)", model = "ordinal")
)
for (nm in names(markers)) markers[[nm]]$name <- nm   # the output name; any_pressor shares the dose column
want_markers <- Sys.getenv("PBWPFVC_JM_MARKERS", "")
if (nzchar(want_markers)) {
  want <- trimws(strsplit(want_markers, ",")[[1]])
  if (!all(want %in% names(markers))) stop("PBWPFVC_JM_MARKERS names unknown markers: ",
                                          paste(setdiff(want, names(markers)), collapse = ", "))
  markers <- markers[want]
}
# which entry rule a marker's fit uses (see the entry filter in fit_one); stored with
# each result so a cached fit made under the other rule is refitted
entry_rule_for <- function(mk) if (mk$name == "creatinine" && RRT_EVENT) "rrt_one_value" else "two_values"

# =============================================================================
# 22e2. Cohort restrictions: per-marker severity anchor and the baseline SF band
# =============================================================================
# (lib/biotrauma_grid.R defines the anchors and the knobs.) The anchor distribution
# of every marker in this run is written on every run, among patients with that
# marker's baseline, so a floor can be chosen from the ventilated cohort's
# aggregate, one row per anchor value. PBWPFVC_JM_ANCHOR_ONLY=1 writes the table and stops before any fit.
if (!all(ANCHOR_POOL %in% names(surv_all)))
  stop("jm_surv lacks the SOFA components (", paste(setdiff(ANCHOR_POOL, names(surv_all)), collapse = ", "),
       "): rebuild the panel (joint_model/panel.R) with the current code")
anchor_of <- function(patient_table, marker) rowSums(as.matrix(patient_table[, anchor_components(marker)]))
anchor_distribution <- function(anchor_values) {
  tibble(sev_anchor = anchor_values) %>% filter(!is.na(sev_anchor)) %>%
    count(sev_anchor, name = "n_patients") %>% arrange(sev_anchor) %>%
    mutate(pct = round(100 * n_patients / sum(n_patients), 1),
           pct_at_or_above = round(100 * rev(cumsum(rev(n_patients))) / sum(n_patients), 1))
}
severity_anchor <- map_dfr(markers, function(mk) {
  with_baseline <- surv_all %>% filter(!is.na(.data[[mk$y0]]))
  if (nrow(with_baseline) < MIN_ANCHOR_PATIENTS) return(NULL)
  anchor_distribution(anchor_of(with_baseline, mk$name)) %>%
    mutate(marker = mk$name, anchor = anchor_label(mk$name), .before = 1)
}) %>% mutate(cohort = config$cohort, site = site_name)
# Merge-on-write: a table on disk may have been masked (a count read back as "<10" is
# text), so bind old and new rows as text and let readr re-type the columns.
bind_as_text <- function(old, new) {
  as_text <- function(d) dplyr::mutate(d, dplyr::across(dplyr::everything(), as.character))
  suppressMessages(readr::type_convert(dplyr::bind_rows(as_text(old), as_text(new))))
}
if (nrow(severity_anchor)) {
  anchor_path <- file.path(final_dir, paste0("jm_severity_anchor_", clock_tag, h_suffix, "_", site_name, ".csv"))
  if (file.exists(anchor_path)) {   # merge on write: keep other markers' rows from earlier runs
    anchor_on_disk <- read_csv(anchor_path, show_col_types = FALSE)
    # a file without a marker column has the single-anchor layout: replace it
    if ("marker" %in% names(anchor_on_disk))
      severity_anchor <- bind_as_text(anchor_on_disk %>% filter(!marker %in% severity_anchor$marker), severity_anchor)
  }
  write_csv(severity_anchor, anchor_path)
  message("Severity anchor by marker (SOFA components over the 24 h from the index, own component left out):")
  print(as.data.frame(severity_anchor %>% filter(marker %in% names(markers)) %>%
                        select(marker, anchor, sev_anchor, n_patients, pct, pct_at_or_above)), row.names = FALSE)
}
# The unit of every PFVC estimate: log_pfvc_sd is log PFVC standardised over THIS
# cohort's whole baseline (joint_model/panel.R; the panel's meta file carries the
# mean and SD), so a rate "per SD" is in this cohort's own unit on either clock, even
# on the icu clock's ventilated panel, which holds the icu_day0 patients only. The SD
# goes to an aggregate table so the control can be put on the ventilated cohort's unit
# (joint_model/figures.R) and the sites on a common one in
# pooling.
scale_tbl <- tibble(cohort = config$cohort, sd_log_pfvc = meta$cohort_scale$log_pfvc_sd,
                    mean_log_pfvc = meta$cohort_scale$log_pfvc_mean,
                    # the same for log PBW/PFVC (ldisc_sd, the disc_level form)
                    sd_ldisc = meta$cohort_scale$ldisc_sd, mean_ldisc = meta$cohort_scale$ldisc_mean,
                    # the age-25 exposures, over this panel's patients (above)
                    sd_log_pfvc25 = AGE25_SCALE$log_pfvc25_sd, sd_ldisc25 = AGE25_SCALE$ldisc25_sd,
                    sd_ldisc_tlc = REFVOL_SCALE$disc_tlc$sd, sd_ldisc_va = REFVOL_SCALE$disc_va$sd,
                    sd_log_pbw = LPBW_SCALE$sd,
                    lambda = LAMBDA, sd_ldisc_lambda = LAMBDA_SCALE$sd, sd_agecomp = AGECOMP_SCALE$sd,
                    n_patients = meta$cohort_scale$n_patients, horizon_days = JM_HORIZON, site = site_name)
# log_pfvc_sd is log_pfvc standardised by those constants
stopifnot(isTRUE(all.equal(surv_all$log_pfvc_sd, (surv_all$log_pfvc - scale_tbl$mean_log_pfvc) / scale_tbl$sd_log_pfvc)))
write_csv(scale_tbl, file.path(final_dir, paste0("jm_scale_", h_suffix, "_", site_name, ".csv")))
# The patients a marker's fit may use, after the ICU-day-0 restriction and the index
# SF band. log_pfvc_sd keeps the WHOLE-cohort SD, so the per-SD unit matches the
# unrestricted fit.
restricted_patients <- function(mk) {
  kept <- surv_all
  if (ICU_DAY0) kept <- kept %>% filter(icu_day0)
  if (nzchar(REF_STRATUM)) kept <- kept[in_ref_stratum(kept), ] %>%
    filter(if_all(all_of(paste0("l", names(REFVOL_FORMS), "_sd")), is.finite))
  if (nzchar(SF_BAND)) kept <- kept %>% filter(!is.na(sf_index), sf_index >= sf_band_limits[1], sf_index < sf_band_limits[2])
  # a two-term form uses the patients its candidate covers (TLC stops at 80)
  if (TWOTERM_FORM) kept <- kept %>% filter(is.finite(.data[[TWOTERM_FORMS[[MOD_FORM]]]]))
  kept
}

# Inside the White reference-volume stratum race has one level and drops out
RACE_RHS  <- if (REF_STRATUM == "white") "" else " + race_category"
DEMO_RHS  <- paste0("ns(age10, 4) + sex_category", RACE_RHS)
DEMO_RHS_HAZARD <- function() paste0(if (HAZARD_AGE == "spline") "ns(age10, 4)" else "age10_z",
                                     " + sex_category", RACE_RHS)
# Severity covariates of the longitudinal submodel. Non-respiratory SOFA (log SF
# carries the respiratory component). BMI ONLY for the pressure-derived marker:
# BMI is weight over height squared, so it carries height, which is what
# identifies log PFVC once age, sex and race are in; its chest-wall rationale
# applies to driving pressure and elastance, not to labs, oxygenation or
# vasopressors.
BASE_RHS  <- "np_sofa"
PRESSURE_MARKERS <- c("dp")
base_rhs_for <- function(y) if (y %in% PRESSURE_MARKERS) paste(BASE_RHS, "+ bmi") else BASE_RHS
# The severity arm (PBWPFVC_JM_ARMS): the mortality model's severity set, fixed at day
# 0. sev_sofa is non-respiratory SOFA less the marker's own component, so the
# marker's own day-0 value enters once (log_y0), not twice; day-0 log S/F is left
# out for the markers built on S/F or that drop the previous-day S/F (sf, osi, oi),
# as their own lag is.
own_sofa_component <- function(marker) { c_ <- unname(ANCHOR_DROP[marker]); if (length(c_) && !is.na(c_)) c_ else NA_character_ }
severity_rhs_for <- function(mk) c(if (mk$y %in% PRESSURE_MARKERS) "sev_sofa + bmi" else "sev_sofa",
                                   if (!identical(mk$own_lag, "l_log_sf")) "log_sf_0")

# =============================================================================
# 22f0. Shape check of the divergence (PBWPFVC_JM_SHAPE_ONLY=1)
# =============================================================================
# The pfvc form draws the size effect as a straight line in time, level + rate x
# day, while the average trajectory gets a 3-df spline. A straight line fits
# injury that accrues at the same pace every ventilated day; the markers need not
# behave that way (creatinine lags injury by a day or two, platelets bottom out
# and recover). This check refits the longitudinal submodel alone, by maximum
# likelihood and in minutes, on exactly the patients and covariates of each
# joint-model fit, twice: with the line, and with the size effect on the same
# day spline as the trajectory (log_pfvc_sd x ns(vent_day, 3)). Each is reported
# per SD of log PFVC on the log-marker scale:
#   gap     the marker difference on each day
#   change  the gap on each day minus the gap on the first day: the divergence
#   rate    the average divergence per day from the first day to the last (under
#           the line this IS the rate), and over the early and late segments
#           split at SHAPE_SPLIT_DAY: a lag shows as early < late, a plateau or
#           recovery as early > late
# with the likelihood-ratio test of the spline against the line (2 df). Death and
# extubation are not modelled here: the check reads the shape, and the joint model
# stays the estimate.
shape_check <- function(ld, rhs, random_spec, mk, adj_lab, counts, stamp) {
  rate_term <- "log_pfvc_sd:vent_day"
  stopifnot(rate_term %in% rhs)
  fit_ml <- function(rhs_terms) lme(as.formula(paste("log_y ~", paste(rhs_terms, collapse = " + "))),
                                    random = random_spec, data = ld, method = "ML",
                                    control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))
  fits <- list(linear = fit_ml(rhs),
               spline = fit_ml(replace(rhs, rhs == rate_term, "log_pfvc_sd:ns(vent_day, 3)")))
  # the same ns() call on the same rows as inside the formula, so the same knots
  day_basis <- ns(ld$vent_day, 3)
  days <- sort(unique(ld$vent_day)); first_day <- min(days); last_day <- max(days)
  stopifnot(first_day < SHAPE_SPLIT_DAY, SHAPE_SPLIT_DAY < last_day)
  # a coefficient by its components, whatever order R put them in
  coef_named <- function(b, comps) {
    hit <- names(b)[vapply(strsplit(names(b), ":"), setequal, logical(1), comps)]
    stopifnot(length(hit) == 1L); hit
  }
  lr   <- as.numeric(2 * (logLik(fits$spline) - logLik(fits$linear)))
  lr_df <- attr(logLik(fits$spline), "df") - attr(logLik(fits$linear), "df")
  imap_dfr(fits, function(f, shape) {
    b <- fixef(f); V <- as.matrix(vcov(f))
    gap_w <- function(day) {   # weights on b giving the gap on `day`
      w <- setNames(numeric(length(b)), names(b)); w["log_pfvc_sd"] <- 1
      if (shape == "linear") w[coef_named(b, c("log_pfvc_sd", "vent_day"))] <- day
      else {
        bk <- predict(day_basis, day)
        for (k in 1:3) w[coef_named(b, c("log_pfvc_sd", paste0("ns(vent_day, 3)", k)))] <- bk[k]
      }
      w
    }
    g_first <- gap_w(first_day); g_split <- gap_w(SHAPE_SPLIT_DAY); g_last <- gap_w(last_day)
    contrasts <- c(
      set_names(map(days, gap_w), paste0("gap|", days)),
      set_names(map(days, ~ gap_w(.x) - g_first), paste0("change|", days)),
      list("rate|all"   = (g_last - g_first) / (last_day - first_day),
           "rate|early" = (g_split - g_first) / (SHAPE_SPLIT_DAY - first_day),
           "rate|late"  = (g_last - g_split) / (last_day - SHAPE_SPLIT_DAY)))
    imap_dfr(contrasts, function(w, key) {
      parts <- strsplit(key, "|", fixed = TRUE)[[1]]
      est <- sum(w * b); se <- sqrt(as.numeric(t(w) %*% V %*% w))
      tibble(quantity = parts[1],
             day = if (parts[1] == "rate") NA_real_ else as.numeric(parts[2]),
             segment = if (parts[1] == "rate") parts[2] else NA_character_,
             estimate = est, se = se, lo = est - 1.96 * se, hi = est + 1.96 * se)
    }) %>% mutate(shape = shape, aic = AIC(f), .before = 1)
  }) %>%
    mutate(marker = mk$name, adjustment = adj_lab, .before = 1) %>%
    mutate(lr_spline_vs_linear = lr, lr_df = lr_df, p_nonlinear = pchisq(lr, lr_df, lower.tail = FALSE),
           first_day = first_day, split_day = SHAPE_SPLIT_DAY, last_day = last_day,
           n_patients = counts$n_patients, n_obs = counts$n_obs, cohort = config$cohort,
           horizon_days = JM_HORIZON, site = site_name)
}

# =============================================================================
# 22f0b. Placebo formulas (PBWPFVC_JM_PLACEBO_N > 0, with the shape check)
# =============================================================================
# Is the divergence GLI's, or does any index of the same demographics diverge as
# much? The unadjusted longitudinal model (the shape check's straight line, maximum
# likelihood, on exactly its rows) is refitted with log PFVC replaced by each of
# GLI's other indices (log PBW/PFVC and its four pieces) and by PLACEBO_N random
# weightings of the same inputs. The indices are built and scaled once on this run's
# whole panel (placebo_formulas() and placebo_references(), lib/biotrauma_grid.R), so
# each is SD 1 over the same patients as log_pfvc_sd; the gated and ungated runs
# each whiten over their own patients. Reported per index: the divergence (index x
# day) and level, |z| of the divergence, the index's correlation with age and log
# height, and for GLI's indices the percentile of |z| among the placebos. Stated
# before the data: if the divergence is an age x day gradient (the concern the
# platelet difference-in-differences raised), the placebos' |z| follows their age
# loading and GLI sits where its age loading puts it; if it is lung size, GLI's log
# PFVC stands above placebos of similar age loading. A fit that fails is reported as
# failed, never refitted. Runtime: one LME of seconds per index, PLACEBO_N + 6 per
# marker, run on PBWPFVC_CORES cores.
if (PLACEBO_N > 0L) {
  placebo_patients <- surv_all %>%
    transmute(hospitalization_id, age10, sex_category, race_category, height_cm, pfvc = pfvc_gli, pbw)
  placebo_build <- placebo_formulas(placebo_patients, PLACEBO_N)
  placebo_index_matrix <- cbind(placebo_references(placebo_patients), placebo_build$indices(placebo_patients))
  rownames(placebo_index_matrix) <- as.character(placebo_patients$hospitalization_id)
  message("Placebo formulas: ", ncol(placebo_index_matrix), " indices over ", nrow(placebo_patients), " patients")
}
placebo_check <- function(ld, rhs, random_spec, mk, counts, stamp) {
  size_terms <- c("log_pfvc_sd", "log_pfvc_sd:vent_day")
  stopifnot(all(size_terms %in% rhs))
  index_formula <- as.formula(paste("log_y ~", paste(c(setdiff(rhs, size_terms), "index_value", "index_value:vent_day"),
                                                    collapse = " + ")))
  row_indices <- placebo_index_matrix[as.character(ld$hospitalization_id), , drop = FALSE]
  first_row <- !duplicated(ld$hospitalization_id)
  patient_height <- surv_all$height_cm[match(ld$hospitalization_id[first_row], surv_all$hospitalization_id)]
  fit_index <- function(k) {
    d <- ld; d$index_value <- row_indices[, k]
    index_name <- colnames(row_indices)[k]
    loadings <- tibble(cor_age = cor(row_indices[first_row, k], ld$age10[first_row]),
                       cor_log_height = cor(row_indices[first_row, k], log(patient_height)))
    fit <- tryCatch(lme(index_formula, random = random_spec, data = d, method = "ML",
                        control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)),
                    error = function(e) e)
    if (inherits(fit, "error"))
      return(tibble(index = index_name, status = "failed", reason = conditionMessage(fit)) %>% bind_cols(loadings))
    b <- fixef(fit); V <- as.matrix(vcov(fit))
    rate <- names(b)[vapply(strsplit(names(b), ":"), setequal, logical(1), c("index_value", "vent_day"))]
    tibble(index = index_name, status = "ok", reason = NA_character_,
           level = b[["index_value"]], level_se = sqrt(V["index_value", "index_value"]),
           divergence = b[[rate]], divergence_se = sqrt(V[rate, rate])) %>% bind_cols(loadings)
  }
  results <- bind_rows(parallel::mclapply(seq_len(ncol(row_indices)), fit_index, mc.cores = N_CORES))
  stamp("placebo formulas: ", sum(results$status == "ok"), " of ", nrow(results), " fits ok")
  results %>%
    mutate(kind = if_else(grepl("^placebo_", index), "placebo", "reference"),
           abs_z = abs(divergence / divergence_se)) %>%
    mutate(abs_z_percentile = if_else(kind == "reference" & status == "ok",
                                      map_dbl(abs_z, ~ mean(abs_z[kind == "placebo" & status == "ok"] < .x)), NA_real_)) %>%
    mutate(marker = mk$name, adjustment = "unadjusted", n_patients = counts$n_patients, n_obs = counts$n_obs,
           cohort = config$cohort, vtpbw_gate = !UNGATED, dose_terms = HAS_DOSE, site = site_name, .before = 1)
}

# =============================================================================
# 22f1. The rows of one fit
# =============================================================================
# The longitudinal rows (ld) and survival rows (sd_) a marker's fit uses, after every
# entry step. It does not depend on the adjustment arm (age, sex and race are
# complete for every patient in the panel), so the severity-anchor centre below is
# read from the same patients the fits use. Each entry step is stamped (rows,
# patients) and goes to the manifest as n_rows_after_<step> and
# n_patients_after_<step>.
prepare_fit_data <- function(mk, stamp, severity = FALSE) {
  # --- cohort restriction (reference-volume stratum, ICU day 0, index SF band)
  if (nzchar(REF_STRATUM) || ICU_DAY0 || nzchar(SF_BAND) || TWOTERM_FORM) {
    n_cohort <- nrow(surv_all)
    surv_all <- restricted_patients(mk)
    long_all <- long_all %>% semi_join(surv_all, by = "hospitalization_id")
    stamp("restricted to ", nrow(surv_all), " of ", n_cohort, " patients",
          if (nzchar(REF_STRATUM)) paste0("; ", REF_STRATUM, ", age <= ", REF_STRATUM_MAX_AGE, ", every reference volume") else "",
          if (ICU_DAY0) "; on the cohort's support at ICU admission (icu_day0)" else "",
          if (nzchar(SF_BAND)) paste0("; index SF in [", sf_band_limits[1], ", ", sf_band_limits[2], ")") else "",
          if (TWOTERM_FORM) paste0("; ages the candidate's equation covers (", TWOTERM_FORMS[[MOD_FORM]], " finite)") else "")
  }
  entry_steps <- tibble(.rows = 1L)
  note_step <- function(d, step, what) {
    entry_steps[[paste0("n_rows_after_", step)]]     <<- nrow(d)
    entry_steps[[paste0("n_patients_after_", step)]] <<- n_distinct(d$hospitalization_id)
    stamp(sprintf("entry, %s: %d rows, %d patients", what, nrow(d), n_distinct(d$hospitalization_id)))
    d
  }
  ld <- long_all %>% note_step("start", "panel rows in the horizon") %>%
    filter(period >= 1L) %>%                                  # day 0 is never a trajectory row (21 starts each trajectory after its baseline)
    note_step("day1", "days 1 on")
  ld <- ld %>%
    filter(!is.na(.data[[mk$y]]),
           if (isTRUE(mk$positive)) .data[[mk$y]] > 0 else TRUE) %>%   # the dose part: pressor days only
    note_step("marker", "marker observed")
  # The previous-day covariates are required even when PBWPFVC_JM_NO_LAGS=1 drops
  # them from the model, so the sensitivity fit has the main fit's rows and differs
  # only in its terms.
  ld <- ld %>%
    filter(if (DOSE_ROWS) !is.na(l_vtpfvc) else TRUE, !is.na(l_sf), !is.na(l_pressor)) %>%
    note_step("lags", "previous-day covariates observed")
  ld <- ld %>%
    mutate(log_y = if (isTRUE(mk$binary)) as.numeric(.data[[mk$y]] > 0)
                   else if (!is.null(mk$model)) .data[[mk$y]]   # Tweedie dose or ordinal score, on its own scale
                   else log(.data[[mk$y]] + mk$offset),
           l_log_sf = log(l_sf)) %>%
    inner_join(surv_all %>% select(hospitalization_id, np_sofa, bmi, age10, sex_category,
                                   race_category, vtpfvc_pt_mean, vtpbw_idx,
                                   ldisc_c, log_pbw, log_pfvc, log_pfvc_sd, ldisc_sd, log_pfvc25_sd, ldisc25_sd, vtpfvc_c, vtpfvc_idx,
                                   ldisc_tlc_sd, ldisc_va_sd, ldisc_lambda_sd, agecomp_sd, lpbw_sd, all_of(CHANNELS), all_of(mk$y0),
                                   any_of(c("sf_0", "height_cm", ANCHOR_POOL))),   # any_of: the sf marker's y0 is sf_0 already
               by = "hospitalization_id") %>%
    # the severity arm's covariates: day-0 log S/F, and non-respiratory SOFA less the
    # marker's own component (none for markers with no SOFA component of their own)
    mutate(log_sf_0 = log(sf_0),
           sev_sofa = np_sofa - (if (is.na(own_sofa_component(mk$name))) 0 else .data[[own_sofa_component(mk$name)]])) %>%
    filter(!is.na(np_sofa),
           if (DOSE_ROWS) !is.na(vtpbw_idx) else TRUE,
           if (DOSE_ROWS) !is.na(l_vtpbw_within) else TRUE,
           if (mk$y %in% PRESSURE_MARKERS) !is.na(bmi) else TRUE) %>%
    note_step("covariates", "SOFA, dose terms and (pressure markers) BMI observed")
  # the severity arm needs the marker's own day-0 SOFA component (to take it out of
  # non-respiratory SOFA) and the day-0 S/F; the other arms keep their rows
  if (severity) ld <- ld %>% filter(is.finite(sev_sofa), is.finite(log_sf_0)) %>%
    note_step("severity", paste0("day-0 S/F and ", if (is.na(own_sofa_component(mk$name))) "SOFA" else
                                   own_sofa_component(mk$name), " observed (severity arm)"))
  # severity standardisation (PBWPFVC_JM_SEV_CENTER, lib/biotrauma_grid.R): the marker's
  # own anchor, centred at the ventilated cohort's mean, so the size divergence
  # (log_pfvc_sd:vent_day, or ldisc_sd:vent_day in the disc_level form) is the rate at
  # the ventilated severity
  sev_center <- sev_center_for(mk$name)
  if (!is.na(sev_center)) {
    if (!(LAMBDA_FORM || MOD_FORM %in% c("pfvc", "disc_level", "pfvc25", "disc25_level", names(REFVOL_FORMS))))
      stop("PBWPFVC_JM_SEV_CENTER is written for the pfvc, disc_level, age-25 and reference-volume forms")
    ld <- ld %>%
      inner_join(tibble(hospitalization_id = surv_all$hospitalization_id,
                        sev_anchor_c = anchor_of(surv_all, mk$name) - sev_center), by = "hospitalization_id") %>%
      filter(!is.na(sev_anchor_c)) %>%
      note_step("anchor", "severity anchor observed")
  }
  # centred age for the dose x age interaction: uncentred, the interaction and the
  # dose main effect are collinear (age10 has a large mean relative to its spread)
  age_med <- median(ld %>% distinct(hospitalization_id, age10) %>% pull(age10))
  ld <- ld %>% mutate(age10_c = age10 - age_med)
  # the baseline is the day-0 value (joint_model/panel.R); without one the patient leaves
  if (!is.null(mk$y0)) ld <- ld %>% filter(!is.na(.data[[mk$y0]])) %>%
    mutate(log_y0 = if (isTRUE(mk$binary)) as.numeric(.data[[mk$y0]] > 0) else
                    if (identical(mk$model, "ordinal")) .data[[mk$y0]] else
                    if (isTRUE(mk$positive) || isTRUE(mk$zero_baseline)) if_else(.data[[mk$y0]] > 0, log(pmax(.data[[mk$y0]], 1e-12)), 0) else
                    log(.data[[mk$y0]] + mk$offset)) %>%
    note_step("baseline", "day-0 baseline value observed")
  if (isTRUE(mk$positive) || isTRUE(mk$zero_baseline)) {
    if (BASELINE_FORM == "offset") stop("marker ", mk$name, ": the offset baseline form needs a positive day-0 value, ",
                                        "and the dose part's baseline is zero for patients who start later; use PBWPFVC_JM_BASELINE=free")
    ld <- ld %>% mutate(on_y0 = as.numeric(.data[[mk$y0]] > 0))
  }
  # offset form: JMbayes2 rejects offset() terms, so the fixed unit coefficient is
  # applied by hand -- the response becomes log(y_t / y_0), the log percent change.
  if (!is.null(mk$y0) && BASELINE_FORM == "offset") ld <- ld %>% mutate(log_y = log_y - log_y0)
  # Entry: two or more post-baseline values, except that a patient who starts renal
  # replacement in the window enters the creatinine model with one (PBWPFVC_JM_RRT_EVENT=1).
  # RRT is started because creatinine is rising, so a two-value rule would drop most
  # of the patients whose competing event the model is meant to see. ESRD patients
  # are unaffected: they have no baseline creatinine, so no trajectory at all.
  one_value_ids <- if (entry_rule_for(mk) == "rrt_one_value")
    surv_all$hospitalization_id[!is.na(surv_all$rrt_day) & surv_all$rrt_day >= 0 & surv_all$rrt_day <= JM_HORIZON] else character(0)
  n_per <- ld %>% count(hospitalization_id) %>%
    filter(n >= 2L | (n >= 1L & hospitalization_id %in% one_value_ids))
  if (length(one_value_ids))
    stamp(sum(n_per$n == 1L), " patients enter with one creatinine value because RRT starts in the window")
  ld <- ld %>% filter(hospitalization_id %in% n_per$hospitalization_id) %>%
    note_step("min_values", "two or more values (one if RRT starts in the window)")

  # --- survival rows for those patients (the hazard's covariates: see HAZARD_SPEC)
  sd_ <- surv_all %>%
    filter(hospitalization_id %in% ld$hospitalization_id) %>%
    filter(if (DOSE_ROWS) !is.na(vtpbw_idx) else TRUE, !is.na(log_pfvc), !is.na(sf_0), !is.na(bmi), !is.na(ch_height),
           if (MOD_FORM == "vtpfvc") is.finite(vtpfvc_idx) else TRUE) %>%   # the hazard keeps BMI (paper's set)
    mutate(log_sf_0 = log(sf_0))
  if (HAS_DOSE) ld <- ld %>% mutate(vtpbw_c = vtpbw_idx - median(vtpbw_idx, na.rm = TRUE))
  ld <- ld %>% filter(hospitalization_id %in% sd_$hospitalization_id) %>%
    note_step("hazard", "complete hazard covariates")
  # RRT as a third cause (creatinine only; see joint_model/panel.R). Swapping the
  # event columns is the whole change: crisk_setup builds a stratum per level and
  # the Cox formula already interacts every covariate with strata, so the third
  # cause gets its own coefficients and its own association parameter.
  use_rrt <- RRT_EVENT && mk$name == "creatinine" && "event_factor_rrt" %in% names(sd_)
  if (RRT_EVENT && mk$name != "creatinine")
    stamp("NOTE: PBWPFVC_JM_RRT_EVENT ignored for ", mk$name,
          " (RRT ends the creatinine trajectory, not this one)")
  if (RRT_EVENT && mk$name == "creatinine" && !"event_factor_rrt" %in% names(sd_))
    stop("this panel predates the RRT competing event: rebuild it with the current joint_model/panel.R")
  if (use_rrt) sd_ <- sd_ %>% mutate(event = event_rrt, event_time = event_time_rrt, event_factor = event_factor_rrt)
  # Delayed entry: a patient is at risk in the survival submodel from their first
  # trajectory day in THIS fit (the first row kept above), not from t0, so
  # the hazard is never fitted over days on which the model holds no value of the
  # marker for them. A patient whose event comes at or before that day has no
  # time at risk and leaves the fit.
  entry <- ld %>% group_by(hospitalization_id) %>% summarise(entry_day = min(vent_day), .groups = "drop")
  sd_ <- sd_ %>% select(-any_of("entry_day")) %>% inner_join(entry, by = "hospitalization_id")
  n_no_time_at_risk <- sum(sd_$event_time <= sd_$entry_day)
  sd_ <- sd_ %>% filter(event_time > entry_day)
  ld <- ld %>% filter(hospitalization_id %in% sd_$hospitalization_id) %>%
    note_step("entry_time", "event after the first trajectory day")
  stamp(n_no_time_at_risk, " patients left out: event at or before their first trajectory day")
  lv <- sort(unique(ld$hospitalization_id))
  ld$id  <- factor(ld$hospitalization_id,  levels = lv)
  sd_$id <- factor(sd_$hospitalization_id, levels = lv)
  sd_ <- sd_ %>% arrange(id)
  # Day 0 as an outcome (BASELINE_FORM outcome): one row per patient at the time the
  # day-0 value was observed. It is added after the entry rules, so the patients are
  # those of the free form and the hazard still starts at the first later row. The
  # dose change since the index is 0 there; the dose part (positive markers) has a
  # day-0 row only when a vasopressor ran that day.
  if (DAY0_OUTCOME) {
    if (is.null(mk$y0) || !is.null(mk$model)) stop("marker ", mk$name, ": the outcome baseline form is not written for it; set PBWPFVC_JM_BASELINE=free")
    first_row <- ld %>% group_by(id) %>% slice_min(vent_day, n = 1, with_ties = FALSE) %>% ungroup()
    day0_rows <- first_row %>%
      filter(if (isTRUE(mk$positive)) on_y0 == 1 else TRUE) %>%
      select(-any_of(c("period", "vent_day"))) %>%
      left_join(surv_all %>% transmute(hospitalization_id, period = .data[[paste0(mk$y0, "_day")]]), by = "hospitalization_id") %>%
      mutate(vent_day = period * STEP, log_y = log_y0, l_vtpbw_within = 0)
    ld <- bind_rows(ld, day0_rows) %>% arrange(id, vent_day) %>% note_step("day0", "day-0 values added as outcome rows")
  }
  list(ld = ld, sd_ = sd_, entry_steps = entry_steps, sev_center = sev_center, use_rrt = use_rrt)
}

# The ventilated cohort's mean anchor per marker, among the patients that marker's
# fit uses (the distinct patients of its rows after every entry step, under this
# run's restrictions): the centre the control's severity-modified divergence is read
# at (PBWPFVC_JM_SEV_CENTER, lib/biotrauma_grid.R). The former 29_run_figure4.R passed it on. A
# restricted run (for example PBWPFVC_JM_ICU_DAY0=1) writes its own file, tagged
# like its fit tables.
if (config$cohort == "imv" && !SHAPE_ONLY) {
  anchor_mean <- map_dfr(markers, function(mk) {
    fit_data <- prepare_fit_data(mk, function(...) message("  [anchor] ", mk$name, ": ", paste0(...)))
    fitted_patients <- surv_all %>% filter(hospitalization_id %in% fit_data$sd_$hospitalization_id)
    anchor_values <- anchor_of(fitted_patients, mk$name)
    anchor_values <- anchor_values[!is.na(anchor_values)]
    if (length(anchor_values) < MIN_ANCHOR_PATIENTS) return(NULL)
    tibble(marker = mk$name, anchor_mean = mean(anchor_values), anchor_sd = sd(anchor_values),
           n_patients = length(anchor_values), anchor = anchor_label(mk$name))
  }) %>% mutate(restriction = if (nzchar(restrict_tag)) sub("_$", "", restrict_tag) else "none",
                cohort = config$cohort, site = site_name)
  mean_path <- file.path(final_dir, paste0("jm_severity_anchor_mean_", restrict_tag, h_suffix, "_", site_name, ".csv"))
  if (nrow(anchor_mean)) {
    written_now <- anchor_mean$marker   # outside filter(): the file has an anchor_mean column
    if (file.exists(mean_path))
      anchor_mean <- bind_as_text(read_csv(mean_path, show_col_types = FALSE) %>% filter(!marker %in% written_now), anchor_mean)
    write_csv(anchor_mean, mean_path)
    message("Ventilated mean anchor among each marker's fitted patients -> ", basename(mean_path))
    print(as.data.frame(anchor_mean %>% filter(marker %in% written_now) %>% select(marker, anchor, anchor_mean, n_patients)),
          row.names = FALSE)
  }
}
if (identical(Sys.getenv("PBWPFVC_JM_ANCHOR_ONLY", "0"), "1")) {
  message("PBWPFVC_JM_ANCHOR_ONLY=1: anchor tables written, no fits run")
  quit(save = "no", status = 0)
}

# =============================================================================
# 22f. One fit
# =============================================================================
fit_one <- function(mk, model = "main", arm = "adjusted") {
  model <- match.arg(model)
  adj_lab <- adj_label(arm)
  adjusted <- identical(adj_lab, "adjusted")
  severity <- adj_lab %in% names(SEVERITY_ARM_DEMO)
  tag <- paste(mk$name, model, adj_lab, sep = "_")
  stamp <- function(...) message(sprintf("  [%s] %s: %s", format(Sys.time(), "%H:%M:%S"), tag, paste0(...)))
  stamp("start")
  # the RRT variant is a different survival model, so it must not share a cache
  # entry (or a bundle) with the two-cause fit of the same marker
  rrt_sfx <- if (RRT_EVENT && mk$name == "creatinine") "_rrtcause" else ""
  bundle_file <- file.path(output_dir, paste0("jm_fit_", tag, "_", BASELINE_FORM,
                                              if (MOD_FORM != "disc") paste0("_", MOD_FORM) else "",
                                              if (DEMO_TREND) "_demotrend" else "",
                                              rrt_sfx, restrict_sfx_for(mk$name), "_", h_suffix, ".rds"))
  rf <- result_file(mk$name, model, adj_lab)
  # a saved fit is kept: it is refitted only when its files are missing (or with
  # PBWPFVC_JM_FRESH=1)
  # A saved fit whose lung-size terms failed the gate, and that was not already run
  # with the longer chains, is refitted with them (start_long): the one exception.
  start_long <- FALSE
  if (!USE_FRESH && !SHAPE_ONLY && !LME_ONLY && file.exists(rf) && file.exists(bundle_file)) {
    r <- readRDS(rf)
    saved_conv <- if (!is.null(r$estimates) && r$status %in% c("converged", "rhat_fail"))
      fit_convergence(r$estimates, MOD_FORM, by = character()) else NULL
    start_long <- RETRY_FACTOR > 1L && !is.null(saved_conv) && !isTRUE(saved_conv$size_gate) &&
      (is.null(r$n_iter) || r$n_iter < N_ITER * RETRY_FACTOR)
    if (!start_long) {
      stamp("saved fit kept: ", basename(rf), " (", r$n_iter, "/", r$n_burnin,
            " iterations; delete its jm_result_ and jm_fit_ files to refit)")
      return(r)
    }
    stamp(sprintf("saved fit failed the lung-size gate (R-hat %.2f, %s iterations): refitting with chains %dx longer",
                  saved_conv$size_terms_rhat, r$n_iter, RETRY_FACTOR))
  }
  fit_data <- prepare_fit_data(mk, stamp, severity)
  ld <- fit_data$ld; sd_ <- fit_data$sd_; entry_steps <- fit_data$entry_steps
  if (severity) stamp("severity arm: non-respiratory SOFA less ",
                      if (is.na(own_sofa_component(mk$name))) "nothing (no SOFA component is this marker's)" else own_sofa_component(mk$name),
                      ", day-0 log S/F", if (identical(mk$own_lag, "l_log_sf")) " left out (the marker's own)" else "",
                      "; no previous-day terms")
  sev_center <- fit_data$sev_center; use_rrt <- fit_data$use_rrt
  # the covariates' own slopes (outcome form): each fixed covariate of the model, and the
  # index VT/PBW, standardised over patients, times day. Coded as numbers so a factor's
  # slopes do not repeat the time spline's own linear part.
  trend_terms <- character(0)
  if (DAY0_OUTCOME) {
    demo <- SEVERITY_ARM_DEMO[[adj_lab]]
    pts <- ld %>% distinct(id, .keep_all = TRUE)
    Z <- model.matrix(as.formula(paste("~", paste(c(severity_rhs_for(mk), if (nzchar(demo)) demo, if (HAS_DOSE) "vtpbw_idx"), collapse = " + "))), pts)[, -1, drop = FALSE]
    Z <- Z[, apply(Z, 2, sd) > 0, drop = FALSE]
    Z <- scale(Z); colnames(Z) <- paste0("tr_", make.names(colnames(Z), unique = TRUE))
    colnames(Z) <- gsub("\\.+", "_", colnames(Z))
    ld[colnames(Z)] <- as.data.frame(Z)[match(ld$id, pts$id), , drop = FALSE]
    trend_terms <- paste0(colnames(Z), ":vent_day")
  }
  lv <- levels(ld$id)
  if (isTRUE(mk$positive) || isTRUE(mk$zero_baseline)) {
    on0 <- ld %>% distinct(hospitalization_id, on_y0)
    stamp(sum(on0$on_y0 == 1), " of ", nrow(on0), " dose-part patients on a pressor at day 0",
          if (n_distinct(on0$on_y0) == 1) "; the day-0 on/off term is constant and is left out of the model" else "")
  }
  n_pts <- length(lv); n_deaths <- sum(sd_$event == 1L); n_extub <- sum(sd_$event == 2L)
  n_rrt <- if (use_rrt) sum(sd_$event == 3L) else NA_integer_
  stamp(nrow(ld), " rows, ", n_pts, " patients, ", n_deaths, " deaths, ", n_extub, " extubations",
        if (use_rrt) paste0(", ", n_rrt, " RRT starts (third competing cause; death here means death before dialysis)") else "")
  counts <- tibble(marker = mk$name, model = model, adjustment = adj_lab,
                   n_obs = nrow(ld), n_patients = n_pts, n_deaths = n_deaths, n_extubations = n_extub,
                   n_rrt = n_rrt, rrt_competing = use_rrt)
  if (n_pts < MIN_PATIENTS || n_deaths < MIN_DEATHS) {
    stamp("skipped: too few patients or deaths")
    return(list(status = "skipped", reason = "too few patients or deaths", counts = counts,
                entry_steps = entry_steps))
  }

  # --- every modelled column must be finite; name the offender instead of letting
  #     nlme fail with "NA/NaN/Inf in foreign function call"
  num_cols <- intersect(c("log_y", "log_y0", "on_y0", if (HAS_DOSE) c("l_vtpbw_within", "vtpbw_idx"), "ldisc_c",
                          "log_pbw", "log_pfvc", "log_pfvc_sd", "ldisc_sd", "log_pfvc25_sd", "ldisc25_sd",
                          if (MOD_FORM %in% names(REFVOL_FORMS) || LAMBDA_FORM || TWOTERM_FORM || MOD_FORM == "agedose") SIZE_EXPOSURE,
                          if (TWOTERM_FORM) "lpbw_sd", CHANNELS, CUM_TERM,
                          if (MOD_FORM == "vtpfvc") "vtpfvc_c",
                          if (!severity) c("l_log_sf", "l_pressor"), "np_sofa", "sev_anchor_c", if (mk$y %in% PRESSURE_MARKERS) "bmi",
                          if (severity) c("sev_sofa", "log_sf_0"), if (adj_lab == "severity_height") "height_cm",
                          "age10"), names(ld))
  n_bad <- vapply(num_cols, function(v) sum(!is.finite(ld[[v]])), integer(1))
  if (any(n_bad > 0))
    stop("non-finite values in the longitudinal design: ",
         paste(sprintf("%s (%d rows)", names(n_bad)[n_bad > 0], n_bad[n_bad > 0]), collapse = ", "),
         ". Check the marker's non-positive values and the baseline covariates in joint_model/panel.R.")
  s_bad <- vapply(c(if (HAS_DOSE) "vtpbw_idx", "log_pfvc", "np_sofa", "log_sf_0", "bmi", "age10", "entry_day", "event_time", CHANNELS,
                    if (MOD_FORM == "vtpfvc") "vtpfvc_idx"),
                  function(v) sum(!is.finite(sd_[[v]])), integer(1))
  if (any(s_bad > 0))
    stop("non-finite values in the survival design: ",
         paste(sprintf("%s (%d rows)", names(s_bad)[s_bad > 0], s_bad[s_bad > 0]), collapse = ", "))

  # --- longitudinal submodel
  # previous-day log SF and pressor flag, less the marker's own lag; none in the
  # PBWPFVC_JM_NO_LAGS sensitivity
  lag_terms <- if (NO_LAGS || severity) character(0) else setdiff(c("l_log_sf", "l_pressor"), mk$own_lag)
  # The clinician's dose in every form: l_vtpbw_within = yesterday's VT/PBW minus the
  # index VT/PBW (the dose change, identified within patient) and vtpbw_idx = the
  # index VT/PBW (the between-patient dose level). Both are fixed by the index and
  # the days before the row, never by later days.
  # disc form: PFVC as an effect modifier of the clinician's dose; the slope of
  # l_vtpbw_within is modified by centred log PBW/PFVC discordance (and, adjusted,
  # by linear age).
  mod_terms <- if (LAMBDA_FORM) c(if (HAS_DOSE) "l_vtpbw_within", "ldisc_lambda_sd", "ldisc_lambda_sd:vent_day") else
    if (TWOTERM_FORM) c(if (HAS_DOSE) "l_vtpbw_within", size_terms_for(MOD_FORM)) else switch(MOD_FORM,
    # the age modification of the dose slope is LINEAR in age: a 4-df spline
    # interaction is four weakly identified parameters that fail the R-hat gate
    # even on synthetic data; the age main effect keeps its spline
    disc       = c("l_vtpbw_within * ldisc_c", if (adjusted) "l_vtpbw_within:age10_c"),
    saturated  = c("l_vtpbw_within * (log_pbw + log_pfvc)", if (adjusted) "l_vtpbw_within:age10_c"),
    none       = "l_vtpbw_within",
    pfvc       = c(if (HAS_DOSE) "l_vtpbw_within", "log_pfvc_sd", "log_pfvc_sd:vent_day"),
    # The vulnerability form. The pfvc rate asks whether smaller lungs deteriorate
    # faster during ventilation; it does not ask whether they are harmed more BY
    # the volume delivered, which is what "more vulnerable to injury" claims. That
    # is an effect modification, so the dose (the index VT/PBW, centred)
    # multiplies both the size term and its divergence. The three-way term
    # log_pfvc_sd:vtpbw_c:vent_day IS the vulnerability parameter: divergence per
    # day per SD of lung size, per extra mL/kg delivered.
    pfvc_dose  = c("l_vtpbw_within", "log_pfvc_sd", "log_pfvc_sd:vent_day",
                   "vtpbw_c:vent_day", "log_pfvc_sd:vtpbw_c", "log_pfvc_sd:vtpbw_c:vent_day"),
    disc_level = c(if (HAS_DOSE) "l_vtpbw_within", "ldisc_sd", "ldisc_sd:vent_day"),
    pfvc25       = c(if (HAS_DOSE) "l_vtpbw_within", "log_pfvc25_sd", "log_pfvc25_sd:vent_day"),
    disc25_level = c(if (HAS_DOSE) "l_vtpbw_within", "ldisc25_sd", "ldisc25_sd:vent_day"),
    disc_tlc     = c(if (HAS_DOSE) "l_vtpbw_within", "ldisc_tlc_sd", "ldisc_tlc_sd:vent_day"),
    disc_va      = c(if (HAS_DOSE) "l_vtpbw_within", "ldisc_va_sd", "ldisc_va_sd:vent_day"),
    # the index VT/PBW's main effect is vtpbw_idx (in every dose model, below)
    agedose      = c("l_vtpbw_within", "ldisc25_sd", "ldisc25_sd:vent_day", "agecomp_sd", "agecomp_sd:vent_day",
                     "vtpbw_c:vent_day", "ldisc25_sd:vtpbw_c", "ldisc25_sd:vtpbw_c:vent_day",
                     "agecomp_sd:vtpbw_c", "agecomp_sd:vtpbw_c:vent_day"),
    vtpfvc     = c("l_vtpbw_within", "vtpfvc_c", "vtpfvc_c:vent_day"),
    channels   = c(if (HAS_DOSE) "l_vtpbw_within", CHANNELS, paste0(CHANNELS, ":vent_day")))
  # time: a 3-df natural spline in day on the daily grid (figure 4); linear on the
  # 6h grid, whose 48 hours are too short for a spline, and for the binary on/off
  # marker, whose spline did not mix at MIMIC (R-hat 4-8)
  time_term <- time_term_for(mk)
  # the severity terms: the anchor's own level and trend, and its modification of the
  # size level and of the divergence (the three-way term is the test)
  sev_terms <- if (!is.na(sev_center)) c("sev_anchor_c", "sev_anchor_c:vent_day",
                                         paste0(SIZE_EXPOSURE, ":sev_anchor_c"), paste0(SIZE_EXPOSURE, ":vent_day:sev_anchor_c"))
  if (!is.na(sev_center))
    stamp(sprintf("severity-standardised: anchor (%s) centred at the ventilated mean %.2f; this cohort's mean %.2f",
                  anchor_label(mk$name), sev_center, mean(distinct(ld, hospitalization_id, sev_anchor_c)$sev_anchor_c) + sev_center))
  rhs <- c(time_term, mod_terms, sev_terms, if (HAS_DOSE) "vtpbw_idx", CUM_TERM,
           if (!is.null(mk$y0) && BASELINE_FORM == "free") "log_y0",
           if ((isTRUE(mk$positive) || isTRUE(mk$zero_baseline)) && n_distinct(ld$on_y0) > 1) "on_y0",
           lag_terms, if (severity) c(severity_rhs_for(mk), if (nzchar(SEVERITY_ARM_DEMO[[adj_lab]])) SEVERITY_ARM_DEMO[[adj_lab]]) else base_rhs_for(mk$y),
           if (adjusted && MOD_FORM != "channels") DEMO_RHS,
           if (adjusted && DEMO_TREND) DEMO_TREND_RHS, trend_terms)
  lme_formula <- as.formula(paste("log_y ~", paste(rhs, collapse = " + ")))
  stamp("longitudinal: ", deparse1(lme_formula))
  random_spec <- switch(mk$random,
    pddiag       = list(id = nlme::pdDiag(~ vent_day)),
    intercept    = ~ 1 | id,
    unstructured = ~ vent_day | id)
  if (mk$random == "intercept" && ASSOC_FORM == "value_slope")
    stop("marker ", mk$y, " has a random intercept only on this grid; the slope association needs a random slope. ",
         "Use PBWPFVC_JM_ASSOC=value.")
  if (SHAPE_ONLY) {
    if (isTRUE(mk$binary)) return(list(status = "skipped", reason = "the shape check is for continuous markers",
                                       counts = counts, entry_steps = entry_steps))
    shape <- shape_check(ld, rhs, random_spec, mk, adj_lab, counts, stamp)
    stamp("shape check done")
    placebo <- if (PLACEBO_N > 0L && adj_lab == "unadjusted") placebo_check(ld, rhs, random_spec, mk, counts, stamp) else NULL
    return(list(status = "shape", reason = NA_character_, counts = counts, entry_steps = entry_steps,
                lme_formula = deparse1(lme_formula), shape = shape, placebo = placebo))
  }
  if (!is.null(mk$model) && !LME_ONLY)
    stop("marker ", mk$name, " is fitted only as a longitudinal model: set PBWPFVC_JM_LME_ONLY=1")
  if (identical(mk$model, "tweedie")) {
    lme_fit <- glmmTMB::glmmTMB(update(lme_formula, . ~ . + (1 | id)), data = ld, family = glmmTMB::tweedie(link = "log"))
    if (!isTRUE(lme_fit$sdr$pdHess)) stop("marker ", mk$name, ": the Tweedie model's Hessian is not positive definite")
    stamp("Tweedie mixed model converged")
  } else if (identical(mk$model, "ordinal")) {
    ld <- ld %>% mutate(log_y = factor(log_y, levels = 0:3, ordered = TRUE))
    lme_fit <- ordinal::clmm(update(lme_formula, . ~ . + (1 | id)), data = ld, link = "logit")
    if (anyNA(summary(lme_fit)$coefficients[, 2]))
      stop("marker ", mk$name, ": the cumulative-logit model's Hessian is singular (no standard errors)")
    stamp("cumulative-logit mixed model converged")
  } else if (isTRUE(mk$binary)) {
    # logistic mixed model, independent intercept and slope variances (the || form)
    # Student-t penalty on the fixed effects, and a wide coefficient ceiling:
    # pressor status is persistent within patient, so the baseline-status term is
    # large; on the synthetic site it is near-deterministic (0.2% of patients off a
    # pressor at the index are on one later) and the coefficient reaches 30, which
    # is a property of the synthetic data, not of the model. A coefficient near the
    # ceiling on real data means separation and is reported as such.
    lme_fit <- GLMMadaptive::mixed_model(fixed = lme_formula, random = ~ vent_day || id, data = ld,
                                         family = binomial(), penalized = TRUE,
                                         control = list(max_coef_value = 100))
    big <- GLMMadaptive::fixef(lme_fit)[abs(GLMMadaptive::fixef(lme_fit)) > SEPARATION_COEF]
    if (length(big)) stamp("WARNING: logistic coefficients beyond ", SEPARATION_COEF, " (near separation): ",
                           paste(sprintf("%s %.1f", names(big), big), collapse = ", "))
    stamp("logistic mixed model converged")
  } else {
    lme_fit <- lme(lme_formula, random = random_spec, data = ld,
                   control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))
    stamp("LME converged")
  }
  # PBWPFVC_JM_LME_ONLY: the longitudinal submodel's own estimates, in the estimates
  # table's columns (sd is the standard error; no R-hat), and no joint model
  if (LME_ONLY) {
    coef_table <- if (identical(mk$model, "tweedie")) summary(lme_fit)$coefficients$cond
                  else if (identical(mk$model, "ordinal")) summary(lme_fit)$coefficients
                  else if (isTRUE(mk$binary)) summary(lme_fit)$coef_table else summary(lme_fit)$tTable
    est <- tibble(block = "longitudinal", term = rownames(coef_table),
                  estimate = unname(coef_table[, 1]), sd = unname(coef_table[, 2])) %>%
      mutate(lo = estimate - 1.96 * sd, hi = estimate + 1.96 * sd, rhat = NA_real_) %>%
      bind_cols(counts[rep(1L, nrow(.)), ]) %>%
      mutate(baseline_form = BASELINE_FORM, horizon_days = JM_HORIZON, site = site_name)
    return(list(status = "lme_only", reason = NA_character_, counts = counts, entry_steps = entry_steps,
                estimates = est, lme_formula = deparse1(lme_formula),
                entry_rule = entry_rule_for(mk), model_spec = model_spec_for(mk), sf_band_rule = SF_BAND_RULE))
  }

  # --- survival submodel: cause-specific stratified Cox (death vs extubation),
  #     covariates standardised within the fit's patients so the sampler's steps
  #     are on one scale (raw BMI had a coefficient near 0.01)
  zscore <- function(x) (x - mean(x)) / sd(x)
  sd_ <- sd_ %>% mutate(np_sofa_z = zscore(np_sofa), log_sf_0_z = zscore(log_sf_0), bmi_z = zscore(bmi),
                        age10_z = zscore(age10))
  surv_cr <- crisk_setup(as.data.frame(sd_), statusVar = "event_factor", censLevel = "censored")
  surv_cr$id <- factor(surv_cr$id, levels = lv)
  # Baseline covariates of the hazard. The SF model drops log_sf_0: it is that
  # marker's own baseline, collinear with value(log_y) on day 1 (the same
  # own-lag rule as the longitudinal submodel).
  cox_rhs <- paste(c("np_sofa_z", if (mk$y != "sf") "log_sf_0_z", "bmi_z", DEMO_RHS_HAZARD()), collapse = " + ")
  # counting-process form: at risk from the patient's first trajectory day (delayed entry)
  cox_formula <- as.formula(paste0("Surv(entry_day, event_time, status2) ~ (", cox_rhs, "):strata(strata)"))
  stamp("hazard: ", deparse1(cox_formula))
  cox_cr <- coxph(cox_formula, data = surv_cr, x = TRUE)
  stamp("Cox converged")

  # --- joint model: the current value (value_slope adds the slope) on each cause-specific hazard
  ff <- if (ASSOC_FORM == "value_slope") list(log_y = ~ value(log_y):strata + slope(log_y):strata)
        else list(log_y = ~ value(log_y):strata)
  # JMbayes2 runs the chains in C++ with no per-iteration hook, so progress has
  # to be inferred. A short single-chain pilot times the iterations and gives an
  # expected finish; a heartbeat (a detached shell loop) then prints the elapsed
  # time every HEARTBEAT_SEC while the real run is silent. PBWPFVC_JM_PILOT=0
  # skips the pilot.
  fit_jm <- function(n_iter, n_burnin, n_chains, cores, n_thin = N_THIN)
    jm(cox_cr, lme_fit, time_var = "vent_day", data_Surv = surv_cr, id_var = "id",
       functional_forms = ff, n_iter = n_iter, n_burnin = n_burnin, n_thin = n_thin,
       n_chains = n_chains, cores = cores, control = list(MALA = USE_MALA))
  sec_per_iter <- NA_real_
  if (USE_PILOT) {
    t_pilot <- Sys.time()
    invisible(fit_jm(PILOT_ITER, 100L, 1L, 1L))
    sec_per_iter <- as.numeric(difftime(Sys.time(), t_pilot, units = "secs")) / PILOT_ITER
    stamp(sprintf("pilot: %.3f s per iteration on one chain", sec_per_iter))
  }
  # One run of the chains, and the estimates read from it. `mult` lengthens the
  # iterations, burn-in and thinning together (the retry below), so a longer run keeps
  # the same number of stored draws.
  run_chains <- function(mult) {
    n_iter <- N_ITER * mult; n_burnin <- N_BURNIN * mult; n_thin <- N_THIN * mult
    eta_txt <- ""
    if (is.finite(sec_per_iter)) {
      # chains run in parallel across JM_CORES; parallel chains slow each other a little
      est_sec <- sec_per_iter * n_iter * ceiling(N_CHAINS / JM_CORES) * 1.15
      eta_txt <- sprintf("expected %.1f min, finish about %s", est_sec / 60, format(Sys.time() + est_sec, "%H:%M"))
      stamp(eta_txt)
    }
    t_jm <- Sys.time()
    stamp(sprintf("MCMC running: %d iterations (burn-in %d, thin %d) x %d chains on %d cores (silent; heartbeat every %ds)",
                  n_iter, n_burnin, n_thin, N_CHAINS, JM_CORES, HEARTBEAT_SEC))
    hb <- start_heartbeat(tag, t_jm, eta_txt)
    jm_fit <- tryCatch(fit_jm(n_iter, n_burnin, N_CHAINS, JM_CORES, n_thin), finally = stop_heartbeat(hb))
    acc_b <- mean(jm_fit$acc_rates$b, na.rm = TRUE)
    stamp(sprintf("JM done (%.1f min); random-effects acceptance %.3f, fixed-effects acceptance %.3f",
                  as.numeric(difftime(Sys.time(), t_jm, units = "mins")), acc_b,
                  mean(unlist(jm_fit$acc_rates$betas), na.rm = TRUE)))
    # --- estimates: every block of summary(jm) that carries a coefficient table
    s <- summary(jm_fit)
    pull_block <- function(tbl, block) {
      if (!(is.matrix(tbl) || is.data.frame(tbl)) || !"Mean" %in% colnames(tbl)) return(NULL)
      tibble(block = block, term = rownames(tbl),
             estimate = tbl[, "Mean"], sd = tbl[, "StDev"],
             lo = tbl[, "2.5%"], hi = tbl[, "97.5%"],
             rhat = if ("Rhat" %in% colnames(tbl)) tbl[, "Rhat"] else NA_real_)
    }
    est <- bind_rows(
      pull_block(s$Survival, "survival"),
      map_dfr(grep("^Outcome", names(s), value = TRUE), function(nm) pull_block(s[[nm]], "longitudinal"))
    ) %>%
      mutate(block = if_else(block == "survival" & grepl("value\\(|slope\\(", term), "association", block)) %>%
      bind_cols(counts[rep(1L, nrow(.)), ]) %>%
      mutate(baseline_form = BASELINE_FORM, horizon_days = JM_HORIZON, site = site_name)
    list(jm_fit = jm_fit, est = est, acc_b = acc_b, conv = fit_convergence(est, MOD_FORM, by = character()),
         n_iter = n_iter, n_burnin = n_burnin, n_thin = n_thin)
  }
  # The gate is on the lung-size terms (lib/biotrauma_grid.R): the fit is "converged"
  # when their R-hat is at or below RHAT_GATE. A fit that fails it is run once more
  # with chains RETRY_FACTOR times longer (and a saved fit that failed starts there);
  # if that run fails too, the fit is kept as rhat_fail and left out of the pool.
  run <- run_chains(if (start_long) RETRY_FACTOR else 1L)
  if (!run$conv$size_gate && !start_long && RETRY_FACTOR > 1L) {
    stamp(sprintf("lung-size R-hat %.2f > %.1f: refitting with chains %dx longer", run$conv$size_terms_rhat, RHAT_GATE, RETRY_FACTOR))
    run$jm_fit <- NULL; invisible(gc())
    run <- run_chains(RETRY_FACTOR)
  }
  jm_fit <- run$jm_fit; est <- run$est; acc_b <- run$acc_b; conv <- run$conv
  n_iter_used <- run$n_iter; n_burnin_used <- run$n_burnin; n_thin_used <- run$n_thin
  # The hazard links (survival submodel and association) are reported beside the gate;
  # the longitudinal-only comparison of 23 shows whether they move the size terms. The
  # overall maximum is kept for information.
  max_rhat <- max(est$rhat, na.rm = TRUE)
  worst <- est %>% slice_max(rhat, n = 3, with_ties = FALSE)
  gate <- conv$size_gate
  block_rhat <- function(bl) { v <- est$rhat[est$block == bl]; if (length(v) && any(is.finite(v))) max(v, na.rm = TRUE) else NA_real_ }
  longitudinal_rhat <- block_rhat("longitudinal"); association_rhat <- block_rhat("association")
  stamp(sprintf("R-hat: size terms %.3f (%s), hazard links %.3f (%s); longitudinal block %.3f, association %.3f; overall %.3f; worst: %s",
                conv$size_terms_rhat, if (conv$size_gate) "pass" else "FAIL",
                conv$hazard_rhat, if (conv$hazard_gate) "pass" else "FAIL",
                longitudinal_rhat, association_rhat, max_rhat,
                paste(sprintf("%s %.2f", worst$term, worst$rhat), collapse = ", ")))

  # terms with predvars: carries the ns() knots so the report can rebuild the
  # fixed-effects design on a prediction grid without re-deriving the basis
  # slim bundle: the posterior draws the report uses (fixed effects, association), the
  # hazard coefficients' draws (gammas: small; kept so hazard convergence and effective
  # sample size can be read from the bundle),
  # the LME (for the coefficient names), the long data and the terms object; not
  # the joint-model object, whose design matrices and quadrature arrays are what
  # made the full bundle gigabytes
  mf_terms <- terms(model.frame(lme_formula, data = ld))
  saveRDS(list(jm = list(mcmc = jm_fit$mcmc[intersect(c("betas1", "alphas", "gammas"), names(jm_fit$mcmc))], acc_rates = jm_fit$acc_rates),
               lme = lme_fit, marker = mk, model = model, binary = isTRUE(mk$binary),
               adjusted = adjusted, arm = adj_lab, counts = counts, long_data = ld,
               lme_formula = lme_formula, mf_terms = mf_terms, assoc_form = ASSOC_FORM,
               mod_form = MOD_FORM, baseline_form = BASELINE_FORM, horizon = JM_HORIZON,
               n_iter = n_iter_used, n_burnin = n_burnin_used, n_thin = n_thin_used),
          bundle_file)
  rm(jm_fit, surv_cr, cox_cr); invisible(gc())
  result <- list(status = if (gate) "converged" else "rhat_fail", reason = NA_character_,
                 counts = counts, entry_steps = entry_steps, estimates = est,
                 lme_formula = deparse1(lme_formula), cox_formula = deparse1(cox_formula),
                 max_rhat = max_rhat, size_terms_rhat = conv$size_terms_rhat, hazard_rhat = conv$hazard_rhat,
                 longitudinal_rhat = longitudinal_rhat, association_rhat = association_rhat,
                 worst_terms = paste(sprintf("%s %.2f", worst$term, worst$rhat), collapse = "; "),
                 acc_b = acc_b, n_iter = n_iter_used, n_burnin = n_burnin_used, n_thin = n_thin_used,
                 entry_rule = entry_rule_for(mk), hazard_spec = HAZARD_SPEC, model_spec = model_spec_for(mk),
                 sf_band_rule = SF_BAND_RULE)
  # the small result list also goes to disk, so a cluster failure after the fits
  # finished loses nothing (the master collects these files if the cluster dies)
  saveRDS(result, result_file(mk$name, model, adj_lab))
  result
}
RUN_START <- Sys.time()

# =============================================================================
# 22g. Run the model set
# =============================================================================
job_arms <- if (MOD_FORM == "channels") "unadjusted" else   # channels: one arm, the pieces are the demographics
            if (DEMO_TREND) "adjusted" else                   # the trends are demographic terms: adjusted fits only
            setdiff(JM_ARMS, c(if (REF_STRATUM == "white") "severity_race",   # one race level inside the White stratum
                               if (!MOD_FORM %in% HEIGHT_ARM_FORMS) "severity_height"))   # height: PFVC alone only
jobs <- expand_grid(marker = names(markers), model = "main", arm = job_arms)
message("Arms: ", paste(job_arms, collapse = ", "), " (PBWPFVC_JM_ARMS)")
run_job <- function(marker, model, arm) {
  tryCatch(fit_one(markers[[marker]], model, arm),
           error = function(e) {
             message(sprintf("  %s/%s/%s FAILED: %s", marker, model, adj_label(arm), conditionMessage(e)))
             list(status = "failed", reason = conditionMessage(e),
                  counts = tibble(marker = markers[[marker]]$name, model = model,
                                  adjustment = adj_label(arm)))
           })
}
# Fits run in parallel across PSOCK workers, each fit using one core per chain,
# as many fits at once as the core budget allows (N_CORES / N_CHAINS). Worker
# output is forwarded to this console (outfile = ""), so stamps and heartbeats
# from concurrent fits interleave, each prefixed by its fit tag.
N_FITS_PAR <- if (SHAPE_ONLY || LME_ONLY) 1L else max(1L, min(nrow(jobs), N_CORES %/% N_CHAINS, N_FITS_MAX))   # the shape check's LMEs take minutes
if (N_FITS_PAR > 1L) {
  message("Running ", nrow(jobs), " fits, ", N_FITS_PAR, " at a time (", N_CHAINS, " chains each)")
  cl <- makeCluster(N_FITS_PAR, type = "PSOCK", outfile = "")
  clusterEvalQ(cl, suppressPackageStartupMessages({
    library(tidyverse); library(splines); library(nlme); library(survival); library(JMbayes2)
  }))
  clusterExport(cl, setdiff(ls(envir = .GlobalEnv), "cl"), envir = .GlobalEnv)
  results <- tryCatch(clusterMap(cl, run_job, jobs$marker, jobs$model, jobs$arm, SIMPLIFY = FALSE, USE.NAMES = FALSE),
                      error = function(e) {
                        message("\nCLUSTER FAILED while collecting results (", conditionMessage(e),
                                "); collecting the per-fit result files written during this run instead")
                        NULL
                      })
  try(stopCluster(cl), silent = TRUE)
  if (is.null(results)) results <- pmap(jobs, function(marker, model, arm) {
    f <- result_file(markers[[marker]]$name, model, adj_label(arm))
    if (file.exists(f)) readRDS(f) else
      list(status = "failed", reason = "cluster failed before this fit's result was written; rerun (finished fits are cached)",
           counts = tibble(marker = markers[[marker]]$name, model = model, adjustment = adj_label(arm)))
  })
} else {
  results <- pmap(jobs, run_job)
}

# The gate is computed here, from each fit's estimates, rather than taken from the
# result file, so a cached fit is gated the same way as a new one: status "converged"
# when the lung-size terms pass, "rhat_fail" when they do not ("skipped" and "failed"
# as the fit left them).
manifest <- map_dfr(results, function(r) {
  conv <- if (is.null(r$estimates)) tibble(size_terms_rhat = NA_real_, size_gate = NA, hazard_rhat = NA_real_, hazard_gate = NA) else
    fit_convergence(r$estimates, MOD_FORM, by = character())
  status <- if (r$status %in% c("converged", "rhat_fail")) (if (conv$size_gate) "converged" else "rhat_fail") else r$status
  (if (is.null(r$entry_steps)) r$counts else bind_cols(r$counts, r$entry_steps)) %>%
    mutate(status = status, reason = r$reason,
           lme_formula = if (is.null(r$lme_formula)) NA_character_ else r$lme_formula,
           cox_formula = if (is.null(r$cox_formula)) NA_character_ else r$cox_formula,
           size_terms_rhat = conv$size_terms_rhat, size_gate = conv$size_gate,
           hazard_rhat = conv$hazard_rhat, hazard_gate = conv$hazard_gate,
           max_rhat = if (is.null(r$max_rhat)) NA_real_ else r$max_rhat,
           longitudinal_rhat = if (is.null(r$longitudinal_rhat)) NA_real_ else r$longitudinal_rhat,
           association_rhat  = if (is.null(r$association_rhat))  NA_real_ else r$association_rhat,
           worst_terms = if (is.null(r$worst_terms)) NA_character_ else r$worst_terms,
           acc_random_effects = if (is.null(r$acc_b)) NA_real_ else r$acc_b,
           # what this fit was fitted under (a kept fit can predate the current settings)
           hazard_spec = if (is.null(r$hazard_spec)) NA_character_ else r$hazard_spec,
           model_spec  = if (is.null(r$model_spec))  NA_character_ else r$model_spec,
           n_iter      = if (is.null(r$n_iter))      NA_integer_  else as.integer(r$n_iter),
           n_burnin    = if (is.null(r$n_burnin))    NA_integer_  else as.integer(r$n_burnin))
}) %>%
  mutate(grid = JM_GRID, baseline_form = BASELINE_FORM, assoc_form = ASSOC_FORM,
         icu_day0_only = ICU_DAY0, no_lags = NO_LAGS, no_dose = NO_DOSE, vtpbw_gate = !UNGATED, modifier_form = MOD_FORM,
         hazard_age = HAZARD_AGE, mala = USE_MALA, horizon_days = JM_HORIZON,
         n_chains = N_CHAINS, n_thin = N_THIN,
         cohort = config$cohort,
         sev_center = vapply(marker, sev_center_for, numeric(1)),
         sev_anchor = if_else(is.na(sev_center), NA_character_, vapply(marker, anchor_label, character(1))),
         # "115 to 235", not "115,235": a CSV reader takes the comma for a thousands separator
         sf_band = if (nzchar(SF_BAND)) paste(sf_band_limits, collapse = " to ") else NA_character_, site = site_name)
estimates  <- map_dfr(results, "estimates")

# Output tag: non-default forms (baseline offset, saturated or no modifier) get
# their own files so a sensitivity run never overwrites the primary's rows.
out_tag <- paste0(if (RRT_EVENT) "rrtcause_" else "", restrict_tag,
                  if (BASELINE_FORM != "outcome") paste0(BASELINE_FORM, "_") else "",
                  if (MOD_FORM != "disc") paste0(MOD_FORM, "_") else "",
                  if (DEMO_TREND) "demotrend_" else "",
                  if (LME_ONLY) "lmeonly_" else "",
                  h_suffix, "_", site_name)

# The shape check writes its own table and figure, and nothing else: the joint-model
# tables below belong to the MCMC fits and must not be merged with this run's rows.
if (SHAPE_ONLY) {
  shape <- map_dfr(results, "shape")
  failed <- manifest %>% filter(status != "shape")
  if (nrow(failed)) { message("Shape check not run for:"); print(as.data.frame(failed %>% select(marker, adjustment, status, reason)), row.names = FALSE) }
  if (!nrow(shape)) stop("no shape check succeeded")
  shape_path <- file.path(final_dir, paste0("jm_shape_", out_tag, ".csv"))
  if (file.exists(shape_path))   # merge on write, as for the joint-model tables
    shape <- bind_as_text(read_csv(shape_path, show_col_types = FALSE) %>%
                         anti_join(manifest %>% distinct(marker, adjustment), by = c("marker", "adjustment")),
                       shape)
  write_csv(shape, shape_path)
  placebo <- map_dfr(results, "placebo")
  if (PLACEBO_N > 0L) {
    if (!nrow(placebo)) stop("PBWPFVC_JM_PLACEBO_N > 0 but no unadjusted shape check ran (PBWPFVC_JM_ARMS must include unadjusted), so there are no placebo fits")
    placebo_path <- file.path(final_dir, paste0("jm_placebo_", out_tag, ".csv"))
    if (file.exists(placebo_path))   # merge on write: keep other markers' rows
      placebo <- bind_as_text(read_csv(placebo_path, show_col_types = FALSE) %>% filter(!marker %in% placebo$marker), placebo)
    write_csv(placebo, placebo_path)
    message("\nPlacebo formulas: the divergence's |z| for GLI's indices, and its percentile among the placebos")
    print(as.data.frame(placebo %>% filter(kind == "reference") %>%
                          transmute(marker, index, divergence = signif(divergence, 3), abs_z = signif(abs_z, 3),
                                    abs_z_percentile, cor_age = signif(cor_age, 2), cor_log_height = signif(cor_log_height, 2))),
          row.names = FALSE)
    message("placebo formulas -> ", placebo_path)
  }
  message("\nDivergence per day per SD of log PFVC (log-marker scale): the line against the spline;",
          " early = days ", min(shape$first_day), "-", SHAPE_SPLIT_DAY, ", late = ", SHAPE_SPLIT_DAY, "-", max(shape$last_day))
  print(as.data.frame(shape %>% filter(quantity == "rate") %>%
                        transmute(marker, adjustment, shape, segment, estimate = signif(estimate, 3),
                                  lo = signif(lo, 3), hi = signif(hi, 3), p_nonlinear = signif(p_nonlinear, 3)) %>%
                        arrange(marker, adjustment, shape, factor(segment, c("all", "early", "late")))), row.names = FALSE)
  shape_fig <- shape %>% filter(quantity == "change") %>%
    group_by(marker, adjustment) %>%
    mutate(panel = sprintf("%s, %s\nspline vs line p = %.2g", marker, adjustment, first(p_nonlinear))) %>% ungroup() %>%
    ggplot(aes(day, estimate, colour = shape, fill = shape)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.8) +
    facet_wrap(~ panel, scales = "free_y") +
    scale_colour_manual(values = c(linear = "#0072B2", spline = "#E69F00"), aesthetics = c("colour", "fill")) +
    labs(x = "Day of ventilation", y = "Change in the gap since the first day\n(log marker per SD of log PFVC)",
         colour = NULL, fill = NULL,
         title = "Shape of the PFVC divergence: straight line against day spline",
         subtitle = "Longitudinal model alone (maximum likelihood); death and extubation not modelled") +
    theme_minimal(base_size = 10) + theme(legend.position = "bottom")
  ggsave(file.path(final_dir, paste0("jm_shape_", out_tag, ".pdf")), shape_fig,
         width = 3 + 2.6 * min(3, n_distinct(shape_fig$data$panel)), height = 1.5 + 2.6 * ceiling(n_distinct(shape_fig$data$panel) / 3))
  message("shape check -> ", shape_path)
  quit(save = "no", status = 0)
}
# Merge on write: a run restricted to some markers (PBWPFVC_JM_MARKERS) replaces
# only its own marker/model/adjustment rows in each table and keeps the rest, so
# the full set can be assembled from several runs (a lab-only rerun, a longer-
# chain rerun of one marker). PBWPFVC_JM_FRESH=1 discards the existing tables.
if (identical(Sys.getenv("PBWPFVC_JM_FRESH", "0"), "1"))
  for (nm in c("manifest", "estimates"))
    unlink(file.path(final_dir, paste0("jm_", nm, "_", out_tag, ".csv")))
merge_write <- function(new, name) {
  path <- file.path(final_dir, paste0("jm_", name, "_", out_tag, ".csv"))
  if (file.exists(path) && !REPLACE_TABLES && !identical(Sys.getenv("PBWPFVC_JM_FRESH", "0"), "1")) {
    old <- read_csv(path, show_col_types = FALSE)
    # every fit this run ATTEMPTED replaces its old rows, including one that failed or
    # was skipped: otherwise a failed refit leaves the previous run's estimates in
    # place beside a manifest that says it failed
    keys <- manifest %>% distinct(marker, model, adjustment)
    old  <- old %>% anti_join(keys, by = c("marker", "model", "adjustment"))
    # both as text: the CSV holds text, and a column that is all NA reads back as
    # logical, which bind_rows refuses to combine with the new table's type
    as_text <- function(d) d %>% mutate(across(everything(), as.character))
    new  <- bind_rows(as_text(old), as_text(new))
    message("  ", name, ": kept ", nrow(old), " rows from other markers")
  }
  if (nrow(new)) write_csv(new, path)
  else if (file.exists(path)) unlink(path)                   # nothing left for this tag: no stale table
}
merge_write(manifest,   "manifest")
merge_write(estimates,  "estimates")

message("\n========== joint_model/fit SUMMARY (", h_suffix, ") ==========")
message("status is the lung-size gate (size_terms_rhat <= ", RHAT_GATE, "); hazard_rhat is the survival submodel and association")
print(as.data.frame(manifest %>% select(any_of(c("marker", "model", "adjustment", "status", "reason",
                                                 "n_patients", "n_deaths", "size_terms_rhat", "hazard_rhat",
                                                 "max_rhat", "worst_terms")))),
      row.names = FALSE)
message("Estimates: ", nrow(estimates), " rows -> ", final_dir)
