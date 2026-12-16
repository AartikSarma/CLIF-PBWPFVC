# =============================================================================
# 03 VT/PFVC vs VT/PBW: the original paper's comparison of the two doses
# =============================================================================
# Run after 01_build_cohorts.R, on the ventilated cohort (PBWPFVC_COHORT unset). The
# runner runs it twice: on the gated cohort (VT/PBW 6-8 mL/kg) and with
# PBWPFVC_VTPBW_GATE=0 on the ungated cohort, whose tables go to
# final/ungated/cross_sectional/ under the same names.
#
# Question (as in the original paper): at the same patients, which dose goes with
# death better, the tidal volume over predicted FVC (VT/PFVC, the strain) or over
# predicted body weight (VT/PBW, the dosing rule), and does one add to the other?
#
# Sections
#   4a  Table 1
#   4b  the three exposure specs: VT/PFVC; VT/PBW; VT/PFVC + VT/PBW
#   4c  logistic, in-hospital death
#   4e  AIC: evidence ratio of each spec against VT/PBW alone (adjusted, and SOFA + SF only)
#   4g  every coefficient in one long table (adjusted and unadjusted)
#   4g2 E-values, per SD of each dose
#   4i  CONSORT diagram (gated pass only)
#   4l  the strain delivered inside the 6-8 mL/kg band (figure 2)
# Supplement (PBWPFVC_SUPPLEMENT=1, the runner's --supplement):
#   4d2 28-day ventilator-free days, Fine-Gray (liberation, death competing), in 4e, 4g, 4g2
#   4k  the saturated log model (log VT, log PBW, log PFVC) and size-term forms
# Covariates: unadjusted = SOFA + SF ratio; adjusted = unadjusted + a 4-df natural
# spline in age + sex + race. Every model is reported both ways.
#
# Inputs : analysis_cross_sectional (.parquet, 01_build_cohorts.R);
#          final/cross_sectional/attrition_log_<site>.csv (masked, 01)
# Outputs: final/cross_sectional/, each file suffixed _<site>, every table masked by
# the shared rule (lib/masking.R: counts under min_cell_size read "<10"):
#   table1_                       Table 1 (4a)
#   regression_results_long_      every model's coefficients (4g)
#   aic_comparison_all_           evidence ratios vs VT/PBW alone (4e)
#   evalues_                      E-values (4g2)
#   consort_diagram_ (pdf)        inclusion flow (4i, gated pass)
#   dose_vtpfvc_histograms_, dose_variance_decomposition_   figure 2 (4l)
#   size_saturated_log_model_, size_functional_form_        (4k, supplement)
# =============================================================================

library(tidyverse)
library(arrow)
library(here)
library(survival)
library(splines)
library(broom)
library(EValue)

source("utils/config.R")
source("utils/consort_diagram.R")   # supplies render_consort() (section 4i)
source(file.path("code", "lib", "masking.R"))
site_name <- config$site_name
SUPPLEMENT <- identical(Sys.getenv("PBWPFVC_SUPPLEMENT"), "1")

output_dir <- config$output_dir
final_dir <- final_dir_for("cross_sectional")
dir.create(final_dir, recursive = TRUE, showWarnings = FALSE)
min_cell <- site_min_cell(config)
# every table leaves through the shared masked writer
write_out <- function(x, name, group_estimates = character(), extra_counts = character())
  write_masked_csv(x, file.path(final_dir, paste0(name, "_", site_name, ".csv")), min_cell, group_estimates, extra_counts)

NC_MIN_EVENTS          <- as.integer(Sys.getenv("PBWPFVC_NC_MIN_EVENTS", "10"))   # deaths per model (4k)
SATURATED_MIN_PATIENTS <- 100  # complete patients, saturated log model (4k)

# Age and height strata of figure 2 (4l), left-closed.
DOSE_AGE_BREAKS    <- c(18, 40, 50, 60, 70, 80, Inf)
DOSE_HEIGHT_BREAKS <- c(150, 160, 170, 180, 190, 210)

# =============================================================================
# Load data
# =============================================================================

cross_sectional <- read_parquet(file.path(output_dir, paste0("analysis_cross_sectional", config$cs_suffix, ".parquet")))

message("Cross-sectional: ", nrow(cross_sectional), " observations")

# Reference categories: Male and White. Set in script 03, but re-applied here so
# the reference is explicit and robust to the parquet round-trip; all regressions
# below report effects relative to male / white patients.
cross_sectional <- cross_sectional %>%
  mutate(
    sex_category  = factor(sex_category,  levels = c("Male", "Female")),
    race_category = factor(race_category, levels = c("WHITE", "BLACK", "OTHER")),
    # Per-10-unit covariates so the adjusted age and SF-ratio coefficients are
    # reported per 10 years / 10 SF units (Table 1 keeps the raw scales).
    age10 = age_at_admission / 10,
    sf10  = sf_ratio / 10,
    height10 = height_cm / 10,
    # the primary size term of the mortality models (Table 2): log PFVC fits better
    # than PFVC in litres (4k), and its coefficient is per proportional change in
    # predicted lung size, the scale the GLI pieces are read on
    log_pfvc = log(pfvc)
  )

# =============================================================================
# 4a. Table 1
# =============================================================================

# The whole cohort, one row per characteristic (continuous: median and quartiles) or
# per level (categorical: count and percent). The pooled Table 1 is the cohort by
# site, so the table is not stratified. A level under min_cell has its count masked
# and its percent blanked.
TABLE1_CONTINUOUS <- c(age_at_admission = "Age (years)", height_cm = "Height (cm)",
                       pbw = "PBW (kg)", pfvc = "PFVC (L)", pbwpfvc = "PBW/PFVC (kg/L)",
                       vtpbw = "VT/PBW (mL/kg)", vtpfvc = "VT/PFVC (%)",
                       sofa_total = "SOFA", sf_ratio = "SF ratio", crs = "Compliance (mL/cmH2O)",
                       ers = "Elastance (cmH2O/L)", vfd_28 = "28-day VFDs")
TABLE1_CATEGORICAL <- c(sex_category = "Sex", race_category = "Race",
                        deceased = "In-hospital death", mortality_event_60 = "Death by day 60")
n_cohort <- nrow(cross_sectional)
table1_continuous <- imap_dfr(TABLE1_CONTINUOUS, function(label, v) {
  x <- cross_sectional[[v]]
  tibble(characteristic = label, level = NA_character_,
         n_patients = sum(!is.na(x)), percent = NA_real_,
         median = median(x, na.rm = TRUE), q1 = quantile(x, 0.25, na.rm = TRUE, names = FALSE),
         q3 = quantile(x, 0.75, na.rm = TRUE, names = FALSE))
})
table1_categorical <- imap_dfr(TABLE1_CATEGORICAL, function(label, v) {
  cross_sectional %>% filter(!is.na(.data[[v]])) %>%
    count(level = as.character(.data[[v]]), name = "n_patients") %>%
    transmute(characteristic = label, level, n_patients, percent = 100 * n_patients / n_cohort,
              median = NA_real_, q1 = NA_real_, q3 = NA_real_)
})
table1_long <- bind_rows(tibble(characteristic = "Patients", level = NA_character_, n_patients = n_cohort),
                         table1_continuous, table1_categorical) %>%
  mutate(site = site_name, .before = 1)
table1_long <- table1_long %>% mutate(n = n_patients)   # n drives the group blanking
write_out(table1_long, "table1", group_estimates = c("percent", "median", "q1", "q3")) 

message("Table 1 written (", n_cohort, " patients)")

# =============================================================================
# 4b. Model specifications
# =============================================================================

# Common covariates for all models. The unadjusted set drops the demographics
# (age/sex/race) -- deterministic parents of the PBW/PFVC exposures -- and keeps
# illness severity; both adjusted and unadjusted estimates are reported per the
# adjusted+unadjusted convention.
# Age enters as a 4-df natural spline. GLI predicts FVC from age non-linearly, so a
# straight line in age leaves curvature that the size terms then carry (at MIMIC and
# UCSF the spline fit mortality better by 39 and 14 AIC points).
AGE_ADJ          <- "ns(age10, 4)"
covariates       <- paste("race_category +", AGE_ADJ, "+ sex_category + sofa_total + sf10")
covariates_unadj <- "sofa_total + sf10"

# As in the original paper (PMC12313249), any model whose outcome OR exposure is
# derived from driving pressure (static DP, elastance, compliance, the
# elastance-normalized Ers x PBW / Ers x PFVC, and mechanical power with its
# PBW-, PFVC- and Crs-normalized and elastic-component variants) is additionally
# adjusted for BMI. Models without a driving-pressure component use the standard
# covariate set.
DP_DERIVED <- c("dp", "ers", "crs", "ers_pbw", "ers_pfvc",
                "mechanical_power", "mp_pbw", "mp_pfvc", "mp_crs",
                "mp_elastic", "mp_elastic_pbw", "mp_elastic_pfvc")
uses_dp <- function(...) {
  vars <- trimws(unlist(strsplit(paste(c(...), collapse = " + "), "\\+")))
  any(vars %in% DP_DERIVED)
}
model_covariates <- function(..., adjusted = TRUE) {
  base <- if (adjusted) covariates else covariates_unadj
  if (uses_dp(...)) paste(base, "+ bmi") else base
}

# The three exposure specs of the original paper.
exposure_specs <- list(
  vtpfvc        = "vtpfvc",
  vtpbw         = "vtpbw",
  vtpfvc_vtpbw  = "vtpfvc + vtpbw"
)
exposure_labels <- c(
  vtpfvc        = "VT/PFVC",
  vtpbw         = "VT/PBW",
  vtpfvc_vtpbw  = "VT/PFVC + VT/PBW"
)

# =============================================================================
# 4c. Logistic regression — mortality
# =============================================================================

# The mortality models need deaths AND survivors enough to estimate them, not merely
# one of each. Below the project's minimum cell (10) they are not fitted at all: a
# logistic model of a dozen or more parameters on a handful of deaths separates, and
# its coefficients are artefacts. (The synthetic cohort has 2 deaths in 2,296; with
# linear age its fits happened to finish, with the age spline they diverge, and
# neither was ever an estimate.) Every mortality block below checks this flag.
MIN_MORTALITY_EVENTS <- 10
n_mortality_events <- c(deaths    = sum(cross_sectional$deceased == 1, na.rm = TRUE),
                        survivors = sum(cross_sectional$deceased == 0, na.rm = TRUE))
has_mortality_variation <- all(n_mortality_events >= MIN_MORTALITY_EVENTS)

if (has_mortality_variation) {
  mortality_models <- map(exposure_specs, ~ {
    formula_str <- paste("deceased ~", .x, "+", model_covariates(.x))
    glm(as.formula(formula_str), data = cross_sectional, family = binomial)
  })

  message("Logistic regression (mortality) — AIC:")
  iwalk(mortality_models, ~ message("  ", exposure_labels[.y], ": ", round(AIC(.x), 1)))
} else {
  mortality_models <- NULL
  message("Skipping the mortality models: ", n_mortality_events[["deaths"]], " in-hospital deaths and ",
          n_mortality_events[["survivors"]], " survivors, fewer than ", MIN_MORTALITY_EVENTS,
          " in one of them, too few to estimate a logistic model")
}

# =============================================================================
# 4d2. 28-day VFDs — competing-risks (Fine-Gray) regression (supplement)
# =============================================================================
# Per Yehya & Harhay (AJRCCM 2019), VFDs are analyzed as a competing-risks
# outcome on script 03's clock, which starts at the index: event of interest =
# liberation (vfd_status 1: the last IMV record of the stay falls within 28 days
# and the patient is alive then), competing risk = death while still ventilated
# (vfd_status 2), censored at day 28 if still ventilated (vfd_status 0). A death
# after liberation leaves the patient liberated. Each exposure specification is fit
# with a Fine-Gray subdistribution hazard model (survival::finegray weights +
# coxph), so effects are subdistribution hazard ratios for liberation (SHR > 1 =
# faster liberation). The mortality component is modeled in section 4c.
vfd_cr_covariates <- covariates  # VFD + these exposures are never DP-derived (no BMI)

# The fit carries the patients and liberations it used as attributes: finegray()
# repeats patients across risk-set rows, so nobs() of the coxph fit counts rows.
fit_vfd_finegray <- function(exposure_spec, covariate_rhs = vfd_cr_covariates) {
  model_rhs <- paste(exposure_spec, "+", covariate_rhs)
  rhs_vars  <- all.vars(as.formula(paste("~", model_rhs)))
  df <- cross_sectional %>%
    mutate(vfd_status_f = factor(vfd_status, levels = c(0, 1, 2),
                                 labels = c("censored", "extubation", "death"))) %>%
    select(vfd_time, vfd_status_f, all_of(rhs_vars)) %>%
    filter(!is.na(vfd_time), vfd_time > 0, !is.na(vfd_status_f)) %>%
    drop_na(all_of(rhs_vars))
  fg <- survival::finegray(survival::Surv(vfd_time, vfd_status_f) ~ ., data = df,
                           etype = "extubation")
  fit <- survival::coxph(
    as.formula(paste0("survival::Surv(fgstart, fgstop, fgstatus) ~ ", model_rhs)),
    weights = fgwt, data = fg
  )
  attr(fit, "n_patients") <- nrow(df)
  attr(fit, "n_events")   <- sum(df$vfd_status_f == "extubation")
  fit
}

# Patients and events a fitted model used: the Fine-Gray attributes above, the
# subjects and deaths of a Cox fit (nobs() of a coxph fit is its event count),
# the rows and deaths of a logistic fit, the rows of a linear fit.
model_patients <- function(model) {
  if (!is.null(attr(model, "n_patients"))) attr(model, "n_patients")
  else if (inherits(model, "coxph")) model$n
  else stats::nobs(model)
}
model_events <- function(model) {
  if (!is.null(attr(model, "n_events"))) attr(model, "n_events")
  else if (inherits(model, "coxph")) model$nevent
  else if (inherits(model, "glm") && family(model)$family == "binomial") sum(model$y)
  else NA_real_
}

# Supplement only (PBWPFVC_SUPPLEMENT=1).
vfd_cr_models <- if (SUPPLEMENT) map(exposure_specs, fit_vfd_finegray) else NULL
if (!is.null(vfd_cr_models)) {
  message("28-day VFDs (Fine-Gray, extubation SHR) — AIC:")
  iwalk(vfd_cr_models, ~ message("  ", exposure_labels[.y], ": ", round(AIC(.x), 1)))
}

# =============================================================================
# 4e. AIC comparison
# =============================================================================
# Evidence ratio of each spec against VT/PBW alone, within each outcome:
# ER = exp(-0.5 * (AIC_model - AIC_VT/PBW)), truncated to [0.001, 1000]. ER > 1 means
# more support than VT/PBW alone. n_obs is the patients each model used.
aic_row <- function(models, outcome_label) {
  n_used <- map_dbl(models, model_patients)
  if (n_distinct(n_used) > 1)
    message("AIC comparison, ", outcome_label, ": the models used different numbers of patients (",
            paste(sort(unique(n_used)), collapse = ", "), "); their AICs are not on one sample")
  tibble(exposure = unname(exposure_labels[names(models)]), AIC = map_dbl(models, AIC), n_obs = unname(n_used)) %>%
    mutate(is_reference = exposure == "VT/PBW")
}
aic_results <- list()
if (!is.null(mortality_models)) aic_results[["Mortality"]] <- aic_row(mortality_models, "Mortality")
# The same comparison without the demographics (SOFA + SF only). Age, sex, race and
# height are what PFVC is computed from, so given age, sex and race VT/PFVC and VT/PBW
# differ only by height's share of lambda, and the adjusted AIC has little to tell
# them apart with: in the planted synthetic test (dev/make_planted_core.R) a large
# death effect of log(VT/PFVC) gave an adjusted delta AIC of +0.9 (no preference),
# and the severity-only comparison preferred VT/PFVC. Both are reported; the severity-only
# row is kept in the core (decided 2026-12-16). Read it beside the adjusted row: when age
# and race alone drove death, it favored VT/PFVC in every synthetic redraw, so on its own
# it cannot tell a lung-size effect from demographic risk.
if (!is.null(mortality_models))
  aic_results[["Mortality, SOFA + SF only"]] <- aic_row(map(exposure_specs, ~ glm(
    as.formula(paste("deceased ~", .x, "+", model_covariates(.x, adjusted = FALSE))),
    data = cross_sectional, family = binomial)), "Mortality, SOFA + SF only")
if (!is.null(vfd_cr_models)) aic_results[["28-day VFDs"]] <- aic_row(vfd_cr_models, "28-day VFDs")
ER_FLOOR <- 0.001
ER_CEIL  <- 1000
if (length(aic_results)) {
  aic_all <- bind_rows(aic_results, .id = "outcome") %>%
    group_by(outcome) %>%
    mutate(
      aic_ref = AIC[is_reference][1],
      delta_AIC = AIC - aic_ref,
      evidence_ratio = exp(-0.5 * delta_AIC),
      evidence_ratio_trunc = pmin(pmax(evidence_ratio, ER_FLOOR), ER_CEIL),
      er_label = case_when(evidence_ratio > ER_CEIL ~ ">1000", evidence_ratio < ER_FLOOR ~ "<0.001",
                           TRUE ~ formatC(evidence_ratio, format = "g", digits = 2)),
      # per 1000 patients, so cohorts of different size are comparable
      delta_AIC_per_1k = delta_AIC / n_obs * 1000,
      er_per_1k        = exp(-0.5 * delta_AIC_per_1k),
      er_per_1k_trunc  = pmin(pmax(er_per_1k, ER_FLOOR), ER_CEIL),
      er_per_1k_label  = case_when(er_per_1k > ER_CEIL ~ ">1000", er_per_1k < ER_FLOOR ~ "<0.001",
                                   TRUE ~ formatC(er_per_1k, format = "g", digits = 2))) %>%
    ungroup()
  message("AIC comparison (evidence ratios vs VT/PBW alone within each outcome):")
  print(aic_all)
  write_out(aic_all, "aic_comparison_all", extra_counts = "n_obs")
} else message("AIC comparison skipped: no outcome had enough events")

# =============================================================================
# 4g. Unified long-format regression results table
# =============================================================================
# One row per (model, term). Every estimate is reported on its natural scale —
# OR for logistic regression, HR for the Cox model, Beta for linear regression —
# alongside its 95% CI, p-value, estimate type, variable name, and the full model
# specification. The coordinator's pooling script (not distributed with this code)
# stacks this table across sites for the cross-site forest plots, so the column
# schema must stay stable across sites. outcome_scale marks the rows whose outcome
# is kept for the schema (every row here is on natural units).

extract_model_results <- function(model, estimate_type, analysis,
                                  model_spec, model_family, formula_str,
                                  adjustment = "adjusted",
                                  outcome_scale = "natural units") {
  # OR / HR are reported on the exponentiated (ratio) scale; Beta is the raw
  # linear coefficient. broom::tidy applies the matching transform to estimate
  # and CI together so they stay internally consistent. `adjustment` flags whether
  # the model is demographic-adjusted (age/sex/race) or unadjusted; both are
  # reported, the adjusted as primary.
  exponentiate <- estimate_type %in% c("OR", "HR")
  broom::tidy(model, conf.int = TRUE, exponentiate = exponentiate) %>%
    transmute(
      term,
      estimate,
      conf_low      = conf.low,
      conf_high     = conf.high,
      std_error     = std.error,
      statistic,
      p_value       = p.value,
      estimate_type = estimate_type,
      analysis      = analysis,
      model_spec    = model_spec,
      model_family  = model_family,
      adjustment    = adjustment,
      formula       = formula_str,
      n_obs         = model_patients(model),   # patients, for every family
      n_events      = model_events(model),     # deaths, liberations (Fine-Gray); NA for linear
      outcome_scale = outcome_scale
    )
}

results_long <- list()

# Mortality (logistic regression -> odds ratios)
if (!is.null(mortality_models)) {
  results_long <- c(results_long, imap(mortality_models, ~ {
    formula_str <- paste("deceased ~", exposure_specs[[.y]], "+",
                         model_covariates(exposure_specs[[.y]]))
    extract_model_results(.x, "OR", "Mortality",
                          exposure_labels[[.y]], "logistic", formula_str)
  }))
}

# 28-day VFDs (supplement; Fine-Gray -> subdistribution hazard ratios for extubation)
if (!is.null(vfd_cr_models)) results_long <- c(results_long, imap(vfd_cr_models, ~ {
  formula_str <- paste("finegray(Surv(vfd_time, vfd_status) [extubation vs death]) ~",
                       exposure_specs[[.y]], "+", vfd_cr_covariates)
  extract_model_results(.x, "HR", "28-day VFDs",
                        exposure_labels[[.y]], "finegray", formula_str)
}))

# --- Demographic-UNADJUSTED variants of the exposure->outcome models -----------
# Drop age/sex/race; keep illness severity (SOFA + SF) and BMI for DP-derived.
# Reported alongside the adjusted estimates (adjustment = "unadjusted"); the
# adjusted are primary, and the pair shows what the demographics change. The
# rendered tables, E-values, and evidence ratios above use the adjusted models.
make_formula_unadj <- function(lhs, exposure, determinant) {
  cov <- model_covariates(determinant, adjusted = FALSE)
  rhs <- if (cov == "") exposure else paste(exposure, "+", cov)
  as.formula(paste(lhs, "~", rhs))
}
fit_vfd_finegray_unadj <- function(exposure_spec) fit_vfd_finegray(exposure_spec, covariates_unadj)

if (!is.null(mortality_models)) {
  results_long <- c(results_long, imap(exposure_specs, ~ {
    m <- glm(make_formula_unadj("deceased", .x, .x), data = cross_sectional,
             family = binomial)
    fstr <- paste("deceased ~", .x, "+", model_covariates(.x, adjusted = FALSE))
    extract_model_results(m, "OR", "Mortality", exposure_labels[[.y]], "logistic",
                          fstr, adjustment = "unadjusted")
  }))
}

if (!is.null(vfd_cr_models)) results_long <- c(results_long, imap(exposure_specs, ~ {
  m <- fit_vfd_finegray_unadj(.x)
  fstr <- paste("finegray(Surv(vfd_time, vfd_status) [extubation vs death]) ~",
                .x, "+", covariates_unadj)
  extract_model_results(m, "HR", "28-day VFDs", exposure_labels[[.y]], "finegray",
                        fstr, adjustment = "unadjusted")
}))

# Drop intercepts (not a reportable effect) and stamp the site name so the
# table is self-describing once pooled across sites.
regression_results_long <- bind_rows(results_long)
if (nrow(regression_results_long)) {
  regression_results_long <- regression_results_long %>%
    filter(term != "(Intercept)") %>%
    mutate(site = site_name, .before = 1)
  write_out(regression_results_long, "regression_results_long", extra_counts = "n_obs")
  message("Unified regression results table: ", nrow(regression_results_long), " rows across ",
          n_distinct(regression_results_long$analysis), " analyses")
}

# =============================================================================
# 4g2. Residual confounding: E-values + age functional-form (spline) sensitivity
# =============================================================================
# Because PBW and PFVC are DETERMINISTIC functions of {height, age, sex, race},
# those four variables are the complete parent set of every PBW/PFVC-derived
# exposure, and the parents of treatment are a sufficient backdoor adjustment set.
# The confounder space is therefore closed (not open-ended), and residual
# confounding can only enter through the gap between that full parent set and what
# the models actually adjust for. Height is NOT in that gap: in the DAG it reaches
# mortality only through predicted lung size (height -> lung size -> strain ->
# mortality), so it lies on the causal pathway / is the identifying variation in
# the exposure, not a backdoor — conditioning on it is over-adjustment. The single
# enumerable residual confounder is therefore the FUNCTIONAL FORM of age (a genuine
# confounder, entered linearly in the main models). Anything beyond that would have
# to be a truly unmeasured common cause acting outside this deterministic structure
# — exactly what the E-value bounds.
#
# This section reports, for each dose in EXPOSURE_TERMS in the mortality OR models
# (and the 28-day liberation Fine-Gray SHR models, supplement):
#   1. the per-1-SD estimate under LINEAR age (the main-model specification),
#   2. the per-1-SD estimate under SPLINE age (race + ns(age, 4) + sex + SOFA + SF):
#      the direct bound on nonlinear-age confounding — an estimate unchanged under
#      flexible age is robust to it; one that collapses was carrying age, and
#   3. the E-value (point and CI-limit) for the linear-age estimate: the minimum
#      association, on the risk-ratio scale, an unmeasured confounder would need
#      with BOTH the exposure and the outcome to explain the estimate (or, for the
#      CI E-value, to move the CI to include the null).
#
# Estimates are rescaled to a 1-SD increase in the exposure (E-values on the raw
# per-unit scale would sit artificially close to 1). Mortality and liberation are
# common outcomes, so each OR/HR is converted to an approximate risk ratio before
# the E-value (rare = FALSE; VanderWeele & Ding, Ann Intern Med 2017); the
# Fine-Gray subdistribution HR uses the same common-outcome HR conversion.

EXPOSURE_TERMS <- c("vtpfvc", "vtpbw")
exposure_term_labels_ev <- c(vtpfvc = "VT/PFVC", vtpbw = "VT/PBW")

# Spline-age covariate set (mirrors the linear-age set, age10 -> ns(age, 4)).
# Reused for the mortality and Fine-Gray refits below; the Cox refit is spelled
# out separately because it carries its own exposure terms.
spline_covars <- "race_category + ns(age_at_admission, 4) + sex_category + sofa_total + sf10"

# Per-SD-rescaled ratio estimate + 95% CI from a fitted model. beta and its SE
# are the log-OR / log-HR (link scale); multiplying by the exposure SD gives the
# per-SD log-ratio, exponentiated back to the ratio scale.
persd_ratio <- function(model, term, exposure_sd) {
  beta <- coef(model)[[term]]
  se   <- sqrt(diag(vcov(model)))[[term]]
  list(
    estimate  = exp(beta * exposure_sd),
    conf_low  = exp((beta - 1.96 * se) * exposure_sd),
    conf_high = exp((beta + 1.96 * se) * exposure_sd)
  )
}

# Per-SD estimate + CI for every exposure term in a model (no E-value). The SD is
# the marginal, patient-level SD of the exposure in sd_data, so the linear- and
# spline-age fits are compared on an identical contrast.
persd_terms <- function(model, sd_data, terms = EXPOSURE_TERMS) {
  present <- intersect(terms, names(coef(model)))
  map_dfr(present, function(tm) {
    exposure_sd <- sd(sd_data[[tm]], na.rm = TRUE)
    pr <- persd_ratio(model, tm, exposure_sd)
    tibble(term = tm, exposure_sd = exposure_sd,
           estimate = pr$estimate, conf_low = pr$conf_low, conf_high = pr$conf_high)
  })
}

# Point and CI E-values for one per-SD ratio estimate. type is "OR" or "HR";
# both use rare = FALSE (common outcomes). The CI E-value is the non-NA bound
# the package returns (the limit nearest the null; 1 if the CI crosses it).
evalue_for <- function(est, lo, hi, type) {
  ev_mat <- switch(type,
    OR = EValue::evalues.OR(est, lo, hi, rare = FALSE),
    HR = EValue::evalues.HR(est, lo, hi, rare = FALSE)
  )
  ev    <- ev_mat["E-values", ]
  ci_ev <- ev[c("lower", "upper")]
  ci_ev <- ci_ev[!is.na(ci_ev)]
  list(evalue_point = unname(ev[["point"]]),
       evalue_ci    = if (length(ci_ev)) unname(ci_ev[1]) else NA_real_)
}

# One model's exposure rows: per-SD estimate under linear age (model_lin) and
# under spline age (model_spl) side by side, plus the E-value for the linear-age
# estimate. Both fits use the same sd_data so the per-SD contrast is identical.
residual_conf_rows <- function(model_lin, model_spl, model_spec, analysis, type, sd_data) {
  lin <- persd_terms(model_lin, sd_data)
  spl <- persd_terms(model_spl, sd_data)
  if (nrow(lin) == 0) return(tibble())
  ev  <- pmap_dfr(list(lin$estimate, lin$conf_low, lin$conf_high),
                  function(e, l, h) as_tibble(evalue_for(e, l, h, type)))
  spl_i <- match(lin$term, spl$term)
  tibble(
    analysis      = analysis,
    model_spec    = model_spec,
    term          = lin$term,
    term_label    = unname(exposure_term_labels_ev[lin$term]),
    estimate_type = type,
    exposure_sd   = lin$exposure_sd,
    est_linage    = lin$estimate,
    lo_linage     = lin$conf_low,
    hi_linage     = lin$conf_high,
    est_splineage = spl$estimate[spl_i],
    lo_splineage  = spl$conf_low[spl_i],
    hi_splineage  = spl$conf_high[spl_i],
    evalue_point  = ev$evalue_point,
    evalue_ci     = ev$evalue_ci
  )
}

# --- Spline-age refits of each model (age10 -> ns(age_at_admission, 4)) ---
mortality_models_spline <- if (!is.null(mortality_models)) {
  map(exposure_specs, ~ glm(
    as.formula(paste("deceased ~", .x, "+", spline_covars)),
    data = cross_sectional, family = binomial))
} else NULL
fit_vfd_finegray_spline <- function(exposure_spec) fit_vfd_finegray(exposure_spec, spline_covars)
vfd_cr_models_spline <- if (!is.null(vfd_cr_models)) map(exposure_specs, fit_vfd_finegray_spline) else NULL

residual_list <- list()
if (!is.null(mortality_models)) {
  residual_list <- c(residual_list, imap(mortality_models,
    ~ residual_conf_rows(.x, mortality_models_spline[[.y]], exposure_labels[[.y]],
                         "Mortality (in-hospital)", "OR", cross_sectional)))
}
if (!is.null(vfd_cr_models)) {
  vfd_sd_data <- cross_sectional %>% filter(!is.na(vfd_time), vfd_time > 0)
  residual_list <- c(residual_list, imap(vfd_cr_models,
    ~ residual_conf_rows(.x, vfd_cr_models_spline[[.y]], exposure_labels[[.y]],
                         "28-day VFDs (liberation)", "HR", vfd_sd_data)))
}
residual_confounding <- bind_rows(residual_list)
if (nrow(residual_confounding)) {
  residual_confounding <- residual_confounding %>% mutate(site = site_name, .before = 1)
  write_out(residual_confounding, "evalues")
  message("Residual-confounding table written (", nrow(residual_confounding), " estimates)")
}

# =============================================================================
# 4i. Inclusion CONSORT diagram (site QC)
# =============================================================================
# CONSORT flow from the attrition log written by cohort/derive_variables.R, already
# masked there (a step under min_cell reads "<10"). The diagram belongs to the gated
# pass only.
if (config$vtpbw_gate == "1") {
  attrition <- read_csv(file.path(final_dir, paste0("attrition_log_", site_name, ".csv")),
                        show_col_types = FALSE)
  consort_fig <- render_consort(attrition, title = paste0("Cohort inclusion - ", site_name))
  ggsave(file.path(final_dir, paste0("consort_diagram_", site_name, ".pdf")),
         consort_fig, width = 9, height = 11)
  message("CONSORT diagram saved")
}

# =============================================================================
# 4k. The saturated log model: log VT, log PBW, log PFVC (supplement)
# =============================================================================
# In a log-linear model every combination of VT/PBW, PFVC, PBW/PFVC and VT/PFVC lives in
# the span of three columns, log VT, log PBW and log PFVC. The saturated model with all
# three is the reference; each two-term model is that model plus one linear constraint,
# and each "parameterization" is a change of basis with the same likelihood:
#   log PFVC at fixed VT and PBW: same breath, same PBW label, larger predicted lung --
#       lower strain and lower ratio together (the strain-error effect)
#   log PBW  at fixed VT and PFVC: same breath, same lung, higher PBW -- the mL/kg label
#       falls and the ratio rises with no change in strain (label and height, no dose)
#   log VT   at fixed PBW and PFVC: pure dose, confounded by indication within 6-8 mL/kg
# The saturated model is fitted WITHOUT the demographics (SOFA and SF only). With age,
# sex and race in the model, log PBW is a function of height within sex and log PFVC
# nearly so, so the two columns are almost collinear and their separate coefficients
# are not identified; log PBW and log PFVC are never fitted together with the
# demographics. Unadjusted, the log PFVC coefficient at fixed PBW carries the age,
# sex and race content of PFVC, including age's own path to death: read it as an
# association, beside the adjusted models of 4c.
# The two-term models become tests: "VT/PBW + PFVC" imposes b_VT + b_PBW = 0; the ratio
# model "VT/PBW + PBW/PFVC" imposes b_VT + b_PBW + b_PFVC = 0, which is SCALE INVARIANCE
# (scale breath, body and lung together and nothing changes -- only dimensionless ratios
# carry information), a physiologic hypothesis tested as a one-df Wald test, plus the
# LRT of each constraint. Coefficients per log unit (x1.1 = a 10% increase). (B) is
# the functional-form ladder for the size term (PFVC linear / log / 1/x; ratio linear /
# log), with the demographics and linear or spline age; it holds one size term at a
# time, so log PBW and log PFVC never meet there. In-hospital (logistic) and 60-day
# (Cox, from the index) death; each outcome only where it has at least NC_MIN_EVENTS
# deaths, and only with SATURATED_MIN_PATIENTS complete patients.
sz <- cross_sectional %>%
  filter(vtpbw > 0, pbwpfvc > 0, pbw > 0, pfvc > 0, !is.na(sofa_total), !is.na(sf10)) %>%
  mutate(l_vt = log(tidal_volume_set), l_vtpbw = log(vtpbw), l_ratio = log(pbwpfvc), l_pbw = log(pbw),
         l_pfvc = log(pfvc), l_vtpfvc = log(vtpfvc), inv_pfvc = 1 / pfvc)
message("4k frame (positive VT/PBW, PBW/PFVC, PBW and PFVC; SOFA and SF recorded): ",
        nrow(cross_sectional), " -> ", nrow(sz), " patients")
sz_age <- c(linear = "age10", spline = "splines::ns(age_at_admission, 4)")
sz_base <- "sex_category + race_category + sofa_total + sf10"
sz_saturated_covariates <- "sofa_total + sf10"   # (A): no demographics (see the header)
sz_fit <- function(rhs, outcome) {
  if (outcome == "In-hospital mortality")
    glm(as.formula(paste("deceased ~", rhs)), data = sz, family = binomial)
  else survival::coxph(as.formula(paste("survival::Surv(surv_time, mortality_event_60) ~", rhs)),
                       data = sz %>% filter(!is.na(surv_time), surv_time > 0))
}
# each outcome runs only where it has at least NC_MIN_EVENTS deaths
sz_events <- c("In-hospital mortality" = sum(sz$deceased == 1, na.rm = TRUE),
               "60-day mortality" = sum(sz$mortality_event_60 == 1, na.rm = TRUE))
sz_outcomes <- names(sz_events)[sz_events >= NC_MIN_EVENTS]
sz_ok <- SUPPLEMENT && length(sz_outcomes) >= 1 && nrow(sz) >= SATURATED_MIN_PATIENTS

if (sz_ok) {
  # --- (A) the saturated log model + constraint tests ---------------------------------
  sz_wald <- function(b, V, w) { est <- sum(w * b); se <- sqrt(as.numeric(t(w) %*% V %*% w)); c(est = est, se = se, p = 2 * pnorm(-abs(est / se))) }
  size_saturated <- map_dfr(sz_outcomes, function(oc) {
    cov <- sz_saturated_covariates
    f_sat   <- sz_fit(paste("l_vt + l_pbw + l_pfvc +", cov), oc)
    f_pfvc  <- sz_fit(paste("l_vtpbw + l_pfvc +", cov), oc)          # b_VT + b_PBW = 0
    f_ratio <- sz_fit(paste("l_vtpbw + l_ratio +", cov), oc)         # b_VT + b_PBW + b_PFVC = 0 (scale invariance)
    f_strain<- sz_fit(paste("l_vtpfvc +", cov), oc)                  # b_VT + b_PFVC = 0 and b_PBW = 0
    terms <- c("l_vt", "l_pbw", "l_pfvc"); b <- coef(f_sat)[terms]; V <- vcov(f_sat)[terms, terms]
    cf <- summary(f_sat)$coefficients[terms, ]
    est <- if (inherits(f_sat, "coxph")) cf[, "coef"] else cf[, "Estimate"]
    se  <- if (inherits(f_sat, "coxph")) cf[, "se(coef)"] else cf[, "Std. Error"]
    lrt <- function(f0) { x <- 2 * (as.numeric(logLik(f_sat)) - as.numeric(logLik(f0))); c(x, attr(logLik(f_sat), "df") - attr(logLik(f0), "df")) }
    w_scale <- c(1, 1, 1); w_pfvc <- c(1, 1, 0)
    ws <- sz_wald(b, V, w_scale); wp <- sz_wald(b, V, w_pfvc)
    l_p <- lrt(f_pfvc); l_r <- lrt(f_ratio); l_s <- lrt(f_strain)
    bind_rows(
      tibble(row_type = "coefficient", term = terms,
             term_label = c("log VT at fixed PBW and PFVC (dose)", "log PBW at fixed VT and PFVC (label and height, no strain change)",
                            "log PFVC at fixed VT and PBW (strain error)"),
             estimate = exp(est), conf_low = exp(est - 1.96 * se), conf_high = exp(est + 1.96 * se), std_error = se,
             p_value = cf[, ncol(cf)]),
      tibble(row_type = "constraint", term = c("b_VT + b_PBW + b_PFVC = 0", "b_VT + b_PBW = 0"),
             term_label = c("scale invariance (only dimensionless ratios matter; the ratio model)",
                            "VT enters only as VT/PBW (the PFVC model)"),
             estimate = exp(c(ws["est"], wp["est"])), conf_low = exp(c(ws["est"] - 1.96 * ws["se"], wp["est"] - 1.96 * wp["se"])),
             conf_high = exp(c(ws["est"] + 1.96 * ws["se"], wp["est"] + 1.96 * wp["se"])), std_error = c(ws["se"], wp["se"]),
             p_value = c(ws["p"], wp["p"]),
             lrt_chi2 = c(l_r[1], l_p[1]), lrt_df = c(l_r[2], l_p[2]), lrt_p = pchisq(c(l_r[1], l_p[1]), c(l_r[2], l_p[2]), lower.tail = FALSE)),
      tibble(row_type = "constraint", term = "b_PBW = 0 and b_VT + b_PFVC = 0", term_label = "only strain VT/PFVC matters (the strain model)",
             lrt_chi2 = l_s[1], lrt_df = l_s[2], lrt_p = pchisq(l_s[1], l_s[2], lower.tail = FALSE))) %>%
      mutate(outcome = oc, adjustment = paste("unadjusted:", sz_saturated_covariates),
             estimate_type = if (inherits(f_sat, "coxph")) "HR" else "OR",
             n = model_patients(f_sat), n_events = model_events(f_sat), aic_saturated = AIC(f_sat), .before = 1)
  }) %>% mutate(scale = "per log unit (x1.1 = +10%); constraint rows: exp(sum of coefficients), 1 = constraint holds", site = site_name)
  write_out(size_saturated, "size_saturated_log_model")

  # --- (B) functional-form ladder for the size term -------------------------------------
  # One size term per model: a form holding log PBW beside log PBW/PFVC would put log PBW
  # and log PFVC together with the demographics, which is not identified (see (A)).
  sz_forms <- c("PFVC (linear)" = "pfvc", "log PFVC" = "l_pfvc", "1/PFVC" = "inv_pfvc",
                "PBW/PFVC (linear)" = "pbwpfvc", "log PBW/PFVC" = "l_ratio")
  size_form <- map_dfr(sz_outcomes, function(oc) map_dfr(names(sz_age), function(af) {
    cov <- paste(sz_age[[af]], "+", sz_base)
    fits <- map(sz_forms, ~ sz_fit(paste("vtpbw +", .x, "+", cov), oc))
    aics <- map_dbl(fits, AIC)
    tibble(outcome = oc, age_form = af, size_term = names(sz_forms), rhs = paste("vtpbw +", unname(sz_forms)),
           AIC = aics, delta_AIC_vs_linear_pfvc = aics - aics[["PFVC (linear)"]],
           n = map_dbl(fits, model_patients))
  })) %>% mutate(site = site_name)
  write_out(size_form, "size_functional_form")

  cat("\n--- 4k(A) saturated log model (per log unit), demographic-unadjusted ---\n")
  print(as.data.frame(size_saturated %>% filter(row_type == "coefficient") %>%
          transmute(outcome, term_label, est = sprintf("%.2f [%.2f, %.2f]", estimate, conf_low, conf_high))), row.names = FALSE)
  cat("--- constraint tests (exp(sum) with CI; Wald p; LRT p) ---\n")
  print(as.data.frame(size_saturated %>% filter(row_type == "constraint") %>%
          transmute(outcome, term_label,
                    exp_sum = ifelse(is.na(estimate), NA, sprintf("%.2f [%.2f, %.2f]", estimate, conf_low, conf_high)),
                    wald_p = signif(p_value, 2), lrt_p = signif(lrt_p, 2))), row.names = FALSE)
  cat("--- 4k(B) functional form of the size term (delta AIC vs linear PFVC; negative = better) ---\n")
  print(as.data.frame(size_form %>% transmute(outcome, age_form, size_term, dAIC = round(delta_AIC_vs_linear_pfvc, 1))),
        row.names = FALSE)
} else {
  if (SUPPLEMENT) message("4k skipped: no outcome with >= ", NC_MIN_EVENTS, " deaths, or fewer than ",
                          SATURATED_MIN_PATIENTS, " complete patients in the analytic cohort")
}

# =============================================================================
# 4l. Figure 2: the strain the protocol delivers inside the band
# =============================================================================
# VT/PFVC (% of predicted FVC) = VT/PBW (mL/kg) x PBW/PFVC (kg/L) / 10, so in logs the
# delivered strain is the clinician's dose plus the label's mis-sizing:
#   log VT/PFVC = log VT/PBW + log PBW/PFVC - log 10
#   Var(log VT/PFVC) = Var(log VT/PBW) + Var(log PBW/PFVC) + 2 Cov
# (A) the distribution of VT/PFVC inside the 6-8 mL/kg band, by sex, race, age band
#     and height band, as histograms on fixed 0.5-point bins (tails clamped into the
#     edge bins) so they sum across sites; the 11% line (ARMA's low-VT arm near its
#     75th percentile) is drawn centrally.
# (B) the variance decomposition, exported as moments (n, means, variances,
#     covariance) so the pooled decomposition is exact: pooled variance is the
#     within-site variance plus the spread of the site means.
VTPFVC_BIN_EDGES <- seq(4, 25, by = 0.5)
# The 6-8 mL/kg band itself is applied by the cohort build (the analytic cohort's
# inclusion); this filter only drops rows whose logs are undefined.
dose_band <- cross_sectional %>%
  filter(vtpbw > 0, pbwpfvc > 0, vtpfvc > 0) %>%
  mutate(l_vtpbw = log(vtpbw), l_ratio = log(pbwpfvc), l_vtpfvc = log(vtpfvc))
message("4l frame (positive VT/PBW, PBW/PFVC and VT/PFVC): ",
        nrow(cross_sectional), " -> ", nrow(dose_band), " patients")
stopifnot(max(abs(dose_band$l_vtpfvc - (dose_band$l_vtpbw + dose_band$l_ratio - log(10)))) < 1e-6)
dose_groups <- bind_rows(
  dose_band %>% transmute(group_type = "overall", group_value = "all", value = vtpfvc),
  dose_band %>% transmute(group_type = "sex", group_value = as.character(sex_category), value = vtpfvc),
  dose_band %>% transmute(group_type = "race", group_value = as.character(race_category), value = vtpfvc),
  dose_band %>% transmute(group_type = "age_bin",
                          group_value = as.character(cut(age_at_admission, DOSE_AGE_BREAKS, right = FALSE)),
                          value = vtpfvc),
  dose_band %>% transmute(group_type = "height_bin",
                          group_value = as.character(cut(height_cm, DOSE_HEIGHT_BREAKS, right = FALSE)),
                          value = vtpfvc)) %>%
  filter(!is.na(group_value))
dose_histograms <- dose_groups %>%
  mutate(value = pmin(pmax(value, min(VTPFVC_BIN_EDGES)), max(VTPFVC_BIN_EDGES) - 1e-9),
         bin_i = findInterval(value, VTPFVC_BIN_EDGES, rightmost.closed = TRUE)) %>%
  count(group_type, group_value, bin_i, name = "count") %>%
  transmute(site = site_name, group_type, group_value, bin_left = VTPFVC_BIN_EDGES[bin_i],
            bin_right = VTPFVC_BIN_EDGES[bin_i + 1], count)
write_out(dose_histograms, "dose_vtpfvc_histograms")

dose_moments <- function(d, group_type, group_value) tibble(
  group_type = group_type, group_value = group_value, n = nrow(d),
  mean_log_vtpbw = mean(d$l_vtpbw), mean_log_ratio = mean(d$l_ratio),
  var_log_vtpbw = var(d$l_vtpbw), var_log_ratio = var(d$l_ratio), cov_log_vtpbw_ratio = cov(d$l_vtpbw, d$l_ratio))
dose_decomposition <- bind_rows(
  dose_moments(dose_band, "overall", "all"),
  map_dfr(c("sex_category", "race_category"), function(g)
    map_dfr(sort(unique(as.character(dose_band[[g]]))), function(v)
      dose_moments(dose_band[as.character(dose_band[[g]]) == v, ], sub("_category$", "", g), v)))) %>%
  mutate(var_log_vtpfvc = var_log_vtpbw + var_log_ratio + 2 * cov_log_vtpbw_ratio,
         share_clinician = var_log_vtpbw / var_log_vtpfvc,
         share_missizing = var_log_ratio / var_log_vtpfvc,
         share_covariance = 2 * cov_log_vtpbw_ratio / var_log_vtpfvc,
         site = site_name, .before = 1)
write_out(dose_decomposition, "dose_variance_decomposition",
          group_estimates = c("mean_log_vtpbw", "mean_log_ratio", "var_log_vtpbw", "var_log_ratio", "cov_log_vtpbw_ratio",
                              "var_log_vtpfvc", "share_clinician", "share_missizing", "share_covariance"))
with(dose_decomposition %>% filter(group_type == "overall"),
     message(sprintf("4l: VT/PFVC variance inside the band: %.0f%% mis-sizing, %.0f%% clinician, %.0f%% covariance (n = %d)",
                     100 * share_missizing, 100 * share_clinician, 100 * share_covariance, n)))

message("All outputs saved to: ", final_dir)
message("03_vt_pfvc_vs_vt_pbw complete.")
