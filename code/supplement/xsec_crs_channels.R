# =============================================================================
# Supplement (cross-sectional): does measured compliance scale like predicted FVC,
# input by input?
# =============================================================================
# Respiratory-system compliance (Crs = VT / driving pressure) measures how much
# volume the lung and chest wall take per unit pressure, and in a healthy lung it
# scales with lung size. If PFVC tracks lung size, log Crs rises one-for-one with
# log PFVC: an exponent of 1. Adjusted for age, sex and race (section 4), that
# exponent is identified by height alone. This script asks the same question input
# by input, and against PBW.
#
# 1. Channels. GLI-2012 log PFVC is, to a small remainder, a sum of a height piece,
#    an age curve, a sex shift and a race shift (pfvc_channels() in
#    lib/biotrauma_grid.R, each in log-PFVC units). log Crs is regressed on the four
#    pieces at once, so each coefficient is the Crs exponent through that input.
#    Stated before the data:
#      height, sex, race   the lung-size inputs: exponents near 1, and equal
#      age                 no directional prediction. GLI FVC falls with age, and
#                          on one reading of strain the usable tidal range (FVC
#                          limited, as residual volume rises) falls with it; on
#                          another the aerated end-expiratory volume at ZEEP is
#                          preserved. Bedside Crs also mixes a looser lung with a
#                          stiffer chest wall as age rises. Reported as it comes.
#    Tests: height = sex = race (Wald, 2 df); each piece against 1; all four equal
#    (3 df, for reference).
#
# 2. Head-to-head (Claim 3). log Crs on log PFVC against log Crs on log PBW, with
#    identical covariates and no demographics (the exposures are the demographic
#    scalings being compared): AIC and each exponent. Height moves PBW and PFVC
#    nearly in proportion, so the two models differ where the formulas part: short
#    women, where Devine's height elasticity (2.8 to 3.4) departs most from GLI's
#    (about 2.3). The head-to-head is repeated in women shorter than the median woman.
#    log PBW and log PFVC are never entered together. A third exposure, PFVC at age
#    25 (GLI's height, sex and race scaling without its age decline; script 03's
#    pfvc_age25), and a second version of every model with ns(age, 4) added, separate
#    the formulas' structural scaling from GLI's age term: they ask whether PFVC and
#    PBW differ once age is held fixed, since Crs need not follow the age piece.
#
# 2b. Specific elastance (Ers x predicted size), in sections 1 and 2b only. Stress
#    = specific elastance x strain, so the two are interchangeable only where specific
#    elastance is constant. Section 1 regresses it on the four GLI pieces beside Crs:
#    its exponent through a piece is 1 minus that piece's Crs exponent, tested
#    against 0, and a non-zero value says the formula's predicted size difference and
#    the pressure per unit of relative distension part company through that input.
#    Age is where a loss of elastic recoil would show. Section 2b compares its spread
#    across patients with Ers scaled by PFVC and by PFVC at age 25 (PBW is not scaled
#    here).
#
# 2c. Reference lung volumes (sensitivity for the strain denominator). The
#    head-to-head again, with three other predicted volumes beside PBW, PFVC and PFVC
#    at age 25: alveolar volume (GLI 2017, close to TLC and nearly flat with age),
#    TLC (GLI 2021 static lung volume; FRC is not used: it rises with age). FVC falls about
#    a third from 40 to 80, TLC and alveolar volume a few percent, so the age
#    behaviour is what separates them. All on one sample (age <= 80, the GLI 2021
#    limit, every volume present). Those equations come from people of European
#    ancestry with no race term: White patients are the primary stratum, everyone
#    else a pre-specified second stratum, both decided before any real-site run.
#    2d: normalised elastance (Ers x each denominator) against age on the same
#    samples: its change per decade and its median by age band.
#    2e: the same on dynamic pressures (peak minus PEEP) beside the plateau on the
#    same patients, the dynamic-compliance head-to-head, and the resistive pressure
#    (peak minus plateau, volume control) against age and predicted RV.
#
# 3. Height elasticity by sex: d log Crs / d log height within each sex, beside
#    GLI's height elasticity (2.41 men, 2.26 women) and Devine's at the sex's median
#    height (a line with an intercept, so its elasticity falls as height rises).
#
# 4. The figure's model on the log scale: log Crs on log PFVC with ns(age, 4), sex and
#    race, the height-identified exponent.
#
# 5. Placebo formulas: log Crs on GLI's indices, on PBW and on 500 random weightings
#    of the same inputs, beside the best weighting the inputs allow (section 5 below).
#
# Covariates in every model: log SF, SOFA, PEEP (compliance depends on the volume
# PEEP holds), BMI (Crs includes the chest wall; BMI enters because the outcome is
# a pressure-derived measure). Sample: the plateau-measured index timepoint
# (pressures are never forward-filled). QC removes driving pressures below 5 cmH2O,
# the floor of the LRM paper, and compliances above 150 (cohort/quality_checks.R), so
# no separate driving-pressure sensitivity is fitted. A model that warns stops the
# script.
#
# Inputs : intermediate/analysis_cross_sectional.parquet (script 03); with
#          PBWPFVC_VTPBW_GATE=0 (the runner's second pass) the ungated cohort's table
# Outputs: final/supplement/ (final/ungated/supplement/ when ungated)
#   crs_channels_estimates_{site}.csv   every exponent: model, term, estimate, SE,
#                                       CI, p, the value predicted before the data;
#                                       the specific-elastance rows carry their own
#                                       null (0) and the spread of log(Ers x size)
#   crs_channels_tests_{site}.csv       Wald tests of the channels, AIC head-to-head
#   crs_channels_placebo_{site}.csv     section 5: GLI's indices, PBW, PFVC at 25, the
#                                       oracle and 500 placebo formulas, each by
#                                       partial R2 for log Crs
#   crs_channels_{site}.pdf             channel exponents, head-to-head, height
#                                       elasticity by sex
# Usage: uvr run code/supplement/xsec_crs_channels.R
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(arrow)
  library(splines)
  library(patchwork)
  library(here)
})

options(width = 220)
source("utils/config.R")
source(file.path("code", "lib", "masking.R"))   # every exported table is masked (lib/masking.R)
write_csv <- function(x, file, ...) write_masked_csv(x, file, site_min_cell(config))
site_name <- config$site_name
final_dir <- final_dir_for("supplement")
source(here("code", "lib", "biotrauma_grid.R"))   # pfvc_channels(), CHANNELS, channels_equal_p()

# minimum patients in the analysis sample, and in each subgroup (short women, each sex):
# the CLIF minimum-count standard
MIN_PATIENTS <- 100
MIN_SUBGROUP_PATIENTS <- 50
# section 2c: the reference lung volumes, their age limit (GLI 2021 static volumes
# stop at 80) and the race strata they are read in
REFERENCE_EXPOSURES <- c(PBW = "log_pbw", PFVC = "log_pfvc", `PFVC at age 25` = "log_pfvc25",
                         `alveolar volume (GLI 2017)` = "log_pva", `TLC (GLI 2021)` = "log_ptlc")   # FRC dropped (2026-12-10): it rises with age
REFERENCE_MAX_AGE <- 80
# section 2d: age bands for the normalised-elastance medians
ELASTANCE_AGE_BANDS <- c(18, 40, 50, 60, 70, 81)
REFERENCE_STRATA <- list(White = function(race) race == "WHITE", `not White` = function(race) race != "WHITE")
GLI_HEIGHT_ELASTICITY <- c(Male = 2.41, Female = 2.26)
OKABE_ITO <- c(height = "#0072B2", age = "#E69F00", sex = "#009E73", race = "#CC79A7",
               PFVC = "#0072B2", PBW = "#D55E00")

# a model that warns stops the script (no silent fallback)
fit_strict <- function(expr) withCallingHandlers(expr, warning = function(w)
  stop("model warning, stopping: ", conditionMessage(w), call. = FALSE))

# =============================================================================
# Data: the plateau-measured index timepoint
# =============================================================================
mechanics_all <- read_parquet(file.path(config$output_dir, paste0("analysis_cross_sectional", config$cs_suffix, ".parquet"))) %>%
  filter(!is.na(crs), crs > 0, !is.na(dp), dp > 0) %>%
  filter(!is.na(pfvc), pfvc > 0, !is.na(pfvc_age25), pfvc_age25 > 0, !is.na(pbw), pbw > 0, !is.na(height_cm), !is.na(age_at_admission),
         !is.na(sex_category), !is.na(race_category), !is.na(sf_ratio), sf_ratio > 0,
         !is.na(sofa_total), !is.na(peep_set), !is.na(bmi)) %>%
  mutate(sex_category  = factor(sex_category, levels = c("Male", "Female")),
         race_category = factor(race_category, levels = c("WHITE", "BLACK", "OTHER")),
         age10 = age_at_admission / 10,
         log_crs = log(crs), log_pfvc = log(pfvc), log_pfvc25 = log(pfvc_age25), log_pbw = log(pbw),
         log_height = log(height_cm), log_sf = log(sf_ratio),
         # specific elastance: Ers x the predicted size, the pressure it takes to
         # double the lung's volume. log Espec = log Ers + log PFVC = log PFVC - log Crs
         # (plus the constant that carries Crs from mL to L), so its exponent through a
         # GLI piece is 1 minus that piece's Crs exponent (a piece moves log PFVC by one
         # unit and log Crs by its exponent), and the two models are one model read two
         # ways, up to the small GLI remainder. Both are fitted, because the test
         # differs: a Crs
         # exponent of 1 is the same statement as an Espec exponent of 0, and the
         # second is the one a reader weighs against "specific elastance is constant".
         log_espec = log(ers * pfvc), log_espec25 = log(ers * pfvc_age25),
         # the reference lung volumes of section 2c (script 03; NA outside their ages)
         log_pva = log(pva), log_ptlc = log(ptlc))
if (nrow(mechanics_all) < MIN_PATIENTS)
  stop("fewer than ", MIN_PATIENTS, " patients with a measured plateau and every covariate")
SAMPLES <- list(`all plateau-measured` = mechanics_all)
message(sprintf("=== xsec_crs_channels, %s: %d plateau-measured patients ===", site_name, nrow(mechanics_all)))

COVARIATES <- "log_sf + sofa_total + peep_set + bmi"
DEMOGRAPHICS <- "ns(age10, 4) + sex_category + race_category"
coef_rows <- function(fit, terms, model, sample_label, predicted = NA_real_) {
  b <- coef(fit)[terms]; se <- sqrt(diag(vcov(fit))[terms])
  tibble(sample = sample_label, model = model, term = terms, estimate = unname(b), se = unname(se),
         lo = estimate - 1.96 * se, hi = estimate + 1.96 * se, p = 2 * pnorm(-abs(estimate / se)),
         predicted = predicted, n_patients = nobs(fit))
}
wald <- function(fit, contrast_matrix, rhs, test_label, sample_label) {
  b <- coef(fit)[colnames(contrast_matrix)]; V <- vcov(fit)[colnames(contrast_matrix), colnames(contrast_matrix)]
  d <- contrast_matrix %*% b - rhs
  stat <- as.numeric(t(d) %*% solve(contrast_matrix %*% V %*% t(contrast_matrix)) %*% d)
  tibble(sample = sample_label, test = test_label, statistic = stat, df = nrow(contrast_matrix),
         p = pchisq(stat, nrow(contrast_matrix), lower.tail = FALSE), n_patients = nobs(fit))
}

analyse_sample <- function(dat, sample_label) {
  estimates <- list(); tests <- list()

  # ---- 1. channels: log Crs, and log specific elastance, on the four GLI pieces of
  #        log PFVC. Compliance answers "does the formula's predicted size difference
  #        show up at the bedside?" (exponent 1 = proportional); specific elastance
  #        answers "does the pressure per unit of relative distension differ by group?"
  #        (exponent 0 = constant specific elastance, so stress tracks strain through
  #        that input). Stress = specific elastance x strain, so an input with a
  #        non-zero Espec exponent breaks the proportionality between them.
  pieces <- bind_cols(dat, pfvc_channels(dat, "log_pfvc"))
  size_channels <- c("ch_height", "ch_sex", "ch_race")
  OUTCOMES <- tribble(
    ~outcome,            ~model,            ~null_value, ~scale,
    "log_crs",           "channels",        1,           "exponent of log Crs (1 = proportional to predicted FVC)",
    "log_espec",         "espec channels",  0,           "exponent of log specific elastance (0 = constant specific elastance)")
  channel_fits <- list()
  for (row_i in seq_len(nrow(OUTCOMES))) {
    outcome <- OUTCOMES$outcome[row_i]; model_label <- OUTCOMES$model[row_i]; null_value <- OUTCOMES$null_value[row_i]
    fit <- fit_strict(lm(as.formula(paste(outcome, "~", paste(CHANNELS, collapse = " + "), "+", COVARIATES)), data = pieces))
    channel_fits[[model_label]] <- fit
    estimates[[model_label]] <- coef_rows(fit, CHANNELS, model_label, sample_label,
                                          predicted = if (null_value == 1) c(1, NA, 1, 1) else c(0, NA, 0, 0)) %>%
      mutate(term = sub("^ch_", "", term), channel_sd = sapply(pieces[CHANNELS], sd), scale = OUTCOMES$scale[row_i])
    tests[[model_label]] <- bind_rows(
      wald(fit, rbind(c(1, -1, 0), c(1, 0, -1)) %>% `colnames<-`(size_channels), c(0, 0),
           paste0(model_label, ": height = sex = race (the lung-size inputs agree)"), sample_label),
      map_dfr(CHANNELS, ~ wald(fit, matrix(1, 1, 1, dimnames = list(NULL, .x)), null_value,
                               sprintf("%s: %s exponent = %g", model_label, sub("^ch_", "", .x), null_value), sample_label)),
      tibble(sample = sample_label, test = paste0(model_label, ": all four equal (height, age, sex, race)"),
             statistic = NA_real_, df = 3, p = channels_equal_p(coef(fit)[CHANNELS], vcov(fit)[CHANNELS, CHANNELS]),
             n_patients = nobs(fit)))
  }
  channel_fit <- channel_fits[["channels"]]

  # ---- 2. head-to-head: log PFVC against log PBW, identical covariates, no demographics
  # three exposures, each on its own, against PBW: PFVC; PFVC at age 25 (GLI's height,
  # sex and race scaling with its age decline removed, script 03's pfvc_age25); PBW.
  # Fitted without demographics, and again with ns(age, 4) in every model, which asks
  # whether the formulas differ once age is held fixed: a Crs that follows PFVC's
  # height piece but not its age piece would favour PBW without the age spline.
  H2H_EXPOSURES <- c(PFVC = "log_pfvc", `PFVC at age 25` = "log_pfvc25", PBW = "log_pbw")
  # specific elastance under the two PFVC scalings (section 2b; no PBW version): which
  # makes Ers x size most nearly constant across patients (the Chiumello reading of a
  # correct normaliser)
  ESPEC_EXPOSURES <- c(PFVC = "log_espec", `PFVC at age 25` = "log_espec25")
  head_to_head <- function(sub_dat, subgroup, age_adjusted) {
    label <- paste0("head-to-head, ", subgroup, if (age_adjusted) ", age spline in every model" else "")
    fits <- map(H2H_EXPOSURES, function(exposure)
      fit_strict(lm(as.formula(paste("log_crs ~", exposure, "+", if (age_adjusted) "ns(age10, 4) +", COVARIATES)), data = sub_dat)))
    list(estimates = imap_dfr(fits, ~ coef_rows(.x, H2H_EXPOSURES[[.y]], label, sample_label, 1) %>% mutate(exposure = .y)),
         tests = imap_dfr(fits[names(fits) != "PBW"], ~ tibble(
           sample = sample_label, test = paste0(label, ": AIC, ", .y, " minus PBW (< 0 favours ", .y, ")"),
           statistic = AIC(.x) - AIC(fits$PBW), df = NA_real_, p = NA_real_, n_patients = nobs(.x))))
  }
  female_median_height <- median(dat$height_cm[dat$sex_category == "Female"])
  short_women <- dat %>% filter(sex_category == "Female", height_cm < female_median_height)
  short_women_label <- sprintf("women shorter than %.0f cm", female_median_height)
  h2h <- list(head_to_head(dat, "everyone", FALSE), head_to_head(dat, "everyone", TRUE),
              if (nrow(short_women) >= MIN_SUBGROUP_PATIENTS) head_to_head(short_women, short_women_label, FALSE),
              if (nrow(short_women) >= MIN_SUBGROUP_PATIENTS) head_to_head(short_women, short_women_label, TRUE))
  estimates$head_to_head <- map_dfr(compact(h2h), "estimates")
  tests$head_to_head <- map_dfr(compact(h2h), "tests")

  # ---- 2c. reference lung volumes: which predicted volume does measured compliance
  #      follow? The same head-to-head with the reference volumes (header, 2c), on
  #      one sample so the AICs compare: patients aged
  #      REFERENCE_MAX_AGE or younger with every volume. Those equations come from
  #      people of European ancestry and have no race term, so the primary stratum is
  #      White patients and the rest are a pre-specified second stratum.
  reference_rows <- imap(REFERENCE_STRATA, function(in_stratum, stratum) {
    sub_dat <- dat %>% filter(age_at_admission <= REFERENCE_MAX_AGE, in_stratum(race_category),
                              if_all(all_of(unname(REFERENCE_EXPOSURES)), is.finite))
    if (nrow(sub_dat) < MIN_SUBGROUP_PATIENTS) {
      message("reference volumes, ", stratum, ": ", nrow(sub_dat), " patients, fewer than ", MIN_SUBGROUP_PATIENTS, "; skipped")
      return(NULL)
    }
    map(c(FALSE, TRUE), function(age_adjusted) {
      label <- paste0("reference volumes, ", stratum, ", age <= ", REFERENCE_MAX_AGE,
                      if (age_adjusted) ", age spline in every model" else "")
      fits <- map(REFERENCE_EXPOSURES, function(exposure)
        fit_strict(lm(as.formula(paste("log_crs ~", exposure, "+", if (age_adjusted) "ns(age10, 4) +", COVARIATES)), data = sub_dat)))
      list(estimates = imap_dfr(fits, ~ coef_rows(.x, REFERENCE_EXPOSURES[[.y]], label, sample_label, 1) %>% mutate(exposure = .y)),
           tests = imap_dfr(fits[names(fits) != "PBW"], ~ tibble(
             sample = sample_label, test = paste0(label, ": AIC, ", .y, " minus PBW (< 0 favours ", .y, ")"),
             statistic = AIC(.x) - AIC(fits$PBW), df = NA_real_, p = NA_real_, n_patients = nobs(.x))))
    })
  }) %>% compact() %>% list_flatten()
  estimates$reference_volumes <- map_dfr(reference_rows, "estimates")
  tests$reference_volumes <- map_dfr(reference_rows, "tests")

  # ---- 2d. normalised elastance against age, under each denominator: Ers x V on the
  #      same samples. log(Ers x V) = log Ers + log V, and V is a fixed function of
  #      age, height, sex (and race for GLI 2012), so each slope is measured Ers's age
  #      slope plus the denominator's own; they differ only through V. Reported as the
  #      change per decade of age (log scale, with the covariates), and as the median
  #      of Ers x V in each age band relative to the youngest band (unit-free, since
  #      PBW is in kg and the rest in litres). A flat slope means the denominator
  #      absorbs age's effect on measured elastance.
  estimates$normalised_elastance_age <- imap_dfr(REFERENCE_STRATA, function(in_stratum, stratum) {
    sub_dat <- dat %>% filter(age_at_admission <= REFERENCE_MAX_AGE, in_stratum(race_category),
                              if_all(all_of(unname(REFERENCE_EXPOSURES)), is.finite)) %>%
      mutate(age_band = cut(age_at_admission, ELASTANCE_AGE_BANDS, right = FALSE))
    if (nrow(sub_dat) < MIN_SUBGROUP_PATIENTS) return(NULL)
    imap_dfr(REFERENCE_EXPOSURES, function(log_volume, denominator) {
      sub_dat <- sub_dat %>% mutate(log_normalised = log(ers) + .data[[log_volume]])
      fit <- fit_strict(lm(as.formula(paste("log_normalised ~ age10 +", COVARIATES)), data = sub_dat))
      band_medians <- sub_dat %>% group_by(age_band) %>%
        summarise(n_band = n(), median_normalised = median(exp(log_normalised)), .groups = "drop") %>%
        mutate(relative_to_youngest_band = median_normalised / first(median_normalised))
      coef_rows(fit, "age10", paste0("normalised elastance by age, ", stratum, ", age <= ", REFERENCE_MAX_AGE),
                sample_label) %>%
        mutate(exposure = denominator, scale = "change in log(Ers x denominator) per decade of age, with the covariates",
               age_band_relative = paste0(band_medians$age_band, " ", sprintf("%.2f", band_medians$relative_to_youngest_band),
                                          " (n ", band_medians$n_band, ")", collapse = "; "))
    })
  })

  # ---- 2e. the same reads on dynamic pressures. The plateau is taken during an
  #      end-inspiratory hold; during ordinary breathing, flow and gas trapping could
  #      make the volume a breath uses differ from what the hold shows, increasingly
  #      with age. Peak minus PEEP (the dynamic driving pressure) carries the
  #      resistive pressure as well, peak minus plateau. On the patients of 2c with a
  #      peak at least as high as the plateau:
  #        normalised elastance by age, static (plateau) and dynamic (peak), under
  #          each denominator, on the same patients
  #        the head-to-head with dynamic compliance, VT / (peak - PEEP), beside
  #          static compliance on the same patients
  #        the resistive pressure against age and against predicted RV (GLI 2021),
  #          volume control only, with VT and the set rate (flow is not recorded, so
  #          a higher resistive pressure and a faster flow cannot be told apart)
  #      Peak pressure depends on the mode, hence volume control for the resistive read.
  dynamic_rows <- imap(REFERENCE_STRATA, function(in_stratum, stratum) {
    sub_dat <- dat %>% filter(age_at_admission <= REFERENCE_MAX_AGE, in_stratum(race_category),
                              if_all(all_of(unname(REFERENCE_EXPOSURES)), is.finite),
                              is.finite(peak_inspiratory_pressure_obs), peak_inspiratory_pressure_obs >= plateau_pressure_obs) %>%
      mutate(ers_dynamic = 1000 * (peak_inspiratory_pressure_obs - peep_set) / tidal_volume_set,
             log_crs_dynamic = log(tidal_volume_set / (peak_inspiratory_pressure_obs - peep_set)),
             resistive_pressure = peak_inspiratory_pressure_obs - plateau_pressure_obs)
    message("dynamic pressures, ", stratum, ": ", nrow(sub_dat), " patients with a peak >= plateau (",
            sum(sub_dat$mp_mode_class == "vcv", na.rm = TRUE), " in volume control)")
    if (nrow(sub_dat) < MIN_SUBGROUP_PATIENTS) return(NULL)
    label_tail <- paste0(stratum, ", age <= ", REFERENCE_MAX_AGE, ", peak recorded")
    elastance_by_age <- imap_dfr(c(static = "ers", dynamic = "ers_dynamic"), function(elastance, kind)
      imap_dfr(REFERENCE_EXPOSURES, function(log_volume, denominator) {
        fit <- fit_strict(lm(as.formula(paste0("log(", elastance, ") + ", log_volume, " ~ age10 + ", COVARIATES)), data = sub_dat))
        coef_rows(fit, "age10", paste0("normalised ", kind, " elastance by age, ", label_tail), sample_label) %>%
          mutate(exposure = denominator, scale = paste("change in log(", kind, "Ers x denominator) per decade of age, with the covariates"))
      }))
    head_to_head_dynamic <- map(c(FALSE, TRUE), function(age_adjusted) {
      map(c(static = "log_crs", dynamic = "log_crs_dynamic"), function(outcome) {
        label <- paste0("reference volumes, ", if (outcome == "log_crs") "static" else "dynamic", " compliance, ", label_tail,
                        if (age_adjusted) ", age spline in every model" else "")
        fits <- map(REFERENCE_EXPOSURES, function(exposure)
          fit_strict(lm(as.formula(paste(outcome, "~", exposure, "+", if (age_adjusted) "ns(age10, 4) +", COVARIATES)), data = sub_dat)))
        list(estimates = imap_dfr(fits, ~ coef_rows(.x, REFERENCE_EXPOSURES[[.y]], label, sample_label, 1) %>% mutate(exposure = .y)),
             tests = imap_dfr(fits[names(fits) != "PBW"], ~ tibble(
               sample = sample_label, test = paste0(label, ": AIC, ", .y, " minus PBW (< 0 favours ", .y, ")"),
               statistic = AIC(.x) - AIC(fits$PBW), df = NA_real_, p = NA_real_, n_patients = nobs(.x))))
      })
    }) %>% list_flatten()
    volume_control <- sub_dat %>% filter(mp_mode_class == "vcv", !is.na(resp_rate_set)) %>%
      mutate(log_prv = log(suppressWarnings(rspiro::pred_GLIvol(age_at_admission, height_cm / 100,
                                                                if_else(sex_category == "Male", 1, 2), "RV"))),
             log_vt = log(tidal_volume_set))
    resistive <- if (nrow(volume_control) >= MIN_SUBGROUP_PATIENTS) {
      by_age <- fit_strict(lm(as.formula(paste("resistive_pressure ~ age10 + log_vt + resp_rate_set +", COVARIATES)), data = volume_control))
      # predicted RV is a fixed function of age, height and sex, so with height and sex
      # held this is age re-expressed on the RV scale
      by_rv <- fit_strict(lm(as.formula(paste("resistive_pressure ~ log_prv + log_height + sex_category + log_vt + resp_rate_set +", COVARIATES)),
                             data = volume_control))
      bind_rows(coef_rows(by_age, "age10", paste0("resistive pressure (peak - plateau), volume control, ", label_tail), sample_label) %>%
                  mutate(scale = "cmH2O per decade of age, with VT, set rate and the covariates"),
                coef_rows(by_rv, "log_prv", paste0("resistive pressure (peak - plateau), volume control, ", label_tail), sample_label) %>%
                  mutate(scale = "cmH2O per log unit of predicted RV (GLI 2021), with log height, sex, VT, set rate and the covariates"))
    }
    list(estimates = bind_rows(elastance_by_age, map_dfr(head_to_head_dynamic, "estimates"), resistive),
         tests = map_dfr(head_to_head_dynamic, "tests"))
  }) %>% compact()
  estimates$dynamic_pressures <- map_dfr(dynamic_rows, "estimates")
  tests$dynamic_pressures <- map_dfr(dynamic_rows, "tests")

  # ---- 2b. is specific elastance more nearly constant under one scaling than the other?
  #      The spread of log(Ers x size) across patients, and its residual spread after the
  #      covariates: a smaller spread means the normaliser leaves less unexplained
  #      variation in the pressure per unit of relative distension.
  estimates$espec_spread <- imap_dfr(ESPEC_EXPOSURES, function(column, label) {
    fit <- fit_strict(lm(as.formula(paste(column, "~", COVARIATES)), data = dat))
    tibble(sample = sample_label, model = "specific elastance spread", term = label,
           estimate = sd(dat[[column]]), se = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
           predicted = NA_real_, n_patients = nrow(dat), residual_sd = sd(resid(fit)),
           scale = "SD of log specific elastance (smaller = the scaling leaves less unexplained)")
  })

  # ---- 3. height elasticity by sex, beside GLI's and Devine's
  estimates$height_by_sex <- map_dfr(c("Male", "Female"), function(sx) {
    sub_dat <- dat %>% filter(sex_category == sx)
    if (nrow(sub_dat) < MIN_SUBGROUP_PATIENTS) return(NULL)
    fit <- fit_strict(lm(as.formula(paste("log_crs ~ log_height + ns(age10, 4) + race_category +", COVARIATES)), data = sub_dat))
    median_height <- median(sub_dat$height_cm)
    # Devine: PBW = a + 2.3 (h/2.54 - 60), so d log PBW / d log h = (2.3 h / 2.54) / PBW
    devine_at_median <- (2.3 * median_height / 2.54) / (if_else(sx == "Male", 50, 45.5) + 2.3 * (median_height / 2.54 - 60))
    coef_rows(fit, "log_height", paste("height elasticity,", sx), sample_label) %>%
      mutate(gli_elasticity = GLI_HEIGHT_ELASTICITY[[sx]], devine_elasticity_at_median = devine_at_median,
             median_height_cm = median_height)
  })

  # ---- 4. the figure's model on the log scale: the height-identified exponent
  demo_fit <- fit_strict(lm(as.formula(paste("log_crs ~ log_pfvc +", DEMOGRAPHICS, "+", COVARIATES)), data = dat))
  estimates$demographic_adjusted <- coef_rows(demo_fit, "log_pfvc", "log PFVC + ns(age, 4), sex, race", sample_label, 1)

  list(estimates = bind_rows(estimates), tests = bind_rows(tests))
}
results <- imap(SAMPLES, analyse_sample)
estimates <- map_dfr(results, "estimates") %>% mutate(site = site_name)
tests <- map_dfr(results, "tests") %>% mutate(site = site_name)

message("\nExponents of Crs (per log unit; 1 = proportional scaling):")
print(as.data.frame(estimates %>% select(sample, model, term, estimate, lo, hi, p, predicted, n_patients) %>%
                      mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
message("\nTests:")
print(as.data.frame(tests %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
write_csv(estimates, file.path(final_dir, paste0("crs_channels_estimates_", site_name, ".csv")))
write_csv(tests, file.path(final_dir, paste0("crs_channels_tests_", site_name, ".csv")))

# =============================================================================
# 5. Placebo formulas: does GLI's weighting of the inputs predict compliance better
#    than other weightings of the same inputs?
# =============================================================================
# log Crs on one index plus COVARIATES (no demographics: they would absorb every
# index), for GLI's indices, for PBW and PFVC at age 25, for PLACEBO_N random
# weightings of the same inputs (placebo_formulas(), lib/biotrauma_grid.R), and for
# the best weighting the inputs allow: the oracle index, the inputs' fitted
# contribution in log Crs ~ inputs + COVARIATES, fitted on these same patients (so
# slightly flattered). Each index is per SD; read by its partial R2 for log Crs:
#   share of the oracle   the index's partial R2 over the oracle's: how much of the
#                         compliance the inputs can explain this weighting captures
#   percentile            its |z| among the placebos
#   residual              its z minus the z the placebos' age and height loadings
#                         predict: whether GLI's weighting does better than random
#                         weightings with the same age and height content, i.e.
#                         whether its sex and race terms (and the shape of its age
#                         and height terms) earn their place
# Stated before the data: compliance scales with lung size, so GLI log PFVC should
# sit in the top of the cloud, near the oracle, above log PBW (the head-to-head of
# section 2), and above the placebos with its loadings.
PLACEBO_N <- 500
placebo_inputs <- function(d) {
  m <- cbind(ns(d$age10, df = 4), female = as.numeric(d$sex_category == "Female"),
             black = as.numeric(d$race_category == "BLACK"), other = as.numeric(d$race_category == "OTHER"),
             log_height = log(d$height_cm))
  colnames(m)[1:4] <- paste0("age_spline_", 1:4)
  m
}
standardise <- function(x) (x - mean(x)) / sd(x)
oracle_inputs <- placebo_inputs(mechanics_all)
oracle_fit <- fit_strict(lm(as.formula(paste("log_crs ~ oracle_inputs +", COVARIATES)), data = mechanics_all))
oracle_index <- standardise(as.vector(oracle_inputs %*% coef(oracle_fit)[paste0("oracle_inputs", colnames(oracle_inputs))]))
crs_indices <- cbind(placebo_references(mechanics_all),
                     `log PBW (Devine)` = standardise(mechanics_all$log_pbw),
                     `log PFVC at age 25` = standardise(mechanics_all$log_pfvc25),
                     `oracle (best weighting of the inputs)` = oracle_index,
                     placebo_formulas(mechanics_all, PLACEBO_N)$indices(mechanics_all))
crs_placebo <- map_dfr(colnames(crs_indices), function(index_name) {
  index_value <- crs_indices[, index_name]
  fit <- fit_strict(lm(as.formula(paste("log_crs ~ index_value +", COVARIATES)), data = mechanics_all))
  b <- coef(summary(fit))["index_value", ]
  tibble(index = index_name, estimate = b[["Estimate"]], se = b[["Std. Error"]], z = b[["t value"]],
         partial_r2 = b[["t value"]]^2 / (b[["t value"]]^2 + df.residual(fit)),
         cor_age = cor(index_value, mechanics_all$age10), cor_log_height = cor(index_value, mechanics_all$log_height),
         n_patients = nobs(fit))
}) %>%
  mutate(kind = case_when(grepl("^placebo_", index) ~ "placebo", grepl("^oracle", index) ~ "oracle", TRUE ~ "reference"),
         share_of_oracle = partial_r2 / partial_r2[kind == "oracle"])
loading_fit <- lm(z ~ cor_age + cor_log_height, data = crs_placebo %>% filter(kind == "placebo"))
crs_placebo <- crs_placebo %>%
  mutate(z_predicted_by_loadings = predict(loading_fit, crs_placebo),
         residual = z - z_predicted_by_loadings,
         residual_sd_among_placebos = sigma(loading_fit),
         loadings_r2_among_placebos = summary(loading_fit)$r.squared,
         abs_z_percentile = if_else(kind != "placebo", map_dbl(abs(z), ~ mean(abs(z[kind == "placebo"]) < .x)), NA_real_),
         site = site_name, .before = 1)
write_csv(crs_placebo, file.path(final_dir, paste0("crs_channels_placebo_", site_name, ".csv")))
message("\nPlacebo formulas for log Crs (", PLACEBO_N, " placebos; partial R2, share of the oracle, |z| percentile):")
print(as.data.frame(crs_placebo %>% filter(kind != "placebo") %>%
                      transmute(index, estimate = signif(estimate, 3), z = signif(z, 3), partial_r2 = signif(partial_r2, 3),
                                share_of_oracle = signif(share_of_oracle, 3), abs_z_percentile,
                                residual = signif(residual, 3), cor_age = signif(cor_age, 2),
                                cor_log_height = signif(cor_log_height, 2))), row.names = FALSE)
message("Placebo |z|: median ", signif(median(abs(crs_placebo$z[crs_placebo$kind == "placebo"])), 3),
        ", 95th percentile ", signif(quantile(abs(crs_placebo$z[crs_placebo$kind == "placebo"]), 0.95), 3),
        "; loadings explain ", signif(summary(loading_fit)$r.squared, 2), " of the placebos' z (residual SD ",
        signif(sigma(loading_fit), 3), ")")

# =============================================================================
# Figure
# =============================================================================
primary <- names(SAMPLES)[1]
channel_panel <- estimates %>% filter(model == "channels") %>%
  mutate(term = factor(term, levels = rev(c("height", "sex", "race", "age"))),
         sample = factor(sample, levels = names(SAMPLES))) %>%
  ggplot(aes(estimate, term, colour = term, shape = sample)) +
  geom_vline(xintercept = c(0, 1), linetype = c(2, 1), colour = c("grey60", "grey30")) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = OKABE_ITO, guide = "none") + scale_shape_manual(values = c(16, 1), name = NULL) +
  labs(title = "A. Crs exponent through each input of log PFVC",
       subtitle = "1 = Crs proportional to predicted FVC; predicted near 1 for height, sex, race; age not predicted",
       x = "d log Crs / d log PFVC (piece)", y = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
h2h_panel <- estimates %>% filter(startsWith(model, "head-to-head"), sample == primary) %>%
  mutate(model = sub("head-to-head, ", "", sub(", age spline in every model", ",\nage spline", model))) %>%
  ggplot(aes(estimate, model, colour = exposure)) +
  geom_vline(xintercept = 1, colour = "grey30") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c(PFVC = "#0072B2", `PFVC at age 25` = "#009E73", PBW = "#D55E00"), name = NULL) +
  labs(title = "B. Head-to-head: Crs exponent on log PFVC, PFVC at age 25 and PBW",
       subtitle = "identical covariates; with and without an age spline", x = "exponent", y = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
elasticity_panel <- estimates %>% filter(startsWith(model, "height elasticity"), sample == primary) %>%
  mutate(sex = sub("height elasticity, ", "", model)) %>%
  ggplot(aes(estimate, sex)) +
  geom_pointrange(aes(xmin = lo, xmax = hi), colour = "grey20") +
  geom_point(aes(x = gli_elasticity, colour = "GLI FVC"), shape = 17, size = 3) +
  geom_point(aes(x = devine_elasticity_at_median, colour = "Devine PBW at the median height"), shape = 15, size = 3) +
  scale_colour_manual(values = c(`GLI FVC` = "#0072B2", `Devine PBW at the median height` = "#D55E00"), name = NULL) +
  labs(title = "C. Height elasticity of Crs within sex",
       subtitle = "d log Crs / d log height (age, race, covariates adjusted)", x = "elasticity", y = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(final_dir, paste0("crs_channels_", site_name, ".pdf")),
       channel_panel / (h2h_panel | elasticity_panel), width = 12, height = 8)
message("xsec_crs_channels complete -> ", final_dir)
