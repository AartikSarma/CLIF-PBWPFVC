# =============================================================================
# Supplement (cross-sectional): does the VT/PBW 6-8 gate make predicted lung size
# look sicker, or more lethal, than it is?
# =============================================================================
# Clinicians set VT/PBW, and two things push it. Illness pushes it down: SOFA is
# highest at 6 mL/kg and falls to about 7.3. Predicted lung size pushes it up: the
# PBW/PFVC ratio (high where PBW oversizes the lung: short, older, female patients)
# rises across the band, most likely because round-number volumes land at a high
# mL/kg on a small PBW. VT/PBW is then a common effect of the ratio and of illness,
# and selecting on it or adjusting for it links the two. At a given VT/PBW, a
# high-ratio patient who is not at the high VT/PBW that dosing habit gives them was
# more often turned down for illness, so conditioning makes a high ratio (a low
# PFVC) look sicker. That is the direction of the paper's finding, and the paper's
# cohort does both: it enters only patients with a VT/PBW of 6-8 at some complete,
# hypoxemic timepoint, and several of its models adjust for VT/PBW.
#
# The check measures the association that the gate and the adjustment create, with
# no outcome model. The reference is the ungated index (script 03, 3e3): the paper's
# two-tier index rule applied to every complete-data hypoxemic IMV timepoint,
# whatever its VT/PBW, with SOFA scored over the 24 h from that index. SOFA is
# regressed on the size term under six designs:
#
#   none                   ungated index, no VT/PBW term: the reference
#   conditioned            ungated index, + ns(vtpbw, 4)
#   index 6-8              ungated index, patients whose VT/PBW there is 6-8
#   index 6-8 + VT/PBW     the same, + vtpbw (linear, as 04 enters it)
#   paper cohort           the paper's own rows: index at a 6-8 timepoint, SOFA
#                          from that index (analysis_cross_sectional)
#   paper cohort + VT/PBW  the same, + vtpbw
#
# The gate can select patients (those with no complete hypoxemic timepoint at 6-8
# mL/kg never enter) or timepoints (which one becomes the index). The balance depends
# on the site's practice, and the _gate_ table counts it. Where most patients pass,
# the gate mainly decides WHICH timepoint becomes the index; where low-VT practice
# dominates, it also drops patients and indexes others later, once VT has drifted up.
# The "index 6-8" designs isolate the selection on
# VT/PBW at one fixed index. The "paper cohort" designs are what the paper fitted;
# they differ from the reference both by that selection and by indexing some
# patients later, so they bound the gate's total effect rather than isolate it.
#
# If the gate and the adjustment are harmless on this path, every design gives the
# reference's slope. A slope that moves away from the reference is the bias the gate
# adds: negative for log PFVC, and for the ratio positive unadjusted but NEGATIVE
# adjusted. Across demographics a high ratio means a small lung (older, female,
# shorter), but within sex, age and race the ratio rises with height (Devine's height
# elasticity exceeds GLI's), so adjusted it tracks log PFVC. Every design's change
# from the reference has a patient bootstrap interval: the designs share patients,
# so their standard errors cannot be differenced. Only the VT/PBW gate is tested: every
# design keeps the hypoxemia gate (SF < 315), which illness and lung size also move.
#
# SOFA is split into its respiratory component and the rest. If the respiratory
# component carries the association, the selection is titration to oxygenation or
# mechanics, which predicted lung size itself moves (a small lung has a higher
# driving pressure at a given VT/PBW), and adjusting for severity will not remove
# it. If the non-respiratory rest carries it, the selection is general illness, which
# the models' SOFA term absorbs only as far as SOFA measures that illness. The
# mortality section tests how far that is: at MIMIC the gate's bias on death was the
# same with and without SOFA and SF in the model.
#
# Mortality. The SOFA check shows the gate creates an association; whether it moves
# the paper's result depends on how much of it survives severity adjustment. The same
# six designs are fitted with in-hospital death (logistic, 04's outcome), once with no
# severity term and once with 04's SOFA and SF ratio. With severity, adjusted, the
# last design is 04's own model (VT/PBW + the size term). Read the change from the
# reference with one asymmetry in mind. Unlike SOFA over the first 24 h, death can
# follow from the dose itself, and in the reference (no VT/PBW term, any VT/PBW) a
# small predicted lung also carries the higher VT/PBW that dosing habit gives it. The
# gate and the VT/PBW term remove that harmful path, which moves the log PFVC
# coefficient toward zero, while the collider moves it away from zero. A change away
# from zero (more negative for log PFVC) is therefore a lower bound on the collider's
# bias; a change toward zero or none cannot separate the two.
#
# Exposures: the PBW/PFVC ratio and log PFVC (04's primary size term), each per SD of
# the ungated sample, so all designs share one scale (the SD is written beside the
# estimate). Every model is fitted unadjusted and adjusted for ns(age10, 4), sex and
# race. Adjusted, log PFVC is identified largely by height; the adjusted ratio keeps
# little variance once age is a spline (supplement/xsec_age_form_check.R), so read
# it for direction only.
#
# Placebo formulas (unadjusted models only). GLI log PFVC is one weighting of age,
# sex, race and height; PLACEBO_N random weightings of the same inputs
# (placebo_formulas(), lib/biotrauma_grid.R) run through every unadjusted model and
# design beside GLI's references (log PFVC, log PBW/PFVC, the four GLI pieces). The
# gate's statistic is each index's inflation, |b in the design| minus |b ungated|,
# per SD. Stated before the data: the bias grows with how hard an index pushes VT/PBW
# (the collider's size arm, which round-number dosing makes mostly height), so
# inflation should rise with |VT/PBW per SD| across the placebos, GLI log PFVC
# (height-heavy) should sit in the upper part of the cloud, and the ratio (age-heavy)
# lower, each where its arm predicts. The mechanism table regresses inflation on the
# arm. The reference |z| of each index is reported too, but this analysis has no
# control arm, so it measures how strongly an index tracks illness or death, not
# whether GLI is special.
#
# Practice. VT/PBW habits differ widely between providers and between sites: the
# share of set volumes at or below 6 mL/kg runs from almost none to most. Practice
# that follows neither the ratio nor illness is noise in VT/PBW's collider role and
# weakens the bias within a site. The practice mix therefore sets how much the gate
# bends the association at each site, so read this check site by site before pooling
# it. The two arms of the collider (VT/PBW on the size term and on SOFA) and the
# share of VT/PBW they leave unexplained are reported for that reason.
#
# Writes to final/supplement/:
#   vtpbw_gate_collider_estimates_{site}.csv  the size term's SOFA slope under each
#                                             design, with its bootstrap change from
#                                             the reference
#   vtpbw_gate_collider_mortality_{site}.csv  the same for in-hospital death (log-odds
#                                             per SD), with and without severity, and
#                                             the deaths in each design's sample
#   vtpbw_gate_collider_arms_{site}.csv      VT/PBW on the size term and SOFA
#                                             (both arms, and R-squared)
#   vtpbw_gate_collider_bins_{site}.csv       at the ungated index, by 0.5 mL/kg
#                                             VT/PBW bin [lower, upper): counts, how
#                                             many are in the paper's cohort, and the
#                                             mean and SD of the ratio, log PFVC and
#                                             SOFA, and deaths
#   vtpbw_gate_collider_gate_{site}.csv       the gate's counts: VT/PBW below, in and
#                                             above the band at the ungated index, by
#                                             membership of the paper's cohort
#   vtpbw_gate_collider_placebo_{site}.csv    every index (references and placebos)
#                                             in every unadjusted model and design:
#                                             the coefficient, its inflation, the
#                                             index's VT/PBW arm and loadings, and each
#                                             reference's percentile in the cloud
#   vtpbw_gate_collider_placebo_mechanism_{site}.csv  inflation regressed on the
#                                             VT/PBW arm across the placebos
#   vtpbw_gate_collider_placebo_{site}.pdf    inflation against the arm, 04's design
#   vtpbw_gate_collider_{site}.pdf            the SOFA slopes by design
#   vtpbw_gate_collider_mortality_{site}.pdf  the mortality coefficients by design
#
# Runtime: each bootstrap draw refits 120 models (48 of them logistic), so at a site
# of 16,000 patients the 500 draws take on the order of 15-30 minutes.
#
# Needs scripts 01-03 (the ventilated cohort; 03 writes analysis_ungated_index).
# Usage: uvr run code/supplement/xsec_vtpbw_gate_collider.R
# =============================================================================
suppressPackageStartupMessages({ library(tidyverse); library(arrow); library(splines) })
rm(list = ls())
source("utils/config.R")
source(file.path("code", "lib", "masking.R"))   # every exported table is masked (lib/masking.R)
write_csv <- function(x, file, ...) write_masked_csv(x, file, site_min_cell(config))
if (config$cohort != "imv") stop("The VT/PBW gate exists only in the ventilated cohort; unset PBWPFVC_COHORT")
site_name  <- config$site_name
output_dir <- config$output_dir
final_dir  <- final_dir_for("supplement")
source(here::here("code", "lib", "biotrauma_grid.R"))   # placebo_formulas(), placebo_references()

VTPBW_BAND      <- c(6, 8)     # mL/kg, the paper's lung-protective gate (03, 3e)
VTPBW_BIN_WIDTH <- 0.5         # mL/kg, the descriptive bins
BOOTSTRAP_REPS  <- 500
PLACEBO_N       <- 500
set.seed(20260930)

# --- the two frames, one row per patient: the ungated index and the paper's own index
prepare <- function(frame) {
  frame %>%
    mutate(sex_category  = factor(sex_category,  levels = c("Male", "Female")),
           race_category = factor(race_category, levels = c("WHITE", "BLACK", "OTHER")),
           age10 = age_at_admission / 10,
           log_pfvc = log(pfvc),
           sofa_nonresp = sofa_total - sofa_resp,
           sf10 = sf_ratio / 10)
}
FRAME_COLUMNS <- c("hospitalization_id", "vtpbw", "pbwpfvc", "pfvc", "age_at_admission", "sex_category",
                   "race_category", "sofa_total", "sofa_resp", "sf_ratio", "deceased", "pbw", "height_cm")
ungated <- read_parquet(file.path(output_dir, "analysis_ungated_index.parquet")) %>%
  select(all_of(FRAME_COLUMNS), in_paper_cohort) %>%
  prepare() %>%
  mutate(index_in_band = vtpbw >= VTPBW_BAND[1] & vtpbw <= VTPBW_BAND[2])
paper <- read_parquet(file.path(output_dir, "analysis_cross_sectional.parquet"), col_select = all_of(FRAME_COLUMNS)) %>%
  prepare()
# every paper patient has a complete hypoxemic timepoint, so has an ungated index
if (!all(paper$hospitalization_id %in% ungated$hospitalization_id))
  stop(sum(!paper$hospitalization_id %in% ungated$hospitalization_id),
       " patients in the paper's cohort have no ungated index; 03's 3e3 and 3e disagree")
message("=== xsec_vtpbw_gate_collider: ", site_name, ", ", nrow(ungated), " patients at the ungated index, ",
        sum(ungated$index_in_band), " with VT/PBW ", VTPBW_BAND[1], "-", VTPBW_BAND[2], " there; ",
        nrow(paper), " in the paper's cohort")

# Synthetic CLIF's mortality is unreliable (2 deaths in the synthetic cohort). At a
# synthetic site only, death is drawn at 35%, independently of every exposure, one
# draw per patient shared by both frames, as lib/panel_common.R does for survival: it
# tests the plumbing and has no effect to find. It never runs at a real site.
if (grepl("^synthetic_clif", site_name)) {
  message("*** SYNTHETIC SITE: simulated in-hospital death (plumbing only; synthetic CLIF mortality is unreliable). ***")
  set.seed(20261001)
  simulated_death <- setNames(rbinom(nrow(ungated), 1L, 0.35), ungated$hospitalization_id)
  ungated$deceased <- unname(simulated_death[ungated$hospitalization_id])
  paper$deceased   <- unname(simulated_death[paper$hospitalization_id])
  set.seed(20260930)
}
# The mortality models need deaths and survivors enough to estimate them in every
# design's sample; below 04's minimum (10) they are not fitted, as in 04.
MIN_MORTALITY_EVENTS <- 10
smallest_mortality_cell <- min(sapply(list(ungated, filter(ungated, index_in_band), paper),
                                      function(frame) min(sum(frame$deceased == 1), sum(frame$deceased == 0))))
fit_mortality <- smallest_mortality_cell >= MIN_MORTALITY_EVENTS
if (!fit_mortality)
  message("Skipping the mortality models: one design's sample has only ", smallest_mortality_cell,
          " deaths or survivors, fewer than ", MIN_MORTALITY_EVENTS)

EXPOSURES <- c("PBW/PFVC" = "pbwpfvc", "log PFVC" = "log_pfvc")
OUTCOMES  <- c("SOFA" = "sofa_total", "Respiratory SOFA" = "sofa_resp", "Non-respiratory SOFA" = "sofa_nonresp")
ADJUSTMENTS <- c(unadjusted = "", adjusted = "+ ns(age10, 4) + sex_category + race_category")
# both frames on the ungated sample's SD, so every design shares one scale
exposure_sd <- map_dbl(EXPOSURES, ~ sd(ungated[[.x]]))
standardise <- function(frame) {
  for (exposure in EXPOSURES) frame[[paste0(exposure, "_sd")]] <- frame[[exposure]] / exposure_sd[[match(exposure, EXPOSURES)]]
  frame
}
ungated <- standardise(ungated)
paper   <- standardise(paper)

# --- the designs: which frame and patients each keeps, and its VT/PBW term
DESIGNS <- tribble(
  ~design,                  ~keep,            ~vtpbw_term,
  "none",                   "ungated",        "",
  "conditioned",            "ungated",        "+ ns(vtpbw, 4)",
  "index 6-8",              "index_in_band",  "",
  "index 6-8 + VT/PBW",     "index_in_band",  "+ vtpbw",
  "paper cohort",           "paper",          "",
  "paper cohort + VT/PBW",  "paper",          "+ vtpbw")
# SOFA outcomes: linear, no severity term (SOFA is the outcome). In-hospital death:
# logistic, with and without 04's severity terms (SOFA and SF ratio), so the table
# shows the gate's bias before severity adjustment and what is left after it. With
# severity, adjusted, the "paper cohort + VT/PBW" design is 04's own mortality model
# for VT/PBW + the size term.
SEVERITIES <- c(none = "", "SOFA + SF" = "+ sofa_total + sf10")
MODELS <- bind_rows(
  expand_grid(DESIGNS, exposure = names(EXPOSURES), outcome = names(OUTCOMES), severity = "none",
              adjustment = names(ADJUSTMENTS)) %>%
    mutate(response = OUTCOMES[outcome], family = "gaussian"),
  if (fit_mortality)
    expand_grid(DESIGNS, exposure = names(EXPOSURES), outcome = "In-hospital death", severity = names(SEVERITIES),
                adjustment = names(ADJUSTMENTS)) %>%
      mutate(response = "deceased", family = "binomial")) %>%
  mutate(size_term = paste0(EXPOSURES[exposure], "_sd"),
         formula = paste(response, "~", size_term, vtpbw_term, SEVERITIES[severity], ADJUSTMENTS[adjustment]))
MODEL_KEY <- c("exposure", "outcome", "severity", "adjustment")

# the size term's coefficient in every model, for one set of patients (a bootstrap
# draw repeats a patient in both frames); SOFA points or log-odds of death per SD
fit_all <- function(patient_ids) {
  ungated_rows <- ungated[match(patient_ids, ungated$hospitalization_id), ]
  paper_rows   <- paper[na.omit(match(patient_ids, paper$hospitalization_id)), ]
  samples <- list(ungated = ungated_rows, index_in_band = filter(ungated_rows, index_in_band), paper = paper_rows)
  pmap_dfr(MODELS, function(keep, formula, size_term, family, ...) {
    model <- if (family == "binomial") glm(as.formula(formula), data = samples[[keep]], family = binomial)
             else lm(as.formula(formula), data = samples[[keep]])
    if (family == "binomial" && !model$converged) stop("Did not converge: ", formula, " (", keep, ")")
    coefficients <- summary(model)$coefficients
    tibble(estimate = coefficients[size_term, 1], se = coefficients[size_term, 2], n = nrow(samples[[keep]]))
  }) %>% bind_cols(MODELS %>% select(design, all_of(MODEL_KEY)), .)
}
estimates <- fit_all(ungated$hospitalization_id)

# --- each design's change from the reference, by patient bootstrap
change_from_reference <- function(fits) {
  fits %>%
    group_by(across(all_of(MODEL_KEY))) %>%
    mutate(change = estimate - estimate[design == "none"]) %>%
    ungroup() %>%
    select(design, all_of(MODEL_KEY), change)
}
message("Bootstrap: ", BOOTSTRAP_REPS, " resamples of ", nrow(ungated), " patients, ", nrow(MODELS), " models each")
bootstrap_changes <- map_dfr(seq_len(BOOTSTRAP_REPS), function(rep) {
  change_from_reference(fit_all(sample(ungated$hospitalization_id, replace = TRUE))) %>% mutate(rep = rep)
})
change_summary <- bootstrap_changes %>%
  group_by(design, across(all_of(MODEL_KEY))) %>%
  summarise(change_se = sd(change), change_lo = quantile(change, 0.025), change_hi = quantile(change, 0.975),
            .groups = "drop")
estimates <- estimates %>%
  left_join(change_from_reference(estimates), by = c("design", MODEL_KEY)) %>%
  left_join(change_summary, by = c("design", MODEL_KEY)) %>%
  mutate(across(starts_with("change"), ~ if_else(design == "none", NA_real_, .x)),
         exposure_sd = exposure_sd[exposure], site = site_name, .before = 1) %>%
  mutate(design = factor(design, levels = DESIGNS$design)) %>%
  arrange(exposure, outcome, severity, adjustment, design)
sofa_estimates      <- estimates %>% filter(outcome != "In-hospital death") %>% select(-severity)
deaths_by_sample <- c(ungated = sum(ungated$deceased), index_in_band = sum(ungated$deceased[ungated$index_in_band]),
                      paper = sum(paper$deceased))
mortality_estimates <- estimates %>% filter(outcome == "In-hospital death") %>%
  mutate(deaths = unname(deaths_by_sample[DESIGNS$keep[match(design, DESIGNS$design)]]), .after = n)
write_csv(sofa_estimates, file.path(final_dir, paste0("vtpbw_gate_collider_estimates_", site_name, ".csv")))
if (fit_mortality)
  write_csv(mortality_estimates, file.path(final_dir, paste0("vtpbw_gate_collider_mortality_", site_name, ".csv")))

# --- placebo formulas (unadjusted models only: demographic adjustment would absorb them)
# Every index (GLI's references and PLACEBO_N placebos) is one fixed formula, built
# and scaled on the ungated sample and applied unchanged to the paper's rows, so a
# placebo's shift between designs is the gate's doing, not a change of formula.
# Fitted after the bootstrap, so the placebos' seed does not move its draws.
placebo_build <- placebo_formulas(ungated, PLACEBO_N)
index_columns <- function(frame)
  cbind(placebo_references(frame, scale_from = ungated), placebo_build$indices(frame))
ungated_indices <- index_columns(ungated)
paper_indices   <- index_columns(paper)
# the dosing arm and the loadings of each index, in the ungated sample
index_profile <- tibble(
  index = colnames(ungated_indices),
  kind = if_else(grepl("^placebo_", index), "placebo", "reference"),
  vtpbw_per_sd = apply(ungated_indices, 2, function(v) coef(lm(ungated$vtpbw ~ v))[[2]]),
  cor_log_height = apply(ungated_indices, 2, function(v) cor(v, log(ungated$height_cm))),
  cor_age = apply(ungated_indices, 2, function(v) cor(v, ungated$age10)))
PLACEBO_MODELS <- MODELS %>% filter(adjustment == "unadjusted", exposure == names(EXPOSURES)[1]) %>%
  mutate(formula = str_replace(formula, fixed(size_term), "index_value"))
message("Placebo formulas: ", ncol(ungated_indices), " indices x ", nrow(PLACEBO_MODELS), " unadjusted models")
placebo_fits <- map_dfr(colnames(ungated_indices), function(index_name) {
  samples <- list(ungated = ungated %>% mutate(index_value = ungated_indices[, index_name]))
  samples$index_in_band <- samples$ungated %>% filter(index_in_band)
  samples$paper <- paper %>% mutate(index_value = paper_indices[, index_name])
  pmap_dfr(PLACEBO_MODELS, function(design, outcome, severity, keep, formula, family, ...) {
    model <- if (family == "binomial") glm(as.formula(formula), data = samples[[keep]], family = binomial)
             else lm(as.formula(formula), data = samples[[keep]])
    coefficients <- summary(model)$coefficients
    tibble(index = index_name, design, outcome, severity,
           estimate = coefficients["index_value", 1], se = coefficients["index_value", 2])
  })
})
# The gate's statistic is the INFLATION of each index, |b in the design| minus |b in
# the ungated reference|, per SD: direction-free, so placebos (which have no sign)
# and GLI are read on one scale. The reference |z| is reported too; it says how
# strongly an index tracks illness or death here, not whether GLI is special (there
# is no control arm in this analysis).
placebo_table <- placebo_fits %>%
  group_by(index, outcome, severity) %>%
  mutate(reference_abs_z = abs(estimate[design == "none"] / se[design == "none"]),
         inflation = abs(estimate) - abs(estimate[design == "none"])) %>%
  ungroup() %>%
  left_join(index_profile, by = "index") %>%
  group_by(outcome, severity, design) %>%
  mutate(inflation_percentile = if_else(kind == "reference",
                                        map_dbl(inflation, ~ mean(inflation[kind == "placebo"] < .x)), NA_real_),
         reference_abs_z_percentile = if_else(kind == "reference",
                                              map_dbl(reference_abs_z, ~ mean(reference_abs_z[kind == "placebo"] < .x)), NA_real_)) %>%
  ungroup() %>%
  mutate(site = site_name, design = factor(design, levels = DESIGNS$design), .before = 1) %>%
  arrange(outcome, severity, design, kind, index)
write_csv(placebo_table, file.path(final_dir, paste0("vtpbw_gate_collider_placebo_", site_name, ".csv")))
# The mechanism check: among the placebos, does an index's inflation follow how hard
# it pushes VT/PBW (|VT/PBW per SD|, the collider's size arm)?
placebo_mechanism <- placebo_table %>%
  filter(kind == "placebo", design != "none") %>%
  group_by(outcome, severity, design) %>%
  summarise(inflation_per_vtpbw = coef(lm(inflation ~ abs(vtpbw_per_sd)))[[2]],
            inflation_per_vtpbw_se = summary(lm(inflation ~ abs(vtpbw_per_sd)))$coefficients[2, 2],
            r_squared = summary(lm(inflation ~ abs(vtpbw_per_sd)))$r.squared,
            placebo_inflation_median = median(inflation),
            placebo_inflation_p95 = quantile(inflation, 0.95), .groups = "drop") %>%
  mutate(site = site_name, .before = 1)
write_csv(placebo_mechanism, file.path(final_dir, paste0("vtpbw_gate_collider_placebo_mechanism_", site_name, ".csv")))
ggsave(file.path(final_dir, paste0("vtpbw_gate_collider_placebo_", site_name, ".pdf")),
       placebo_table %>%
         filter(design == "paper cohort + VT/PBW") %>%
         mutate(panel = paste(outcome, if_else(severity == "none", "", paste("|", severity)))) %>%
         ggplot(aes(abs(vtpbw_per_sd), inflation)) +
         geom_hline(yintercept = 0, colour = "grey60") +
         geom_point(data = ~ filter(.x, kind == "placebo"), colour = "grey65", size = 0.6) +
         geom_point(data = ~ filter(.x, kind == "reference"), aes(colour = index), size = 2) +
         facet_wrap(~ panel, scales = "free_y") +
         scale_colour_manual(values = c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9"), name = NULL) +
         labs(x = "|VT/PBW per SD of the index| (the collider's size arm), ungated sample",
              y = "Inflation in 04's design: |b| minus |b| ungated (per SD)",
              title = paste0("The gate's inflation of GLI's indices and of ", PLACEBO_N, " placebo formulas (", site_name, ", unadjusted)")) +
         theme_minimal(base_size = 9) + theme(legend.position = "bottom"),
       width = 10, height = 6)

# --- the collider's two arms, in every patient: VT/PBW on the size term and on SOFA
arms <- expand_grid(exposure = names(EXPOSURES), outcome = names(OUTCOMES), adjustment = names(ADJUSTMENTS)) %>%
  pmap_dfr(function(exposure, outcome, adjustment) {
    size_term <- paste0(EXPOSURES[[exposure]], "_sd")
    sofa_term <- OUTCOMES[[outcome]]
    model <- lm(as.formula(paste("vtpbw ~", size_term, "+", sofa_term, ADJUSTMENTS[[adjustment]])), data = ungated)
    coefficients <- summary(model)$coefficients
    tibble(site = site_name, exposure, outcome, adjustment,
           arm = c("size term (per SD)", "SOFA (per point)"),
           estimate = coefficients[c(size_term, sofa_term), 1],
           se = coefficients[c(size_term, sofa_term), 2],
           r_squared = summary(model)$r.squared, n = stats::nobs(model))
  })
write_csv(arms, file.path(final_dir, paste0("vtpbw_gate_collider_arms_", site_name, ".csv")))

# --- descriptive: the ratio, log PFVC and SOFA across VT/PBW, in bins
bin_breaks <- seq(floor(min(ungated$vtpbw) / VTPBW_BIN_WIDTH) * VTPBW_BIN_WIDTH,
                  ceiling(max(ungated$vtpbw) / VTPBW_BIN_WIDTH) * VTPBW_BIN_WIDTH + VTPBW_BIN_WIDTH,
                  by = VTPBW_BIN_WIDTH)
bins <- ungated %>%
  mutate(vtpbw_bin_lower = bin_breaks[findInterval(vtpbw, bin_breaks)]) %>%
  group_by(vtpbw_bin_lower) %>%
  summarise(n = n(), n_paper_cohort = sum(in_paper_cohort),
            across(c(pbwpfvc, log_pfvc, sofa_total, sofa_resp, sofa_nonresp),
                   list(mean = mean, sd = sd), .names = "{.col}_{.fn}"),
            deaths = sum(deceased),
            .groups = "drop") %>%
  mutate(vtpbw_bin_upper = vtpbw_bin_lower + VTPBW_BIN_WIDTH, .after = vtpbw_bin_lower) %>%
  mutate(site = site_name, .before = 1)
write_csv(bins, file.path(final_dir, paste0("vtpbw_gate_collider_bins_", site_name, ".csv")))

# --- the gate's counts
gate <- ungated %>%
  mutate(index_vtpbw = case_when(vtpbw < VTPBW_BAND[1] ~ "below 6", vtpbw > VTPBW_BAND[2] ~ "above 8",
                                 TRUE ~ "6-8")) %>%
  count(index_vtpbw, in_paper_cohort, name = "n") %>%
  mutate(site = site_name, .before = 1)
write_csv(gate, file.path(final_dir, paste0("vtpbw_gate_collider_gate_", site_name, ".csv")))

# --- figures: the size term's coefficient under each design, SOFA and death
ADJUSTMENT_COLOURS <- c(unadjusted = "#E69F00", adjusted = "#0072B2")    # Okabe-Ito
design_plot <- function(fits, column_facet, x_label, title) {
  fits %>%
    mutate(design = fct_rev(design)) %>%
    ggplot(aes(estimate, design, colour = adjustment)) +
    geom_vline(data = fits %>% filter(design == "none"),
               aes(xintercept = estimate, colour = adjustment), linetype = "dashed", linewidth = 0.3) +
    geom_pointrange(aes(xmin = estimate - 1.96 * se, xmax = estimate + 1.96 * se),
                    position = position_dodge(width = 0.5), size = 0.25) +
    facet_grid(rows = vars(exposure), cols = vars({{ column_facet }}), scales = "free_x") +
    scale_colour_manual(values = ADJUSTMENT_COLOURS, name = NULL) +
    labs(x = x_label, y = NULL, title = title) +
    theme_minimal(base_size = 9) + theme(legend.position = "bottom")
}
ggsave(file.path(final_dir, paste0("vtpbw_gate_collider_", site_name, ".pdf")),
       design_plot(sofa_estimates, outcome,
                   "SOFA points per SD of the size term (dashed: every patient, no VT/PBW term)",
                   paste0("Does the VT/PBW gate bend the size-SOFA association? (", site_name, ")")),
       width = 9, height = 5)
if (fit_mortality)
  ggsave(file.path(final_dir, paste0("vtpbw_gate_collider_mortality_", site_name, ".pdf")),
       design_plot(mortality_estimates %>% mutate(severity = paste("severity:", severity)), severity,
                   "Log-odds of in-hospital death per SD of the size term (dashed: every patient, no VT/PBW term)",
                   paste0("Does the VT/PBW gate bend the size-mortality association? (", site_name, ")")),
       width = 8, height = 5)

message("Wrote vtpbw_gate_collider_* to ", final_dir)
print(estimates %>% filter(outcome %in% c("SOFA", "In-hospital death")) %>%
        select(exposure, outcome, severity, adjustment, design, estimate, change, change_lo, change_hi, n), n = Inf)
