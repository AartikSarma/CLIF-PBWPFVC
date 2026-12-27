# =============================================================================
# 06 Injury slopes: does PBW's error against predicted FVC predict organ injury?
# (no joint model; fast)
# =============================================================================
# Run after 01_build_cohorts.R (the ventilated and no-support cohorts). The runner's
# stage: --stages injury_slopes.
#
# Every model has the two-term form of the size comparison, with log PBW and log PFVC
# (PFVC at 25, alveolar volume and TLC as well with PBWPFVC_SIZES), in the ventilated
# cohort while on the ventilator, to day 7:
#   markers   platelets, creatinine, OSI, vasopressor dose, any vasopressor, CO2
#             clearance, compliance over time: the within-patient slope of the log
#             marker per day (vasopressor dose: of the log of its mean, zeros kept, a
#             conditional Poisson quasi-likelihood; any vasopressor, the sensitivity:
#             of the 0/1 indicator, a linear probability per day),
#               slope = b1 log PBW + b2 log alt + g log VT (index) + SOFA + SF [+ adjustment]
#             least squares on every measurement with a level per patient, standard
#             errors clustered by patient (injury_common.R's fit_twoterm)
#   AKI       KDIGO stage 2 or renal replacement in 7 days: Cox model of the AKI hazard
#             (death without AKI censors), same terms
# Adjustment: none, then age, sex, race and height, each alone.
# Negative control: the platelet, creatinine and vasopressor slopes are fitted the
# same way in the hypoxemic, never-intubated no-support control, without the
# tidal-volume term (OSI needs a ventilator, so it has no control arm). No
# tidal volume, so no strain: gamma should be 0 there. Both arms of this contrast run
# on one clock, ICU admission: the ventilated ICU-day-0 patients (IMV within 6 h of
# ICU admission) against the controls whose hypoxemic room-air / cannula index falls
# within PBWPFVC_CONTROL_INDEX_WINDOW_H (default 6) h of ICU admission, followed from
# ICU admission to escalation or day 7. The same contrast at a 24 h window is reported
# beside it, with the patient counts of both. The main ventilated slopes stay on the
# intubation clock.
# Index markers (T8): log creatinine and log platelets at the index, in both arms.
# gamma = -b2 is the effect of lambda = log(PBW / alt) at a fixed PBW. Reported per 0.1
# log units of lambda, in the direction of injury (a falling platelet count and a
# falling compliance count as injury), with the residual SD of lambda given log PBW and
# the adjustment, over the patients the fit reads, and the share of lambda's SD left.
# No E-values (2026-12-16): lambda is a fixed function of age, sex, height and race,
# all measured, so there is no unmeasured confounder for one to bound.
# No joint model: these slopes ignore informative dropout (extubation and death), which
# in simulation shrinks the size of the effect by about 15-20%; read them as detection.
#
# Outputs (final/surrogate/, masked when written: counts under min_cell_size read "<10"):
#   injury_quick_<site>.csv          every coefficient, residual SD of lambda, n (arm says which clock)
#   injury_quick_panels_<site>.csv   patients and measurements per marker and arm
#   surrogate_negative_control_<site>.csv   T8 index creatinine and platelets, both arms
#   injury_quick_fig_<site>.png      the forest plot, in the style of the mortality figure
# Settings: PBWPFVC_INJURY_MARKERS (the runner's --markers) or PBWPFVC_INJURY_QUICK_MARKERS
#   (default platelets,creatinine,pressor_dose,pressor_any,osi,aki; co2 and compliance can be added; the first set wins)
#   Vasopressor dose (pressor_dose, the primary vasopressor marker): the highest
#   norepinephrine-equivalent rate (mcg/kg/min of actual weight) charted in each
#   PBWPFVC_CAUSAL_BIN_H (6) h bin, 0 when none was (cohort ne_equiv_admin.parquet, from
#   CLIF medication_admin_continuous med_category, med_dose, med_dose_unit and
#   mar_action_category: norepinephrine and epinephrine 1, dopamine 1/100, phenylephrine
#   1/10, vasopressin 2.5 per unit/min). Its slope is a multiplicative model of the mean
#   dose with the zeros kept (lib/causal_common.R's poisson family), so its gamma is in
#   log units like a log marker's; patients with no vasopressor in the window carry no
#   information and drop out. Any vasopressor (pressor_any, a sensitivity): 1 in each
#   bin with a rate > 0, else 0. OSI: 100 x mean airway pressure x FiO2 / SpO2 (SpO2 clamped
#   80-97, the last FiO2 within 4 h, the nearest mean airway pressure within 1 h; CLIF
#   respiratory_support fio2_set and mean_airway_pressure_obs, vitals spo2), the log of
#   each bin's median, on the ventilator only (lib/causal_common.R).
#   PBWPFVC_CONTROL_INDEX_WINDOW_H: the control's index window after ICU admission (default 6)
#   PBWPFVC_WORKERS (the runner's --workers): fits in that many separate R processes
#   (parallel_common.R); default min(4, physical cores - 1)
# Usage: uvr run code/06_injury_slopes.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(ggplot2); library(arrow) })
source("utils/config.R")
source(here::here("code", "lib", "biotrauma_grid.R"))
source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "lib", "surrogate_common.R"))   # masking, IDENTIFIABLE_SD
source(here::here("code", "lib", "injury_common.R"))
source(here::here("code", "lib", "parallel_common.R"))

t_start <- Sys.time()
site <- config$site_name
out_dir <- final_dir_for("surrogate")
min_cell <- site_min_cell(config)
write_out <- function(x, name)
  write_masked_csv(x %>% mutate(site = site, .before = 1), file.path(out_dir, paste0("injury_quick", name, "_", site, ".csv")), min_cell)
markers <- trimws(strsplit(Sys.getenv("PBWPFVC_INJURY_MARKERS", Sys.getenv("PBWPFVC_INJURY_QUICK_MARKERS", "platelets,creatinine,pressor_dose,pressor_any,osi,aki")), ",")[[1]])
LABELS <- c(platelets = "Platelets (fall)", creatinine = "Creatinine (rise)", osi = "OSI (rise)",
            pressor_dose = "Vasopressor dose (rise)", pressor_any = "Any vasopressor (start; sensitivity)", co2 = "CO2 clearance (rise)", compliance = "Compliance (fall)", aki = "AKI (KDIGO 2 / RRT)")
ADJ <- c(unadjusted = "none", free_age = "age", free_sex = "sex", free_race = "race", free_height = "height")
alts <- names(INJURY_CANDIDATES)
designs <- causal_designs(TRUE) %>% filter(design %in% names(ADJ)) %>% mutate(arm = "ventilated")   # on the ventilator
# the same designs in the no-support control, without the dose term
NEG_CONTROL_MARKERS <- c("platelets", "creatinine", "pressor_dose", "pressor_any")
# the scale of each marker's slope: log markers, the log mean vasopressor dose, and the
# 0/1 vasopressor indicator
SLOPE_SCALE <- function(m) switch(m, pressor_any = "slope of the probability of any vasopressor per day",
                                  pressor_dose = "slope of the log mean vasopressor dose per day (zeros kept)",
                                  "slope of log marker per day")
# each marker's model family (lib/injury_common.R): poisson for the vasopressor dose
SLOPE_FAMILY <- function(m) INJURY_OUTCOMES$family[INJURY_OUTCOMES$marker == m]
designs_ctrl <- designs %>% mutate(arms = list("no support"), formula = sub(" + lv_on", "", formula, fixed = TRUE),
                                   arm = "no-support control")
control_window_h <- suppressWarnings(as.numeric(Sys.getenv("PBWPFVC_CONTROL_INDEX_WINDOW_H", "6")))
if (!is.finite(control_window_h) || control_window_h <= 0) control_window_h <- 6
CONTROL_WINDOWS <- unique(c(control_window_h, 24))

patients_raw <- load_causal_patients(config)
patients <- as.data.frame(patients_raw)
message("injury_quick [", site, "]: ", sum(patients$vent == 1), " ventilated patients")
# never-intubated controls left out because their cleaned respiratory record shows
# invasive ventilation (lib/causal_common.R's waterfall_imv_ids)
n_ctrl_imv <- attr(patients_raw, "n_ctrl_imv_dropped"); if (is.null(n_ctrl_imv)) n_ctrl_imv <- NA_integer_
message("  no-support control: ", if (is.na(n_ctrl_imv)) "NA" else if (n_ctrl_imv > 0 && n_ctrl_imv < min_cell) paste0("<", min_cell) else n_ctrl_imv,
        " never-intubated stay(s) left out: their cleaned record shows invasive ventilation")

# the SD of the patients' own slopes of the log marker on the ventilator (the scale of d)
slope_sd <- function(panel) {
  on <- panel[panel$phase == "on" & is.finite(panel$y), c("id", "t", "y")]
  s <- on %>% group_by(id) %>% filter(n() >= 2, diff(range(t)) > 0) %>%
    summarise(b = stats::cov(t, y) / stats::var(t), .groups = "drop")
  stats::sd(s$b)
}

# The SD of lambda (ldisc = log PBW - log alt) left after log PBW and the adjustment, over
# one patient per row: the variation gamma is read from. The terms are the designs' own
# (causal_common.R's causal_designs, "free" inputs).
ADJ_TERM <- c(none = "", age = "splines::ns(age10, 4)", sex = "sex_category", race = "race_category",
              height = "splines::ns(height_cm, 3)")
lambda_left <- function(pats, adj) {
  na <- tibble(lambda_sd = NA_real_, lambda_resid_sd = NA_real_, share_lambda_left = NA_real_)
  if ("id" %in% names(pats)) pats <- pats[!duplicated(pats$id), , drop = FALSE]
  f <- stats::as.formula(paste("ldisc ~", paste(c("lpbw", if (nzchar(ADJ_TERM[[adj]])) ADJ_TERM[[adj]]), collapse = " + ")))
  pats <- pats[stats::complete.cases(as.data.frame(pats)[, all.vars(f), drop = FALSE]), , drop = FALSE]
  if (nrow(pats) < 10) return(na)
  r <- tryCatch(stats::resid(stats::lm(f, data = pats)), error = function(e) NULL)
  if (is.null(r)) return(na)
  s0 <- stats::sd(pats$ldisc)
  tibble(lambda_sd = s0, lambda_resid_sd = stats::sd(r), share_lambda_left = stats::sd(r) / s0)
}

# one job per marker and alternative size: every adjustment design for that pair
fit_slopes <- function(job) {
  pa <- with_alt(job$patients, job$a)
  on_ids <- unique(job$panel$id[job$panel$phase == "on"])
  dplyr::bind_rows(lapply(seq_len(nrow(job$designs)), function(i) {
    f <- fit_twoterm(job$designs[i, ], pa, job$panel, SLOPE_FAMILY(job$m))
    adj <- job$adj[[job$designs$design[i]]]
    left <- lambda_left(pa[pa$id %in% on_ids & pa$arm %in% job$designs$arms[[i]], , drop = FALSE], adj)
    dplyr::bind_cols(dplyr::transmute(f, marker = job$m, arm = job$designs$arm[i], alt = job$a, adjustment = adj, n = n_patients,
      b1, se_b1, b2, se_b2, gamma = -job$sign * b2, se_gamma = se_b2, scale = SLOPE_SCALE(job$m), sigma = job$sigma), left)
  }))
}
fit_aki <- function(job) {
  st <- with_alt(job$states, job$a)
  dplyr::bind_rows(lapply(seq_len(nrow(job$designs)), function(i) {
    f <- fit_aki_twoterm(job$designs[i, ], st, "injury")
    adj <- job$adj[[job$designs$design[i]]]
    left <- lambda_left(st[st$arm %in% job$designs$arms[[i]] & st$eligible %in% TRUE, , drop = FALSE], adj)   # the patients the AKI fit reads
    dplyr::bind_cols(dplyr::transmute(f, marker = "aki", arm = "ventilated", alt = job$a, adjustment = adj, n = n_patients,
      n_events, b1, se_b1, b2, se_b2, gamma = -b2, se_gamma = se_b2, scale = "log hazard of AKI", sigma = NA_real_), left)
  }))
}

jobs <- list(); panels <- list()
for (m in intersect(markers, c("platelets", "creatinine", "pressor_dose", "pressor_any", "osi", "co2", "compliance"))) {
  panel <- tryCatch(as.data.frame(load_injury_outcome(config, patients, m)), error = function(e) { message("  ", m, ": ", conditionMessage(e)); NULL })
  if (is.null(panel) || !nrow(panel)) next
  sign <- INJURY_OUTCOMES$sign[INJURY_OUTCOMES$marker == m]
  vent_on <- panel$phase == "on" & panel$id %in% patients$id[patients$vent == 1]
  panels[[m]] <- tibble(marker = m, arm = "ventilated", n_patients = n_distinct(panel$id[vent_on]), n_measurements = sum(vent_on))
  # the SD of the patients' slopes is of the log marker; the raw dose has none
  sig <- if (SLOPE_FAMILY(m) == "poisson") NA_real_ else slope_sd(panel[vent_on, , drop = FALSE])
  for (a in alts) jobs[[length(jobs) + 1]] <- list(kind = "slope", m = m, a = a, sign = sign, sigma = sig, panel = panel,
                                                   patients = patients, designs = designs, adj = ADJ)
  message("  ", m, ": ", sum(vent_on), " measurements on the ventilator")
}

# The negative-control contrast on the ICU-admission clock: both arms from ICU
# admission, the control indexed within each window of it.
if (any(patients$vent == 0)) for (w in CONTROL_WINDOWS) {
  pw <- tryCatch(as.data.frame(load_causal_patients(config, clock = "icu", control_window_h = w)),
                 error = function(e) { message("  ICU clock: ", conditionMessage(e)); NULL })
  if (is.null(pw) || !any(pw$vent == 0)) next
  tag <- sprintf("ICU clock, control index within %g h", w)
  message("  ", tag, ": ", sum(pw$vent == 1), " ventilated ICU-day-0 patients, ", sum(pw$vent == 0), " controls")
  for (m in intersect(markers, NEG_CONTROL_MARKERS)) {
    panel <- tryCatch(as.data.frame(load_injury_outcome(config, pw, m)), error = function(e) { message("  ", m, ": ", conditionMessage(e)); NULL })
    if (is.null(panel) || !nrow(panel)) next
    sign <- INJURY_OUTCOMES$sign[INJURY_OUTCOMES$marker == m]
    for (arm_vent in c(1, 0)) {
      arm_lab <- paste0(if (arm_vent == 1) "ventilated" else "no-support control", " (", tag, ")")
      on <- panel$phase == "on" & panel$id %in% pw$id[pw$vent == arm_vent]
      panels[[paste(m, arm_lab)]] <- tibble(marker = m, arm = arm_lab, n_patients = n_distinct(panel$id[on]), n_measurements = sum(on))
      d <- (if (arm_vent == 1) designs else designs_ctrl) %>% mutate(arm = arm_lab)
      sig <- if (SLOPE_FAMILY(m) == "poisson") NA_real_ else slope_sd(panel[on, , drop = FALSE])
      for (a in alts) jobs[[length(jobs) + 1]] <- list(kind = "slope", m = m, a = a, sign = sign, sigma = sig, panel = panel,
                                                       patients = pw, designs = d, adj = ADJ)
    }
  }
}
if ("aki" %in% markers) {
  states <- tryCatch(illness_death_states(patients, load_injury_times(config, patients, "creatinine")),
                     error = function(e) { message("  aki: ", conditionMessage(e)); NULL })
  if (!is.null(states)) {
    panels[["aki"]] <- tibble(marker = "aki", arm = "ventilated", n_patients = sum(states$eligible & states$arm == "ventilated", na.rm = TRUE),
                              n_measurements = NA_integer_)
    for (a in alts) jobs[[length(jobs) + 1]] <- list(kind = "aki", a = a, states = states, designs = designs, adj = ADJ)
  }
}

# the fits, in separate R processes; each worker loads the same helpers
workers <- min(pbwpfvc_workers(), length(jobs))
t0 <- Sys.time()
cl <- start_pbwpfvc_cluster(workers, c("dplyr", "tidyr", "purrr", "arrow"), c("fit_slopes", "fit_aki", "lambda_left", "ADJ_TERM", "SLOPE_SCALE", "SLOPE_FAMILY"))
if (!is.null(cl)) parallel::clusterEvalQ(cl, {
  suppressMessages({ source("utils/config.R"); source(here::here("code", "lib", "biotrauma_grid.R"))
    source(here::here("code", "lib", "causal_common.R")); source(here::here("code", "lib", "surrogate_common.R"))
    source(here::here("code", "lib", "injury_common.R")) }); NULL })
rows <- tryCatch(pbwpfvc_map(cl, jobs, function(job) if (job$kind == "aki") fit_aki(job) else fit_slopes(job)),
                 finally = if (!is.null(cl)) parallel::stopCluster(cl))
message("  ", length(jobs), " fit sets on ", workers, " worker(s) in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")

res <- bind_rows(rows) %>% mutate(effect_01 = 0.1 * gamma, lo_01 = 0.1 * (gamma - 1.96 * se_gamma), hi_01 = 0.1 * (gamma + 1.96 * se_gamma),
                                     p_gamma = 2 * stats::pnorm(-abs(gamma / se_gamma)))
write_out(res, "")
# panels is a named list: bind it first, because bind_rows() would read a named list
# beside a data frame as columns and nest each panel as a data-frame column
write_out(bind_rows(bind_rows(panels),
                    tibble(marker = "all", arm = "no-support control left out: cleaned record shows invasive ventilation",
                           n_patients = as.integer(n_ctrl_imv), n_measurements = NA_integer_)), "_panels")

size_label <- function(x) dplyr::recode(x, !!!SURROGATE_SIZES)
# the figure: the main ventilated slopes, and the ICU-clock contrast at the main window
# as columns of their own beside each marker
main_tag <- sprintf("ICU clock, control index within %g h", control_window_h)
pd0 <- res %>% filter(is.finite(effect_01), arm == "ventilated" | grepl(main_tag, arm, fixed = TRUE)) %>%
  mutate(panel = ifelse(arm == "ventilated", LABELS[marker],
                        paste0(LABELS[marker], "\n", ifelse(startsWith(arm, "ventilated"), "ventilated, ICU clock", "no-support control, ICU clock"))))
PANEL_LEVELS <- unique(unlist(lapply(names(LABELS), function(m) c(LABELS[[m]], sort(unique(pd0$panel[pd0$marker == m & pd0$panel != LABELS[[m]]]))))))
pd <- pd0 %>%
  mutate(marker_key = marker, marker = factor(panel, levels = PANEL_LEVELS), alt = factor(size_label(alt), levels = size_label(alts)),
         adjustment = factor(adjustment, levels = rev(unname(ADJ))),
         # AKI on the hazard-ratio scale, the slopes as the change in the daily slope (x 100: % per day)
         est = ifelse(marker_key == "aki", exp(effect_01), 100 * effect_01),
         lo = ifelse(marker_key == "aki", exp(lo_01), 100 * lo_01), hi = ifelse(marker_key == "aki", exp(hi_01), 100 * hi_01),
         ref = ifelse(marker_key == "aki", 1, 0),
         lab = ifelse(is.finite(lambda_resid_sd), sprintf("SD lambda %.3f (%.0f%% left)", lambda_resid_sd, 100 * share_lambda_left), ""),
         identifiable = !is.finite(lambda_resid_sd) | lambda_resid_sd >= IDENTIFIABLE_SD)
p <- ggplot(pd, aes(x = est, y = adjustment, xmin = lo, xmax = hi, alpha = identifiable)) +
  geom_vline(aes(xintercept = ref), colour = "grey50") + geom_pointrange(size = 0.25) +
  geom_text(aes(label = lab), vjust = -0.8, size = 2.2) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
  facet_grid(alt ~ marker, scales = "free_x") +   # each marker its own x scale
  labs(x = "per 0.1 log units of lambda at a fixed PBW, toward injury (95% CI). Markers: change in the daily slope of the log marker (% per day; vasopressor dose: of its log mean); any vasopressor: of its probability (percentage points per day). AKI: hazard ratio",
       y = "adjustment", title = "Organ injury: does PBW's error against predicted FVC predict injury? (no joint model)",
       subtitle = paste("Ventilated patients, on the ventilator to day 7. Right of the line = more injury where PBW over-states this size. Label: residual SD of lambda given log PBW and the adjustment, and the share of its unadjusted SD left (greyed below 0.02).",
                        "ICU-clock columns: both arms from ICU admission; the never-intubated hypoxemic control has no tidal volume, so no strain (gamma should be 0).", sep = "\n")) +
  theme_bw(base_size = 9)
ggsave(file.path(out_dir, paste0("injury_quick_fig_", site, ".png")), p, width = 21, height = 11, dpi = 150)
# ---- T8 index markers: creatinine and platelets at the index, both arms --------------
# The two-term model on the index values, in the ventilated cohort and in the
# no-support control (written by the size-analysis writer, surrogate_ prefix).
local({
  SCRIPT <- "06_injury_slopes (index markers)"
  source(file.path("code", "lib", "surrogate_setup.R"), local = TRUE)
  nc <- bind_rows(
    grid_fit(vent %>% filter(creatinine > 0) %>% mutate(y = log(creatinine)), "y", "zlsf", adj_set = c("none", "age"), label = "log creatinine (index)"),
    grid_fit(vent %>% filter(platelet_count > 0) %>% mutate(y = log(platelet_count)), "y", "zlsf", adj_set = c("none", "age"), label = "log platelets (index)"),
    grid_fit(ctrl %>% filter(creatinine > 0) %>% mutate(y = log(creatinine)), "y", "zlsf", adj_set = c("none", "age"), label = "log creatinine (index), no-support control"),
    grid_fit(ctrl %>% filter(platelet_count > 0) %>% mutate(y = log(platelet_count)), "y", "zlsf", adj_set = c("none", "age"), label = "log platelets (index), no-support control")) %>%
    mutate(site = site, .before = 1)
  write_out(nc, "negative_control")
})

message("injury_quick [", site, "]: done in ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min -> ", out_dir)
