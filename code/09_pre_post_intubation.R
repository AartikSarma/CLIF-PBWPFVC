# =============================================================================
# 09 Before and after intubation: a within-patient negative control (fast; no joint model)
# =============================================================================
# Run after 01_build_cohorts.R. The runner's stage: --stages pre_post.
#
# Predicted lung size can act on a marker through strain only once the ventilator is
# on. If a smaller predicted lung already goes with a worse course in the days BEFORE
# intubation, that is confounding (older, smaller patients doing worse anyway), not
# strain. So each ventilated patient's slope of the marker is read twice, before
# intubation and on the ventilator, and the model asks how the lung-size gradient
# changes at intubation:
#     slope = on * (severity + adjustment + exposure) + log VT/PBW (on the ventilator)
# within patient-phase, least squares with standard errors clustered by patient
# (vasopressor dose: the conditional Poisson model of 06, zeros kept). Read three
# numbers per marker: the gradient before intubation (expected 0 under strain alone),
# on the ventilator, and their difference (the change at intubation). A difference
# with a flat pre-intubation gradient argues against confounding by age or frailty;
# a pre-intubation gradient as large as the one on the ventilator argues for it.
#
# Two additions answer what that contrast alone cannot (lib/injury_common.R):
#   the day-by-day profile   the lung-size gap on each day from 3 days before to 7 days
#       after intubation, against the last 24 h before it, with a test that the days
#       before are flat. It needs one measurement in each period, not two, so it reads
#       more patients.
#   the comparison event     an illness that steepens at intubation would steepen the
#       gradient without any strain. Hypoxemic patients who start high-flow oxygen or
#       non-invasive ventilation and are never intubated also worsen, with no set tidal
#       volume. The estimate is the change at intubation minus the change at that event.
# Every estimate carries mde80, the smallest true effect it would find with 80% power: a
# "flat" pre-intubation gradient rules out only gradients larger than that.
#
# Windows (lib/causal_common.R, lib/injury_common.R's PREPOST_WINDOWS): before = the 3
# days (72 h) before the first invasive-ventilation record of the stay
# (PBWPFVC_CAUSAL_PRE_DAYS). After, two windows, each ending at extubation if earlier:
#   matched (primary)   the same 72 h after intubation, so both slopes cover stretches
#                       of the same length (a 7-day slope averages the steep first
#                       days with a later plateau or recovery and dilutes the gradient)
#   to_day7 (sensitivity) to day 7 (PBWPFVC_CAUSAL_ON_DAYS), the window of 06 and 08
# Each phase needs two measurements at least 6 h apart, and a patient enters only with
# both phases. 72 h is the library's pre phase, wide enough to catch two routine daily
# labs before most ward intubations; patients intubated in the ED or operating room
# soon after arrival have no pre phase and drop out (the coverage table counts them,
# per window).
# The profile, the mean gaps and the comparison event read to day 7 (days 0 to 6).
# Markers: platelets (fall), creatinine (rise), vasopressor dose (rise; the highest
#   norepinephrine-equivalent rate in each 6 h bin, 0 when none, as 06). No OSI: it
#   needs a ventilator. PBWPFVC_PREPOST_MARKERS overrides.
# Exposures, as the joint models' two forms, per 0.1 log units of a SMALLER predicted lung:
#   PBW/PFVC at a fixed PBW   log(PBW/PFVC) beside log PBW
#   PFVC alone                -log PFVC, no PBW term
# Adjustment: severity only (index SOFA and S/F, as 06's slopes), then one of age
#   (4-df spline), sex or race, and height (3-df spline) for PFVC alone, each allowed
#   its own slope before and on the ventilator.
#
# Outputs (final/surrogate/, masked when written: counts under min_cell_size read "<10"):
#   prepost_<site>.csv            per marker, window, exposure, adjustment and period: the
#                                 gradient toward injury per log unit, its SE, patients
#   prepost_coverage_<site>.csv   per marker and window: ventilated patients; with a pre phase, an
#                                 on phase, both; (vasopressor dose) both with any dose
#                                 before intubation, the only ones its model reads
#   prepost_profile_<site>.csv    per marker, exposure, adjustment and day: the gap against
#                                 the last 24 h before intubation; the mean over days 0 to 6;
#                                 the test of the days before
#   prepost_comparison_<site>.csv the change at intubation, the change at HFNC or NIV in the
#                                 never-intubated, and their difference (S/F as severity),
#                                 as slopes and as the profiles' mean gaps. "difference in
#                                 mean gaps" is the design's main estimate: it cancels an
#                                 illness gradient common to both groups and reads the most
#                                 patients (code/dev/rigor_prepost_sim.R)
# Usage: uvr run code/09_pre_post_intubation.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(arrow) })
source("utils/config.R")
source(here::here("code", "lib", "biotrauma_grid.R"))
source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "lib", "surrogate_common.R"))   # masking
source(here::here("code", "lib", "injury_common.R"))

t_start <- Sys.time()
site <- config$site_name
out_dir <- final_dir_for("surrogate")
min_cell <- site_min_cell(config)
write_out <- function(x, name)
  write_masked_csv(x %>% mutate(site = site, .before = 1), file.path(out_dir, paste0("prepost", name, "_", site, ".csv")), min_cell)
markers <- trimws(strsplit(Sys.getenv("PBWPFVC_PREPOST_MARKERS", "platelets,creatinine,pressor_dose"), ",")[[1]])
markers <- intersect(markers, c("platelets", "creatinine", "pressor_dose", "pressor_any"))   # markers with a pre-intubation record

patients_raw <- load_causal_patients(config)
patients <- with_lsmall(as.data.frame(patients_raw))
message("pre_post [", site, "]: ", sum(patients$vent == 1), " ventilated patients; before = ", 24 * PRE_DAYS,
        " h before intubation; after = ", 24 * PRE_DAYS, " h (primary) or to day ", ON_DAYS, " (sensitivity), each to extubation")

comparison <- tryCatch(load_comparison_event(config, patients[patients$vent == 1, ]),
                       error = function(e) { message("  comparison event left out: ", conditionMessage(e)); NULL })
# never-intubated stays left out because their cleaned record shows invasive
# ventilation (waterfall_imv_ids): counted here and in the coverage table
masked_n <- function(n) if (is.na(n)) "NA" else if (n > 0 && n < min_cell) paste0("<", min_cell) else as.character(n)
n_comparison_imv <- if (is.null(comparison)) NA_integer_ else { k <- attr(comparison, "n_excluded_imv"); if (is.null(k)) 0L else as.integer(k) }
if (!is.null(comparison)) message("  comparison event: ", masked_n(n_comparison_imv),
                                  " never-intubated stay(s) left out: their cleaned record shows invasive ventilation")
both <- if (!is.null(comparison) && nrow(comparison)) with_comparison_event(patients, comparison) else NULL
if (!is.null(both)) message("  comparison event: ", sum(both$vent == 0), " never-intubated hypoxemic patients starting HFNC or NIV")

rows <- list(); coverage <- list(); profile <- list(); contrast <- list()
for (m in markers) {
  panel_all <- tryCatch(as.data.frame(load_injury_outcome(config, patients, m)), error = function(e) { message("  ", m, ": ", conditionMessage(e)); NULL })
  if (is.null(panel_all) || !nrow(panel_all)) next
  sign <- INJURY_OUTCOMES$sign[INJURY_OUTCOMES$marker == m]
  family <- INJURY_OUTCOMES$family[INJURY_OUTCOMES$marker == m]
  for (w in names(PREPOST_WINDOWS)) {
    panel <- prepost_window_panel(panel_all, w)
    coverage[[paste(m, w)]] <- prepost_coverage(patients, panel, m) %>%
      mutate(window = w, window_label = prepost_window_label(w), on_days = PREPOST_WINDOWS[[w]], .after = marker) %>%
      mutate(n_comparison_excluded_imv = n_comparison_imv)
    message("  ", m, ", ", prepost_window_label(w), ": ", coverage[[paste(m, w)]]$n_both,
            " ventilated patients with measurements in both periods")
    for (f in names(PREPOST_FORMS)) for (a in prepost_arms(f))
      rows[[length(rows) + 1]] <- fit_prepost(patients, panel, f, a, family, sign, vtpbw = CAUSAL_VTPBW) %>%
        mutate(marker = m, window = w, window_label = prepost_window_label(w), .before = 1)
  }
  # the profile keeps patients with a single measurement in a period
  loose <- tryCatch(as.data.frame(load_injury_outcome(config, patients, m, complete = FALSE)), error = function(e) NULL)
  if (!is.null(loose)) for (f in names(PREPOST_FORMS)) for (a in prepost_arms(f))
    profile[[length(profile) + 1]] <- fit_prepost_profile(patients, loose, f, a, family, sign, vtpbw = CAUSAL_VTPBW) %>% mutate(marker = m, .before = 1)
  if (!is.null(both)) {
    pl <- tryCatch(as.data.frame(load_injury_outcome(config, both, m, complete = FALSE)), error = function(e) NULL)
    if (!is.null(pl)) for (f in names(PREPOST_FORMS)) for (a in prepost_arms(f))
      contrast[[length(contrast) + 1]] <- fit_profile_comparison(both, pl, f, a, family, sign, vtpbw = CAUSAL_VTPBW) %>% mutate(marker = m, .before = 1)
    pb <- tryCatch(as.data.frame(load_injury_outcome(config, both, m)), error = function(e) { message("  ", m, ", comparison: ", conditionMessage(e)); NULL })
    if (!is.null(pb)) for (f in names(PREPOST_FORMS)) for (a in prepost_arms(f))
      contrast[[length(contrast) + 1]] <- fit_prepost_comparison(both, pb, f, a, family, sign, vtpbw = CAUSAL_VTPBW) %>% mutate(marker = m, .before = 1)
  }
}
SLOPE_UNIT <- "per 0.1 log units of a smaller predicted lung, toward injury; slope of the log marker per day (vasopressor dose: of its log mean)"
GAP_UNIT <- "per 0.1 log units of a smaller predicted lung, toward injury; log marker against the last 24 h before intubation (vasopressor dose: its log mean)"
finish <- function(d, unit) if (!nrow(d)) d else d %>%
  mutate(exposure = PREPOST_FORM_LABELS[form], .after = form) %>%
  mutate(effect_01 = 0.1 * estimate, lo_01 = 0.1 * (estimate - 1.96 * se), hi_01 = 0.1 * (estimate + 1.96 * se),
         mde80_01 = 0.1 * mde80(se), unit = unit)
write_out(finish(bind_rows(rows), SLOPE_UNIT), "")
if (length(profile)) write_out(finish(bind_rows(profile), GAP_UNIT), "_profile")
for (d in contrast) if (any(is.na(d$estimate)))
  message("  ", d$marker[1], ", ", d$form[1], ", ", d$adjustment[1], ": not estimable: ", paste(d$quantity[is.na(d$estimate)], collapse = ", "))
if (length(contrast)) write_out(finish(bind_rows(contrast), SLOPE_UNIT) %>%
                                  mutate(unit = if_else(grepl("mean gap", quantity), GAP_UNIT, SLOPE_UNIT)), "_comparison")
write_out(bind_rows(coverage), "_coverage")
message("pre_post [", site, "]: done in ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min -> ", out_dir)
