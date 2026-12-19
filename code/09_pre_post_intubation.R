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

patients <- with_lsmall(as.data.frame(load_causal_patients(config)))
message("pre_post [", site, "]: ", sum(patients$vent == 1), " ventilated patients; before = ", 24 * PRE_DAYS,
        " h before intubation; after = ", 24 * PRE_DAYS, " h (primary) or to day ", ON_DAYS, " (sensitivity), each to extubation")

rows <- list(); coverage <- list()
for (m in markers) {
  panel_all <- tryCatch(as.data.frame(load_injury_outcome(config, patients, m)), error = function(e) { message("  ", m, ": ", conditionMessage(e)); NULL })
  if (is.null(panel_all) || !nrow(panel_all)) next
  sign <- INJURY_OUTCOMES$sign[INJURY_OUTCOMES$marker == m]
  family <- INJURY_OUTCOMES$family[INJURY_OUTCOMES$marker == m]
  for (w in names(PREPOST_WINDOWS)) {
    panel <- prepost_window_panel(panel_all, w)
    coverage[[paste(m, w)]] <- prepost_coverage(patients, panel, m) %>%
      mutate(window = w, window_label = prepost_window_label(w), on_days = PREPOST_WINDOWS[[w]], .after = marker)
    message("  ", m, ", ", prepost_window_label(w), ": ", coverage[[paste(m, w)]]$n_both,
            " ventilated patients with measurements in both periods")
    for (f in names(PREPOST_FORMS)) for (a in prepost_arms(f))
      rows[[length(rows) + 1]] <- fit_prepost(patients, panel, f, a, family, sign, vtpbw = CAUSAL_VTPBW) %>%
        mutate(marker = m, window = w, window_label = prepost_window_label(w), .before = 1)
  }
}
res <- bind_rows(rows)
if (nrow(res)) res <- res %>%
  mutate(exposure = PREPOST_FORM_LABELS[form], .after = form) %>%
  mutate(effect_01 = 0.1 * estimate, lo_01 = 0.1 * (estimate - 1.96 * se), hi_01 = 0.1 * (estimate + 1.96 * se),
         unit = "per 0.1 log units of a smaller predicted lung, toward injury; slope of the log marker per day (vasopressor dose: of its log mean)")
write_out(res, "")
write_out(bind_rows(coverage), "_coverage")
message("pre_post [", site, "]: done in ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min -> ", out_dir)
