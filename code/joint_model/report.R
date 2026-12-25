# =============================================================================
# Script 23 (report): Biotrauma joint models -- contrasts, movement, associations
# PBW vs PFVC Replication Using CLIF Data
# =============================================================================
#
# Reads the fit bundles joint_model/fit.R saved and writes the aggregate,
# poolable tables, all tagged {tag} as the fit's own files:
#
#   final/jm_level_contrast_{tag}.csv   figure 4A: the marker difference per SD of
#       log PFVC (or per log unit of each GLI piece) at each horizon, level plus
#       divergence x time, from the joint posterior draws
#   final/jm_mean_gap_{tag}.csv         the injury summary: the marker difference per SD
#       of log PFVC averaged over trajectory days 1 to H (the area under the
#       difference-by-day curve divided by its length), from the same posterior draws,
#       so its interval is exact. Since Dec 22 it is the CHANGE in that difference
#       since day 0 (day 0 is the first outcome row, joint_model/fit.R): with the
#       lung-size term linear in time, the rate times the mean day (4 on a 7-day
#       panel). The difference already there on day 0, which ventilation cannot
#       explain, is beside it (day0_estimate, day0_lo, day0_hi). In the free form
#       (PBWPFVC_JM_BASELINE=free) it is the level plus the rate times the mean day. It
#       replaces the rate per day as the figures' summary (Dec 17), the rate staying in
#       jm_estimates_ and jm_lme_check_
#   final/jm_movement_{tag}.csv         the observed mean change from baseline by
#       day (descriptive), read by 27 before a control's divergence
#   final/jm_lme_check_{tag}.csv        the level, divergence and mean-gap terms from the joint
#       model beside the same terms from the longitudinal submodel fitted alone (no
#       death or extubation correction), each with its interval, and their difference:
#       whether the hazard links move the answer (the logistic mixed model for any
#       vasopressor, on the log-odds scale)
#   final/jm_association_hr_{tag}.csv   hazard ratio for each cause (death;
#       extubation, or escalation in the control; RRT in the rrtcause_ fits) per SD
#       of the current log marker (value) and per unit slope; the cause is the
#       survival stratum's own name
#
# Convergence: the figure's estimates are gated on the lung-size terms (rhat_gate, from
# size_terms_rhat <= 1.1, lib/biotrauma_grid.R); the hazard-link convergence is reported
# (hazard_rhat) and read with the longitudinal-only comparison (jm_lme_check_*). The
# hazard-ratio table keeps its own gate on the association terms, which it reports.
#
# Each fit read here runs on one clock: days from t0, the index, or ICU admission for
# the ventilated arm on IMV at ICU admission and the controls (PBWPFVC_JM_CLOCK,
# lib/biotrauma_grid.R), every cause (death, extubation or escalation, RRT) on it, each
# patient entering the survival submodel at their first trajectory day; the baseline
# marker is its value in the first 24 h after t0 (day 0).
# The dose terms (VT/PBW at the index, and the previous day's VT/PBW minus the index)
# are not reported: the manuscript does not read the dose inside the band, which is
# confounded by indication.
#
# Switches (environment), each as set for the fit being reported:
#   PBWPFVC_JM_MODIFIER    size form (default pfvc)
#   PBWPFVC_JM_RRT_EVENT   1 = the creatinine fit with dialysis as a third competing
#                          cause, written as rrtcause_ tables (default 0)
#   PBWPFVC_JM_MARKERS     comma list; report only these markers and merge their rows
#                          into the existing tables (default: every marker fitted)
#   PBWPFVC_JM_ICU_DAY0    1 = the ventilated patients on IMV at ICU admission (default 0)
#   PBWPFVC_JM_SEV_CENTER  a control read at the ventilated severity (default none)
#   PBWPFVC_JM_SF_BAND     "lo,hi": the index SF band (the hypoxemic control; default none)
#   PBWPFVC_JM_NO_LAGS     1 = the fit without the previous-day SF and pressor terms (default 0)
#   PBWPFVC_JM_GRID, PBWPFVC_JM_HORIZON   grid and window (default daily, 7 days)
#   PBWPFVC_JM_BASELINE    baseline form (default outcome)
# The restrictions, grid and window are read through lib/biotrauma_grid.R, which builds
# the tag from them (day0_, sevstd_, sf<lo>to<hi>_, nolag_, nodose_, in that order).
# PBWPFVC_VTPBW_GATE=0 (the ungated cohort) changes the folder, final/ungated/, not the tag.
# Figure 5 = PBWPFVC_JM_MODIFIER=pfvc, daily grid, 7 days, as set by 08_injury_joint_model.R.
#
# Usage: uvr run code/joint_model/report.R
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(splines)
  library(nlme)
  library(survival)
  library(JMbayes2)
  library(GLMMadaptive)   # fixef() for the logistic mixed model of the any-pressor fit
})
rm(list = ls())
source("utils/config.R")

site_name  <- config$site_name
output_dir <- config$output_dir
final_dir  <- final_dir_for("injury")
source(here("code", "lib", "biotrauma_grid.R"))
source(here("code", "lib", "masking.R"))   # every exported table is masked
write_csv <- function(x, file, ...) write_masked_csv(x, file, site_min_cell(config), extra_counts = JM_EXTRA_COUNTS)
JM_EXTRA_COUNTS <- c("patient_days", "nonpositive_set_missing", "esrd_censored_day0", "rrt_before_index", "rrt_within_horizon",
                     "creatinine_days_removed_rrt", "lag_missing_rows", "plateau_subset_ge2")   # JM_GRID, STEP, JM_HORIZON, N_PERIODS, h_suffix
BASELINE_FORM <- Sys.getenv("PBWPFVC_JM_BASELINE", "outcome")
DAY0_OUTCOME  <- BASELINE_FORM == "outcome"
MOD_FORM      <- Sys.getenv("PBWPFVC_JM_MODIFIER", "pfvc")   # figure 4
# RRT as a third competing cause (creatinine only): its own tables and its own
# bundles, so the two-cause primary is never overwritten by the sensitivity
RRT_EVENT     <- identical(Sys.getenv("PBWPFVC_JM_RRT_EVENT", "0"), "1")
stopifnot(MOD_FORM %in% c("disc", "saturated", "none", "pfvc", "disc_level", "channels", "vtpfvc", "pfvc_dose", "pfvc25", "disc25_level",
                        "twoterm_pfvc"))   # twoterm_pfvc: log PBW/PFVC (ldisc_sd) at a fixed PBW
out_tag  <- paste0(if (RRT_EVENT) "rrtcause_" else "", restrict_tag,
                   if (BASELINE_FORM != "outcome") paste0(BASELINE_FORM, "_") else "",
                   if (MOD_FORM != "disc") paste0(MOD_FORM, "_") else "",
                   h_suffix, "_", site_name)
N_DRAWS <- 1000L
set.seed(20260913)

manifest <- read_csv(file.path(final_dir, paste0("jm_manifest_", out_tag, ".csv")), show_col_types = FALSE)
# why each marker has no fit, from the manifest (skipped for too few patients or
# deaths, or failed), for the messages below
why_not <- function(m) {
  r <- manifest %>% filter(marker %in% m) %>% distinct(marker, status, reason)
  paste(paste0(r$marker, " ", r$status, ifelse(is.na(r$reason), "", paste0(" (", r$reason, ")"))), collapse = "; ")
}
# An arm where no fit ran (a thin control) is a skip, not an error:
# say so and stop cleanly, so a runner over many arms carries on.
if (!any(manifest$status %in% c("converged", "rhat_fail"))) {
  message("nothing to report for ", out_tag, ": no fit ran: ", why_not(unique(manifest$marker)))
  quit(save = "no", status = 0)
}
est_tbl <- read_csv(file.path(final_dir, paste0("jm_estimates_", out_tag, ".csv")), show_col_types = FALSE)
# The gate, from the estimates table (so every fit is gated the same way, whatever its
# manifest carries): the lung-size terms for everything the figure reads
# (fit_convergence(), lib/biotrauma_grid.R); the association block for the hazard
# ratios, which ARE the association terms; the hazard links reported beside them.
size_gates <- fit_convergence(est_tbl, MOD_FORM) %>%
  left_join(est_tbl %>% group_by(marker, model, adjustment) %>%
              summarise(association_rhat = suppressWarnings(max(rhat[block == "association"], na.rm = TRUE)), .groups = "drop") %>%
              mutate(association_rhat = if_else(is.finite(association_rhat), association_rhat, NA_real_)),
            by = c("marker", "model", "adjustment"))
manifest <- manifest %>% select(-any_of(c("size_terms_rhat", "size_gate", "hazard_rhat", "hazard_gate", "association_rhat"))) %>%
  left_join(size_gates, by = c("marker", "model", "adjustment"))
usable <- manifest %>% filter(status %in% c("converged", "rhat_fail"))
# PBWPFVC_JM_MARKERS restricts the report to those markers, as it does the fit:
# re-reading every bundle costs minutes per marker, and a run that added one
# marker should not have to redo the rest. Each table is then merged on write,
# replacing only its own marker rows (`report_write` below). The figures are
# drawn from the tables afterwards, so they still show every marker.
want_markers <- trimws(strsplit(Sys.getenv("PBWPFVC_JM_MARKERS", ""), ",")[[1]])
if (length(want_markers) && nzchar(want_markers[1])) {
  # a requested marker without a usable fit (skipped or failed in this arm) is named
  # and left out; the others are reported
  missing <- setdiff(want_markers, unique(usable$marker))
  if (length(missing)) message("no usable fit in ", out_tag, " for: ", why_not(missing),
                               if (!length(intersect(missing, manifest$marker))) " (not in the manifest)" else "")
  usable <- usable %>% filter(marker %in% want_markers)
  if (!nrow(usable)) {
    message("nothing to report for ", out_tag, " among ", paste(want_markers, collapse = ", "))
    quit(save = "no", status = 0)
  }
  message("restricted to markers: ", paste(want_markers, collapse = ", "))
}
RESTRICTED <- length(want_markers) && nzchar(want_markers[1])
# merge on write: keep the rows of markers this run did not refit (unless
# PBWPFVC_JM_REPLACE_TABLES=1, lib/biotrauma_grid.R)
report_write <- function(new, name) {
  path <- file.path(final_dir, paste0("jm_", name, "_", out_tag, ".csv"))
  if (RESTRICTED && !REPLACE_TABLES && file.exists(path) && nrow(new)) {
    old <- read_csv(path, show_col_types = FALSE) %>% filter(!marker %in% want_markers)
    as_text <- function(d) d %>% mutate(across(everything(), as.character))
    if (nrow(old)) {
      message("  ", name, ": kept ", nrow(old), " rows from other markers")
      new <- bind_rows(as_text(old), as_text(new))
    }
  }
  if (nrow(new)) write_csv(new, path)
}
if (nrow(usable) == 0L) stop("No fitted joint models in the manifest for ", out_tag)
message("=== joint_model/report (", out_tag, "): ", nrow(usable), " fits, of which ",
        sum(usable$size_gate, na.rm = TRUE), " pass the lung-size R-hat gate ===")

# --- posterior draws of the longitudinal fixed effects, stacked across chains
beta_draws <- function(jm, lme_fit) {
  b <- do.call(rbind, jm$mcmc$betas1)
  ref <- names(fixef(lme_fit))
  if (is.null(colnames(b))) colnames(b) <- ref
  stopifnot(all(ref %in% colnames(b)))
  b[, ref, drop = FALSE]
}
assoc_rows <- list()
level_rows <- list(); movement_rows <- list(); lme_check_rows <- list(); gap_rows <- list()
# Horizons for the level contrast: one per day out to the run's own endpoint,
# plus the endpoint itself when the horizon is not a whole number of days. Even
# spacing, because the contrast is a level plus a rate times time and a reader
# comparing rows is reading a slope off the page.
# t = 0 is included so the trend panel starts at the index rather than at day 1.
# The contrast there is the level term alone, which is an extrapolation: no
# marker row exists at day 0 (the day-0 value is the baseline, and each trajectory
# starts on day 1), so read it as the model's anchor, not as data.
# With day 0 as an outcome the contrast is the change since day 0, which is 0 at t = 0
# by definition, so that row is left out.
LEVEL_HOURS <- sort(unique(c(if (!DAY0_OUTCOME) 0, seq(24, floor(JM_HORIZON) * 24, by = 24), JM_HORIZON * 24)))
CONTRAST_REFERENCE <- if (DAY0_OUTCOME) "change since day 0" else "same day-0 value"
# The injury summary (jm_mean_gap_): the difference averaged over trajectory days 1 to
# H, the days that hold marker rows. The average of the daily contrasts is the area
# under the difference-by-day curve over those days divided by their number; it reads
# whatever shape the time terms have, and with a lung-size term linear in time it is the
# level plus the rate times the mean day. A panel shorter than a day has no such summary.
GAP_DAYS <- seq_len(floor(JM_HORIZON + 1e-9))
GAP_TERM <- if (length(GAP_DAYS)) sprintf("mean gap days %d-%d", min(GAP_DAYS), max(GAP_DAYS)) else NA_character_

for (i in seq_len(nrow(usable))) {
  u <- usable[i, ]
  tag <- paste(u$marker, u$model, u$adjustment, sep = "_")
  f <- file.path(output_dir, paste0("jm_fit_", tag, "_", BASELINE_FORM,
                                    if (MOD_FORM != "disc") paste0("_", MOD_FORM) else "",
                                    if (RRT_EVENT && u$marker == "creatinine") "_rrtcause" else "",
                                    restrict_sfx_for(u$marker), "_", h_suffix, ".rds"))
  if (!file.exists(f)) stop("fit bundle missing: ", f)
  b <- readRDS(f); jm <- b$jm; ld <- b$long_data
  draws <- beta_draws(jm, b$lme)
  keep <- sample.int(nrow(draws), min(N_DRAWS, nrow(draws)))
  draws <- draws[keep, , drop = FALSE]
  binary <- isTRUE(b$binary)
  # How much the marker moves at all, by day: the observed change from baseline among
  # patients still observed (descriptive, survivor-selected, not a model quantity). A
  # control cohort whose marker does not move cannot show a divergence by lung size,
  # so this is read BEFORE its divergence term.
  # (the dose part has a change from baseline only for patients on a pressor at day 0)
  movement_rows[[length(movement_rows) + 1L]] <- ld %>%
    filter(if ("on_y0" %in% names(ld)) on_y0 == 1 else TRUE) %>%
    mutate(change = if (binary) NA_real_ else if (BASELINE_FORM == "offset") log_y else log_y - log_y0,
           day = floor(vent_day + 1e-9)) %>%
    filter(day >= 1) %>%
    group_by(hospitalization_id, day) %>%
    summarise(change = mean(change), level = mean(log_y), .groups = "drop") %>%
    group_by(day) %>%
    summarise(n_patients = n(), mean_change = mean(change), sd_change = sd(change),
              mean_abs_change = mean(abs(change)), mean_level = mean(level), .groups = "drop") %>%
    mutate(marker = u$marker, model = u$model, adjustment = u$adjustment, binary = binary, .before = 1)
  sd_log_y <- if (binary) 1 else sd(ld$log_y)   # binary outcome: report on the log-odds scale
  gate_size  <- isTRUE(u$size_gate)
  gate_assoc <- isTRUE(passes_rhat_gate(u$association_rhat))
  message(sprintf("  %-40s size terms %s, hazard links %s (association %s)", tag,
                  if (gate_size) sprintf("pass (%.2f)", u$size_terms_rhat) else sprintf("FAIL (%.2f)", u$size_terms_rhat),
                  if (isTRUE(u$hazard_gate)) sprintf("pass (%.2f)", u$hazard_rhat) else sprintf("FAIL (%.2f)", u$hazard_rhat),
                  if (gate_assoc) "pass" else sprintf("FAIL (%.2f)", u$association_rhat)))
  movement_rows[[length(movement_rows)]] <- movement_rows[[length(movement_rows)]] %>%
    mutate(size_gate = gate_size, size_terms_rhat = u$size_terms_rhat)

  # ---- PFVC-level question: marker difference per SD of log PFVC (or of log
  #      PBW/PFVC) at each horizon hour within the grid, level + divergence x time,
  #      from the joint posterior (death before H handled by the shared random effects)
  #      Channels form: one contrast per GLI piece (per log unit of the piece), and
  #      a Wald test on the posterior mean and covariance of the four contrasts
  #      that they are equal (equal = lung size is the operative quantity).
  contrast_draws <- function(ex, hh) {
    tcol <- intersect(c(paste0(ex, ":vent_day"), paste0("vent_day:", ex)), colnames(draws))   # R orders the pair by appearance
    (if (DAY0_OUTCOME) 0 else draws[, ex]) + (if (length(tcol)) draws[, tcol[1]] else 0) * hh / 24
  }
  for (hh in LEVEL_HOURS[LEVEL_HOURS <= JM_HORIZON * 24]) {
    exs <- intersect(c("log_pfvc_sd", "ldisc_sd", "log_pfvc25_sd", "ldisc25_sd", "vtpfvc_c", CHANNELS), colnames(draws))
    if (!length(exs)) next
    V <- sapply(exs, contrast_draws, hh = hh)                       # draws x exposures
    p_equal <- if (all(CHANNELS %in% exs)) channels_equal_p(colMeans(V[, CHANNELS]), cov(V[, CHANNELS])) else NA_real_
    for (ex in exs) {
      v <- V[, ex]
      level_rows[[length(level_rows) + 1L]] <- tibble(
        marker = u$marker, model = u$model, adjustment = u$adjustment, exposure = ex, horizon_h = hh,
        estimate = mean(v), lo = quantile(v, 0.025), hi = quantile(v, 0.975),
        p_gt0 = mean(v > 0), per_sd_marker = if (binary) NA_real_ else mean(v) / sd_log_y,
        unit = if (ex %in% CHANNELS) "per log unit of the piece" else if (ex == "vtpfvc_c") "per point of VT/PFVC (% of predicted FVC)" else "per SD of the exposure",
        p_equal = if (ex %in% CHANNELS) p_equal else NA_real_,
        scale = if (binary) "log-odds of any pressor" else "log marker",
        n_patients = u$n_patients, n_deaths = u$n_deaths,
        rhat_gate = gate_size, size_terms_rhat = u$size_terms_rhat,
        hazard_rhat = u$hazard_rhat, association_rhat = u$association_rhat)
    }
  }
  # ---- the injury summary: each draw's contrast averaged over days 1 to H, so the
  #      interval is the posterior interval of the average itself
  gap_exs <- intersect(c("log_pfvc_sd", "ldisc_sd", "log_pfvc25_sd", "ldisc25_sd", "vtpfvc_c", CHANNELS), colnames(draws))
  if (length(GAP_DAYS)) for (ex in gap_exs) {
    v <- rowMeans(sapply(GAP_DAYS * 24, function(hh) contrast_draws(ex, hh)))
    gap_rows[[length(gap_rows) + 1L]] <- tibble(
      marker = u$marker, model = u$model, adjustment = u$adjustment, exposure = ex,
      summary = GAP_TERM, from_day = min(GAP_DAYS), to_day = max(GAP_DAYS),
      estimate = mean(v), lo = quantile(v, 0.025), hi = quantile(v, 0.975),
      p_gt0 = mean(v > 0), per_sd_marker = if (binary) NA_real_ else mean(v) / sd_log_y,
      reference = CONTRAST_REFERENCE,
      day0_estimate = if (DAY0_OUTCOME) mean(draws[, ex]) else NA_real_,
      day0_lo = if (DAY0_OUTCOME) quantile(draws[, ex], 0.025) else NA_real_,
      day0_hi = if (DAY0_OUTCOME) quantile(draws[, ex], 0.975) else NA_real_,
      unit = if (ex %in% CHANNELS) "per log unit of the piece" else if (ex == "vtpfvc_c") "per point of VT/PFVC (% of predicted FVC)" else "per SD of the exposure",
      scale = if (binary) "log-odds of any pressor" else "log marker",
      n_patients = u$n_patients, n_deaths = u$n_deaths,
      rhat_gate = gate_size, size_terms_rhat = u$size_terms_rhat,
      hazard_rhat = u$hazard_rhat, association_rhat = u$association_rhat)
  }

  # ---- does the death correction move the answer? The fit bundle carries the
  #      longitudinal submodel as fitted alone (nlme, before the joint model), so the
  #      size terms can be read with and without the linkage to death and extubation.
  #      If the hazard or association block fails R-hat but the joint model's level
  #      and divergence agree with the LME's, the unconverged blocks are not what the
  #      estimate rests on. For the yes/no marker (any_pressor) the longitudinal
  #      submodel is the logistic mixed model (GLMMadaptive) fitted before the joint
  #      model, read the same way on the log-odds scale: its fixed effects and their
  #      covariance (the fixed-effects block only; the full vcov also holds the
  #      random-effects variances).
  if (inherits(b$lme, "lme") || inherits(b$lme, "MixMod")) {
    if (inherits(b$lme, "MixMod")) {
      fe <- GLMMadaptive::fixef(b$lme); fe_v <- vcov(b$lme, parm = "fixed-effects")
    } else {
      fe <- nlme::fixef(b$lme); fe_v <- vcov(b$lme)
    }
    for (ex in intersect(c("log_pfvc_sd", "ldisc_sd", "log_pfvc25_sd", "ldisc25_sd", "vtpfvc_c", CHANNELS), colnames(draws))) {
      rate <- intersect(c(paste0(ex, ":vent_day"), paste0("vent_day:", ex)), colnames(draws))
      # the mean gap over days 1 to H is the level plus the rate times the mean day
      # (time enters the lung-size terms linearly), so for the longitudinal model alone
      # it is that linear combination of its fixed effects, with its variance
      gap_ok <- length(GAP_DAYS) && ex %in% names(fe) && (!length(rate) || rate[1] %in% names(fe))
      for (tm in c(ex, rate, if (gap_ok) "gap")) {
        if (tm == "gap") {
          gap_terms <- c(ex, head(rate, 1))
          w <- setNames(c(if (DAY0_OUTCOME) 0 else 1, rep(mean(GAP_DAYS), length(gap_terms) - 1)), gap_terms)
          v <- as.vector(draws[, names(w), drop = FALSE] %*% w)
          lme_est <- sum(w * fe[names(w)])
          lme_se  <- sqrt(as.numeric(t(w) %*% as.matrix(fe_v[names(w), names(w)]) %*% w))
        } else {
          if (!tm %in% names(fe)) next
          v <- draws[, tm]
          lme_est <- unname(fe[[tm]]); lme_se <- sqrt(fe_v[tm, tm])
        }
        lme_check_rows[[length(lme_check_rows) + 1L]] <- tibble(
          marker = u$marker, model = u$model, adjustment = u$adjustment, exposure = ex,
          term = if (tm == ex) "level" else if (tm == "gap") GAP_TERM else "divergence per day",
          jm_estimate = mean(v), jm_lo = quantile(v, 0.025), jm_hi = quantile(v, 0.975),
          lme_estimate = lme_est, lme_se = lme_se,
          scale = if (binary) "log-odds of any pressor" else "log marker",
          lme_lo = lme_estimate - 1.96 * lme_se, lme_hi = lme_estimate + 1.96 * lme_se,
          jm_minus_lme = jm_estimate - lme_estimate,
          jm_minus_lme_in_lme_se = jm_minus_lme / lme_se,
          size_gate = gate_size, size_terms_rhat = u$size_terms_rhat,
          hazard_rhat = u$hazard_rhat, association_rhat = u$association_rhat,
          n_patients = u$n_patients, n_deaths = u$n_deaths)
      }
    }
  }

  # ---- Q2 association: HR per SD of the current log marker (value) and per unit slope
  al <- do.call(rbind, jm$mcmc$alphas)[keep, , drop = FALSE]
  for (cn in colnames(al)) {
    kind  <- if (grepl("value", cn)) "value" else "slope"
    # the cause is the stratum's level name, e.g. value(log_y):strataescalation
    cause <- sub("^.*:strata", "", cn)
    if (!cause %in% c("death", "extubation", "escalation", "rrt"))
      stop("association parameter ", cn, " does not name a known cause")
    scale <- if (kind == "value") sd_log_y else 1
    v <- al[, cn] * scale
    assoc_rows[[length(assoc_rows) + 1L]] <- tibble(
      marker = u$marker, model = u$model, adjustment = u$adjustment, kind = kind, cause = cause,
      log_hr = mean(v), log_hr_lo = quantile(v, 0.025), log_hr_hi = quantile(v, 0.975),
      hr = exp(mean(v)), hr_lo = exp(quantile(v, 0.025)), hr_hi = exp(quantile(v, 0.975)),
      per = if (binary) "1 logit unit of P(any pressor)" else if (kind == "value") "1 SD of log marker" else "1 log-unit per day",
      n_patients = u$n_patients, n_deaths = u$n_deaths, rhat_gate = gate_assoc, association_rhat = u$association_rhat,
      hazard_rhat = u$hazard_rhat, size_terms_rhat = u$size_terms_rhat)
  }
}

association_hr  <- bind_rows(assoc_rows)   %>% mutate(grid = JM_GRID, horizon_days = JM_HORIZON, baseline_form = BASELINE_FORM, site = site_name)
movement        <- bind_rows(movement_rows) %>% mutate(grid = JM_GRID, horizon_days = JM_HORIZON, baseline_form = BASELINE_FORM, site = site_name)
level_contrast  <- bind_rows(level_rows)   %>% mutate(grid = JM_GRID, horizon_days = JM_HORIZON, baseline_form = BASELINE_FORM, site = site_name)
if (nrow(level_contrast)) {
  report_write(level_contrast, "level_contrast")
  message("--- marker difference per unit of the size exposure at each horizon (log units; ",
          "per SD for log_pfvc_sd / ldisc_sd, per log unit for the ch_* pieces; p_equal tests the four pieces equal)")
  print(as.data.frame(level_contrast %>% select(marker, adjustment, exposure, horizon_h, estimate, lo, hi, p_gt0, p_equal, n_patients, n_deaths) %>%
                        mutate(across(where(is.numeric), ~ signif(., 3)))), row.names = FALSE)
}
mean_gap <- bind_rows(gap_rows) %>% mutate(grid = JM_GRID, horizon_days = JM_HORIZON, baseline_form = BASELINE_FORM, site = site_name)
if (nrow(mean_gap)) {
  report_write(mean_gap, "mean_gap")
  message("--- the injury summary: the marker difference per unit of the size exposure averaged over days ",
          min(GAP_DAYS), " to ", max(GAP_DAYS))
  print(as.data.frame(mean_gap %>% select(marker, adjustment, exposure, estimate, lo, hi, p_gt0, rhat_gate) %>%
                        mutate(across(where(is.numeric), ~ signif(., 3)))), row.names = FALSE)
}
if (nrow(movement)) report_write(movement, "movement")
lme_check <- bind_rows(lme_check_rows) %>% mutate(grid = JM_GRID, horizon_days = JM_HORIZON, baseline_form = BASELINE_FORM, site = site_name)
if (nrow(lme_check)) {
  report_write(lme_check, "lme_check")
  message("--- the size terms with and without the death correction (joint model against the LME alone)")
  print(as.data.frame(lme_check %>% select(marker, adjustment, exposure, term, jm_estimate, lme_estimate, jm_minus_lme,
                                           jm_minus_lme_in_lme_se, size_terms_rhat, hazard_rhat) %>%
                        mutate(across(where(is.numeric), ~ signif(., 3)))),
        row.names = FALSE)
}
report_write(association_hr,  "association_hr")

message("joint_model/report complete: ", nrow(level_contrast), " contrast rows, ",
        nrow(association_hr), " association terms -> ", final_dir)
