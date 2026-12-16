# =============================================================================
# Injury markers, longitudinal and lagged, on controlled ventilation: does a tidal volume
# set by PBW act differently when PBW is large relative to the patient's predicted lung
# size? (no joint models; fast; preliminary)
# =============================================================================
# Run after the cohorts stage (01_build_cohorts.R). The runner's stage: --stages injury_lag.
#
# The question only applies where the ventilator delivers the set volume, so the exposure
# days are CONTROLLED-MODE days: every ventilator record that day on a volume-controlled
# mode (assist control-volume control or pressure-regulated volume control; SIMV, pressure
# support/CPAP and pressure control excluded). The mode is carried forward between
# records; categories come from a version-scoped map (CLIF 2.1 and 3.0) and any category
# the map does not know is reported, not dropped silently.
#
# Ventilated patients, on the ventilator, days 0-6 after intubation.
#   Exposure (day d-L)  s = log(VT / PBW), the set VT per kg PBW (median of the day's
#                       controlled-mode records), centred at 6 mL/kg; and
#                       lambda = log(PBW / alt) for an alternative size alt (PFVC, PFVC at
#                       25, alveolar volume, TLC; each on the ages its equation
#                       covers), centred at its median here. Larger lambda = PBW large
#                       relative to the predicted lung size.
#   Outcome (day d)     dy = change in the day's worst log marker from day d-1
#                       (platelets min, creatinine, OSI and CO2 clearance max, compliance min;
#                       vasopressor dose: the day's highest norepinephrine-equivalent rate in
#                       mcg/kg/min, 0 on a day with none, so dy is the change in dose, not
#                       in its log, and keeps the days on and off;
#                       any vasopressor, the sensitivity: 1 if any 6 h bin that day had a
#                       vasopressor, so dy is a start (+1) or a stop (-1) of vasopressors).
#   Covariates          the marker's level on day d-1, PEEP and FiO2 on day d-L, day since
#                       intubation (factor), baseline SOFA and SF, log PBW [+ adjustment].
#                       Standard errors clustered by patient. One model per lag L = 1, 2, 3.
#   Models
#     main        dy ~ s + lambda + s:lambda + covariates
#                 lambda: the effect of PBW over-stating the lung size at 6 mL/kg PBW;
#                 s:lambda: Aartik's question, how the effect of VT/PBW changes with lambda
#     no VT/PBW   dy ~ lambda + covariates (sensitivity: s may be a collider, below)
#     6 mL/kg     dy ~ lambda + covariates on days with VT/PBW 5.5-6.5 mL/kg only
#                 (sensitivity: VT/PBW held nearly fixed by design, not by adjustment)
#     within      dy ~ s + s:lambda + covariates + a level per patient (no day d-1 level:
#                 with a level per patient it would be biased): only each patient's own
#                 day-to-day VT changes; lambda alone drops out, the interaction does not
# Adjustment: none, then age, sex, race and height, each alone (not for "within").
#
# COLLIDER CAVEAT: clinicians lower VT/PBW for stiff lungs, and stiffness follows both the
# true lung size (which lambda proxies) and the severity of the injury. Adjusting for
# VT/PBW can then open a path from lambda to the outcome through severity. The "no VT/PBW"
# and "6 mL/kg" models do not condition on the chosen VT/PBW in the same way; when they
# disagree with "main", read the disagreement as that bias, not as an effect.
# Also: compliance (VT / driving pressure) and CO2 clearance (VE x PaCO2) contain VT by
# construction, so their VT/PBW and interaction terms are partly arithmetic.
# The trajectories are of patients still ventilated: later days are a selected group.
#
# Scales: the outcome is the % change in the marker per day, toward injury (falling
# platelets and compliance count as injury); for the vasopressor dose, the change in
# mcg/kg/min per day; for any vasopressor, the change in the probability of being on
# one, in percentage points per day (the units column says which).
#   lambda, s     per 0.1 log units (0.1 in s is about +10% VT, ~0.6 mL/kg at 6)
#   s:lambda      the change in the per-0.1 VT/PBW effect between patients 0.1 apart in lambda
#
# Outputs (final/surrogate/, masked when written: counts under min_cell_size read "<10"):
#   injury_lag_<site>.csv              every model, term, lag, alternative and adjustment
#   injury_lag_days_<site>.csv         ventilator days: all, controlled, 5.5-6.5 mL/kg
#   injury_lag_modes_<site>.csv        records by mode category and how each was classed
#   injury_lag_trajectory_<site>.csv   mean change from day 0 by day and lambda tertile
#   injury_lag_fig1_lag_response_<site>.png          unadjusted, every model
#   injury_lag_fig1b_adjustment_<site>.png           main model by adjustment
#   injury_lag_fig2_trajectories_<site>.png
# Settings: PBWPFVC_INJURY_MARKERS (the runner's --markers; default
#   platelets,creatinine,pressor_dose,pressor_any,osi; or any of
#   platelets,creatinine,pressor_dose,pressor_any,osi,co2,compliance). Vasopressor and OSI as defined
#   in 06_injury_slopes.R (lib/causal_common.R).
#   PBWPFVC_WORKERS (the runner's --workers): model fits in that many separate R
#   processes (parallel_common.R); default min(4, physical cores - 1)
#   PBWPFVC_INJURY_LAG_CONTROLLED_SHARE (default 1: every record that day on a
#   controlled mode; 0.9 would allow a brief switch)
# Usage: uvr run code/07_injury_lag.R
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(purrr); library(ggplot2); library(arrow) })
source("utils/config.R")
source(here::here("code", "lib", "biotrauma_grid.R"))
source(here::here("code", "lib", "causal_common.R"))
source(here::here("code", "lib", "surrogate_common.R"))   # masking
source(here::here("code", "lib", "injury_common.R"))
source(here::here("code", "lib", "parallel_common.R"))

t_start <- Sys.time()
site <- config$site_name
out_dir <- final_dir_for("surrogate")
min_cell <- site_min_cell(config)
write_out <- function(x, name)
  write_masked_csv(x %>% mutate(site = site, .before = 1), file.path(out_dir, paste0("injury_lag", name, "_", site, ".csv")), min_cell)
ALL_MARKERS <- c("platelets", "creatinine", "pressor_dose", "pressor_any", "osi", "co2", "compliance")
# AKI is an event, not a daily marker: the runner's marker list may carry it for 06,
# and it is skipped here.
MARKERS <- setdiff(trimws(strsplit(Sys.getenv("PBWPFVC_INJURY_MARKERS", "platelets,creatinine,pressor_dose,pressor_any,osi"), ",")[[1]]), "aki")
if (!all(MARKERS %in% ALL_MARKERS)) stop("07_injury_lag.R: unknown marker(s) ", paste(setdiff(MARKERS, ALL_MARKERS), collapse = ", "),
                                         "; choose from ", paste(ALL_MARKERS, collapse = ", "))
LABELS <- c(platelets = "Platelets (fall)", creatinine = "Creatinine (rise)", osi = "OSI (rise)",
            pressor_dose = "Vasopressor dose (rise)", pressor_any = "Any vasopressor (start; sensitivity)", co2 = "CO2 clearance (rise)", compliance = "Compliance (fall)")
UNITS <- function(m) dplyr::case_when(m == "pressor_any" ~ "percentage points per day",
                                      m == "pressor_dose" ~ "mcg/kg/min NE-equivalent per day", TRUE ~ "% change per day")
# the factor from a daily change to the reported unit: x 100 for a log change (%) and a
# 0/1 indicator (percentage points), x 1 for the dose (already mcg/kg/min)
UNIT_MULT <- function(m) if (m == "pressor_dose") 1 else 100
ALL_ALTS <- c(pfvc = "PFVC (GLI 2012)", pfvc_age25 = "PFVC at age 25", pva = "Alveolar volume (GLI 2017)",
              ptlc = "TLC (GLI 2021)")   # FRC dropped (2026-12-10): it rises with age
ALTS <- ALL_ALTS[active_size_names(names(ALL_ALTS))]   # PFVC alone unless PBWPFVC_SIZES (lib/sizes.R)
ADJ <- c(none = "", age = " + splines::ns(age10, 4)", sex = " + sex_category", race = " + race_category",
         height = " + splines::ns(height_cm, 3)")
LAGS <- 1:3; DAYS <- 0:(ON_DAYS - 1)
BAND <- c(5.5, 6.5)
SHARE <- suppressWarnings(as.numeric(Sys.getenv("PBWPFVC_INJURY_LAG_CONTROLLED_SHARE", "1")))
if (!is.finite(SHARE) || SHARE <= 0 || SHARE > 1) stop("PBWPFVC_INJURY_LAG_CONTROLLED_SHARE must be in (0, 1].")

# Explicit, version-scoped mode vocabularies (CLIF mCIDE); compared on a normalised key.
MODE_MAP <- list(
  "2.1" = list(device_imv = "IMV",
               controlled = c("Assist Control-Volume Control", "Pressure-Regulated Volume Control"),
               other = c("SIMV", "Pressure Support/CPAP", "Pressure Control", "Volume Support", "Other")),
  "3.0" = list(device_imv = "imv",
               controlled = c("acvc", "prvc"),
               other = c("simv", "ps_or_cpap", "pressure_control", "volume_support", "other"))
)
version <- as.character(config$clif_version %||% "2.1")
if (!version %in% names(MODE_MAP))
  stop("07_injury_lag.R: clif_version '", version, "' has no mode map; supported: ", paste(names(MODE_MAP), collapse = ", "))
vocab <- MODE_MAP[[version]]
norm_key <- function(x) tolower(trimws(x))

patients <- as.data.frame(load_causal_patients(config))
vp <- patients %>% filter(vent == 1)
for (s in c("pbw", names(ALTS))) vp[[s]][!is.finite(vp[[s]]) | vp[[s]] <= 0] <- NA
message("injury_lag [", site, "]: ", nrow(vp), " ventilated patients; CLIF ", version)

# ---- daily ventilator settings, controlled-mode days ---------------------------------
wf <- read_parquet(file.path(config$output_dir, "resp_support_waterfall_clean.parquet"),
                   col_select = c("hospitalization_id", "recorded_dttm", "device_category", "mode_category",
                                  "tidal_volume_set", "peep_set", "fio2_set")) %>%
  rename(id = hospitalization_id) %>% filter(id %in% vp$id) %>%
  arrange(id, recorded_dttm) %>% group_by(id) %>% tidyr::fill(mode_category, .direction = "down") %>% ungroup() %>%
  filter(norm_key(device_category) == norm_key(vocab$device_imv)) %>%
  inner_join(vp %>% select(id, t0, t_off_d), by = "id") %>%
  mutate(t = as.numeric(difftime(recorded_dttm, t0, units = "days")), day = floor(t),
         mode_key = norm_key(mode_category),
         mode_class = case_when(mode_key %in% norm_key(vocab$controlled) ~ "controlled",
                                mode_key %in% norm_key(vocab$other) ~ "not controlled",
                                is.na(mode_key) ~ "missing", TRUE ~ "unknown category")) %>%
  filter(day %in% DAYS, is.na(t_off_d) | t < t_off_d)
modes <- wf %>% count(mode_category, mode_class, name = "records")
unk <- modes %>% filter(mode_class == "unknown category")
if (nrow(unk)) warning("07_injury_lag.R: mode categories not in the CLIF ", version, " map (counted as not controlled): ",
                       paste(unk$mode_category, collapse = ", "))
vent_daily <- wf %>% group_by(id, day) %>%
  summarise(share_controlled = mean(mode_class == "controlled"),
            vt = { v <- tidal_volume_set[mode_class == "controlled"]; stats::median(v[v >= 200 & v <= 1000], na.rm = TRUE) },
            peep = stats::median(peep_set, na.rm = TRUE), fio2 = stats::median(fio2_set, na.rm = TRUE), .groups = "drop") %>%
  mutate(fio2 = ifelse(fio2 > 1, fio2 / 100, fio2)) %>%
  left_join(vp %>% select(id, pbw), by = "id") %>%
  mutate(vt_pbw = vt / pbw, controlled = share_controlled >= SHARE - 1e-9 & is.finite(vt_pbw),
         s = log(vt_pbw) - log(6), in_band = controlled & vt_pbw >= BAND[1] & vt_pbw <= BAND[2])
days_tab <- tibble(
  set = c("ventilator days (on the ventilator, days 0-6)", "controlled-mode days with a set VT",
          paste0("controlled-mode days with VT/PBW ", BAND[1], "-", BAND[2], " mL/kg")),
  patient_days = c(nrow(vent_daily), sum(vent_daily$controlled), sum(vent_daily$in_band)),
  patients = c(n_distinct(vent_daily$id), n_distinct(vent_daily$id[vent_daily$controlled]), n_distinct(vent_daily$id[vent_daily$in_band])))
message("  days: ", paste(sprintf("%s %d", days_tab$set, days_tab$patient_days), collapse = "; "))
ctl <- vent_daily %>% filter(controlled) %>% select(id, day, s, vt_pbw, in_band, peep, fio2)

# cluster-robust (by patient) coefficients and SEs for several terms of one lm
cl_terms <- function(f, d, terms) {
  na <- tibble(term = terms, est = NA_real_, se = NA_real_, n = NA_integer_, n_patients = NA_integer_)
  fit <- tryCatch(stats::lm(f, data = d), error = function(e) NULL)
  if (is.null(fit)) return(na)
  X <- stats::model.matrix(fit); keep <- !is.na(stats::coef(fit)); X <- X[, keep, drop = FALSE]
  # rows by name, not position: on a subset (the band model) the row names are the parent's row numbers
  cl <- d$id[match(rownames(X), rownames(d))]
  bread <- tryCatch(solve(crossprod(X)), error = function(e) NULL); if (is.null(bread)) return(na)
  u <- rowsum(X * stats::resid(fit), cl); G <- nrow(u)
  V <- bread %*% crossprod(u) %*% bread * G / max(G - 1, 1)
  purrr::map_dfr(terms, function(tm) if (!tm %in% colnames(X)) tibble(term = tm, est = NA_real_, se = NA_real_, n = nrow(X), n_patients = G) else
    tibble(term = tm, est = unname(stats::coef(fit)[[tm]]), se = sqrt(V[tm, tm]), n = nrow(X), n_patients = G))
}
SCALE <- c(s = 0.1, lambda = 0.1, `s:lambda` = 0.01)
COV <- "y_prev + peep + fio2 + dayf + sofa_z + sf_z + log_pbw"
# development check only (off at sites): the main model without the previous day's level, to see whether
# adjusting for y_prev biases the size terms through regression to the mean (PBWPFVC_LAG_NO_YPREV=1)
NO_YPREV <- identical(Sys.getenv("PBWPFVC_LAG_NO_YPREV"), "1")
# development check only: the daily mean of the marker instead of the worst value (PBWPFVC_LAG_DAILY_MEAN=1)
DAILY_MEAN <- identical(Sys.getenv("PBWPFVC_LAG_DAILY_MEAN"), "1")
# development checks only (off at sites; PBWPFVC_LAG_CHECKS=1): the band model with CR2 small-sample SEs
# (clubSandwich), with and without Satterthwaite degrees of freedom, and the no-VT/PBW model with the
# index VT/PBW added, to test whether its bias is the omitted index dose
LAG_CHECKS <- identical(Sys.getenv("PBWPFVC_LAG_CHECKS"), "1")
cr2_terms <- function(f, d, term) {
  na <- tibble(term = term, est = NA_real_, se = NA_real_, n = NA_integer_, n_patients = NA_integer_)
  fit <- tryCatch(stats::lm(f, data = d), error = function(e) NULL); if (is.null(fit)) return(list(na, na))
  used <- match(rownames(stats::model.matrix(fit)), rownames(d))
  ct <- tryCatch(clubSandwich::coef_test(fit, vcov = "CR2", cluster = d$id[used], test = "Satterthwaite"), error = function(e) NULL)
  if (is.null(ct) || !term %in% ct$Coef) return(list(na, na))
  r <- ct[ct$Coef == term, ]
  base <- tibble(term = term, est = r$beta, se = r$SE, n = length(used), n_patients = length(unique(d$id[used])))
  list(base, dplyr::mutate(base, se = se * stats::qt(0.975, r$df_Satt) / stats::qnorm(0.975)))
}

# every model for one marker, lag and alternative size
fit_job <- function(job) {
  d <- job$d; out <- list()
  add <- function(r, model, adj) out[[length(out) + 1]] <<- dplyr::mutate(r, marker = job$m, alt = job$a, lag = job$L,
                                                                           model = model, adjustment = adj, .before = 1)
  for (adj in names(ADJ)) {
    add(cl_terms(stats::as.formula(paste("dy_inj ~ s * lambda +", COV, ADJ[[adj]])), d, c("s", "lambda", "s:lambda")), "main", adj)
    add(cl_terms(stats::as.formula(paste("dy_inj ~ lambda +", COV, ADJ[[adj]])), d, "lambda"), "no VT/PBW", adj)
    add(cl_terms(stats::as.formula(paste("dy_inj ~ lambda +", COV, ADJ[[adj]])), d[d$in_band, , drop = FALSE], "lambda"), "6 mL/kg band", adj)
    if (NO_YPREV) add(cl_terms(stats::as.formula(paste("dy_inj ~ s * lambda +", sub("y_prev + ", "", COV, fixed = TRUE), ADJ[[adj]])),
                               d, c("s", "lambda", "s:lambda")), "main, no previous level", adj)
    if (NO_YPREV) add(cl_terms(stats::as.formula(paste("dy_inj ~ lambda +", sub("y_prev + ", "", COV, fixed = TRUE), ADJ[[adj]])),
                               d, "lambda"), "no VT/PBW, no previous level", adj)
  }
  if (isTRUE(job$checks)) {
    fb <- stats::as.formula(paste("dy_inj ~ lambda +", COV))
    r2 <- cr2_terms(fb, d[d$in_band, , drop = FALSE], "lambda")
    add(r2[[1]], "6 mL/kg band, CR2", "none"); add(r2[[2]], "6 mL/kg band, CR2 + Satterthwaite df", "none")
    add(cl_terms(stats::as.formula(paste("dy_inj ~ lambda + log_ivtpbw +", COV)), d, "lambda"), "no VT/PBW, + index VT/PBW", "none")
  }
  add(cl_terms(stats::as.formula("dy_inj ~ s + s:lambda + peep + fio2 + dayf + factor(id)"), d, c("s", "s:lambda")), "within patient", "none")
  dplyr::bind_rows(out)
}

jobs <- list(); traj <- list()
for (m in MARKERS) {
  t0 <- Sys.time()
  sign <- INJURY_OUTCOMES$sign[INJURY_OUTCOMES$marker == m]
  panel <- tryCatch(as.data.frame(load_injury_outcome(config, patients, m)), error = function(e) { message("  ", m, ": ", conditionMessage(e)); NULL })
  if (is.null(panel) || !nrow(panel)) next
  daily <- panel %>% filter(phase == "on", id %in% vp$id, is.finite(y)) %>% mutate(day = floor(t)) %>% filter(day %in% DAYS) %>%
    group_by(id, day) %>% summarise(y = if (DAILY_MEAN) mean(y) else if (sign > 0) max(y) else min(y), .groups = "drop") %>%
    arrange(id, day) %>% group_by(id) %>%
    mutate(ok = lag(day) == day - 1, dy = ifelse(ok, y - lag(y), NA_real_), y_prev = ifelse(ok, lag(y), NA_real_)) %>% ungroup()
  base <- daily %>% filter(is.finite(dy)) %>%
    left_join(vp %>% select(id, pbw, all_of(names(ALTS)), sofa_z, sf_z, age10, sex_category, race_category, height_cm), by = "id") %>%
    mutate(log_pbw = log(pbw))
  if (LAG_CHECKS) base <- base %>% left_join(arrow::read_parquet(file.path(config$intermediate_site, "analysis_cross_sectional_ungated.parquet"),
                                                                 col_select = c("hospitalization_id", "vtpbw")) %>%
                                               transmute(id = hospitalization_id, log_ivtpbw = log(vtpbw)), by = "id")
  for (L in LAGS) {
    d0 <- base %>% inner_join(ctl %>% mutate(day = day + L), by = c("id", "day")) %>%
      filter(is.finite(s), is.finite(peep), is.finite(fio2)) %>% mutate(dayf = factor(day), dy_inj = UNIT_MULT(m) * sign * dy)
    if (nrow(d0) < 50) next
    for (a in names(ALTS)) {
      d <- d0 %>% filter(is.finite(.data[[a]])) %>% mutate(lambda_raw = log(pbw / .data[[a]]))
      d$lambda <- d$lambda_raw - stats::median(d$lambda_raw)
      jobs[[length(jobs) + 1]] <- list(m = m, L = L, a = a, checks = LAG_CHECKS,
        d = as.data.frame(d %>% select(id, dy_inj, s, lambda, in_band, y_prev, peep, fio2, dayf, sofa_z, sf_z, log_pbw,
                                       age10, sex_category, race_category, height_cm, any_of("log_ivtpbw"))))
    }
  }
  # trajectories: change from day 0 by lambda tertile, in patients on a controlled mode on day 0
  y0 <- daily %>% filter(day == 0) %>% select(id, y0 = y)
  dd <- daily %>% inner_join(y0, by = "id") %>% filter(id %in% ctl$id[ctl$day == 0]) %>%
    left_join(vp %>% select(id, pbw, all_of(names(ALTS))), by = "id")
  for (a in names(ALTS)) {
    x <- dd %>% filter(is.finite(.data[[a]])) %>% mutate(lambda = log(pbw / .data[[a]]))
    tert <- x %>% distinct(id, lambda) %>% mutate(tertile = dplyr::ntile(lambda, 3)) %>% select(id, tertile)
    traj[[length(traj) + 1]] <- x %>% inner_join(tert, by = "id") %>% group_by(day, tertile) %>%
      summarise(n = n_distinct(id), mean_change = UNIT_MULT(m) * sign * mean(y - y0), se = UNIT_MULT(m) * stats::sd(y - y0) / sqrt(n()), .groups = "drop") %>%
      mutate(marker = m, alt = a, .before = 1) %>% mutate(units = UNITS(m))
  }
  message("  ", m, ": ", sum(is.finite(daily$dy)), " daily changes, prepared in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")
}

# the model fits: one job per marker, lag and alternative, in separate R processes
workers <- min(pbwpfvc_workers(), length(jobs))
t0 <- Sys.time()
cl <- start_pbwpfvc_cluster(workers, c("dplyr", "purrr", "tibble"), c("cl_terms", "cr2_terms", "ADJ", "COV", "NO_YPREV"))
res <- tryCatch(pbwpfvc_map(cl, jobs, fit_job), finally = if (!is.null(cl)) parallel::stopCluster(cl))
message("  ", length(jobs), " model sets fitted on ", workers, " worker(s) in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")

res <- bind_rows(res) %>% mutate(scale = SCALE[term], est = scale * est, se = scale * se,
                                 lo = est - 1.96 * se, hi = est + 1.96 * se, p = 2 * stats::pnorm(-abs(est / se)), units = UNITS(marker)) %>% select(-scale)
write_out(res, ""); write_out(days_tab, "_days"); write_out(modes, "_modes")
traj_out <- write_out(bind_rows(traj), "_trajectory")

# ---- figures -------------------------------------------------------------------------
cols <- c(`PFVC (GLI 2012)` = "#D55E00", `PFVC at age 25` = "#E69F00", `Alveolar volume (GLI 2017)` = "#009E73",
          `TLC (GLI 2021)` = "#0072B2")
PANELS <- c("main|lambda" = "lambda at 6 mL/kg\n(main)", "no VT/PBW|lambda" = "lambda, no VT/PBW term\n(sensitivity)",
            "6 mL/kg band|lambda" = "lambda, days at 5.5-6.5 mL/kg\n(sensitivity)", "main|s" = "VT/PBW at median lambda\n(main)",
            "main|s:lambda" = "VT/PBW x lambda\n(main)", "within patient|s:lambda" = "VT/PBW x lambda\n(within patient)")
dodge <- function(alt) (as.integer(factor(ALTS[alt], levels = ALTS)) - 3) * 0.08
pd <- res %>% filter(adjustment == "none", is.finite(est), paste(model, term, sep = "|") %in% names(PANELS)) %>%
  mutate(panel = factor(PANELS[paste(model, term, sep = "|")], levels = PANELS), alt_l = factor(ALTS[alt], levels = ALTS),
         marker = factor(LABELS[marker], levels = LABELS))
p1 <- ggplot(pd, aes(x = lag + dodge(alt), y = est, ymin = lo, ymax = hi, colour = alt_l)) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_line(linewidth = 0.4) + geom_pointrange(size = 0.15) +
  facet_grid(marker ~ panel, scales = "free_y") + scale_colour_manual(values = cols) + scale_x_continuous(breaks = LAGS) +
  labs(x = "lag (days from the exposure day to the change in the marker)",
       y = "% change in the marker per day, toward injury (95% CI); vasopressor dose: mcg/kg/min; any vasopressor: percentage points", colour = "lambda = log(PBW / ...)",
       title = "Controlled ventilation: does VT set by PBW act differently when PBW is large relative to predicted lung size? (no joint model; preliminary)",
       subtitle = paste0("Unadjusted (adjustments: fig1b and the table). lambda and VT/PBW per 0.1 log units; VT/PBW x lambda: change in the VT/PBW effect per 0.1 lambda.\n",
                         "Controlled-mode exposure days only; prior-day marker level, PEEP, FiO2, day, baseline SOFA/SF, log PBW adjusted. ",
                         "Collider caveat: VT/PBW is chosen by clinicians partly for lung stiffness; compare the main lambda with the two sensitivities.")) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, paste0("injury_lag_fig1_lag_response_", site, ".png")), p1, width = 16, height = 11, dpi = 150)

pb <- res %>% filter(model == "main", term %in% c("lambda", "s:lambda"), is.finite(est)) %>%
  mutate(alt_l = factor(ALTS[alt], levels = ALTS), marker = factor(LABELS[marker], levels = LABELS),
         adjustment = factor(adjustment, levels = names(ADJ)),
         term = factor(ifelse(term == "lambda", "lambda at 6 mL/kg", "VT/PBW x lambda"), levels = c("lambda at 6 mL/kg", "VT/PBW x lambda")))
p1b <- ggplot(pb, aes(x = lag + dodge(alt), y = est, ymin = lo, ymax = hi, colour = alt_l)) +
  geom_hline(yintercept = 0, colour = "grey50") + geom_line(linewidth = 0.4) + geom_pointrange(size = 0.15) +
  facet_grid(marker + term ~ adjustment, scales = "free_y") + scale_colour_manual(values = cols) + scale_x_continuous(breaks = LAGS) +
  labs(x = "lag (days)", y = "% change in the marker per day, toward injury (95% CI); vasopressor dose: mcg/kg/min; any vasopressor: percentage points", colour = NULL,
       title = "Main model by adjustment (columns): lambda at 6 mL/kg and the VT/PBW x lambda interaction (preliminary)") +
  theme_bw(base_size = 8) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, paste0("injury_lag_fig1b_adjustment_", site, ".png")), p1b, width = 14, height = 16, dpi = 150)

tp <- traj_out %>% mutate(n_num = suppressWarnings(as.numeric(n))) %>% filter(is.finite(n_num), is.finite(mean_change)) %>%
  mutate(alt = factor(ALTS[alt], levels = ALTS), marker = factor(LABELS[marker], levels = LABELS),
         tertile = factor(tertile, levels = 1:3, labels = c("low", "middle", "high")))
p2 <- ggplot(tp, aes(day, mean_change, colour = tertile, fill = tertile)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = mean_change - 1.96 * se, ymax = mean_change + 1.96 * se), alpha = 0.12, colour = NA) +
  geom_line() + geom_point(size = 0.8) + facet_grid(marker ~ alt, scales = "free_y") +
  scale_colour_manual(values = c(low = "#0072B2", middle = "grey45", high = "#D55E00"), aesthetics = c("colour", "fill")) +
  scale_x_continuous(breaks = DAYS) +
  labs(x = "day since intubation", y = "change in the log marker from day 0, toward injury (%; vasopressor dose: mcg/kg/min; any vasopressor: percentage points), mean (95% CI)",
       colour = "lambda tertile\n(PBW / size)", fill = "lambda tertile\n(PBW / size)",
       title = "Marker trajectories by tertile of lambda = log(PBW / size), patients on a controlled mode on day 0 (no adjustment; preliminary)",
       subtitle = "High tertile = PBW largest relative to the predicted lung size. Survivors on the ventilator only: later days are a selected group.") +
  theme_bw(base_size = 9)
ggsave(file.path(out_dir, paste0("injury_lag_fig2_trajectories_", site, ".png")), p2, width = 14, height = 11, dpi = 150)
message("injury_lag [", site, "]: done in ", round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1), " min -> ", out_dir)
